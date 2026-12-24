"""Open-World Live Materials Project API + LBNL 80k Impurity & A-Lab Precursor Genome Discovery Engine (v3.0).

This module implements genuine algorithmic discovery across the live Materials Project
database (`mp-api` / `MPRester`) coupled with empirical negative-result synthesis priors
from the LBNL 80,806 Solid-State Impurity Recipe Dataset (Lee, Cruse, Baibakova, Ceder,
Jain, Scientific Data 2025) and the LBNL A-Lab Precursor Genome 1,035 Pairwise Reaction
Ledger (Walters, Szymanski, Fei, Ceder et al., 2026).

Security & Reproducibility Mandate:
- `MP_API_KEY` is loaded strictly at runtime from `os.environ.get("MP_API_KEY")` or
  the untracked `.env` file (`chmod 600`, git-ignored) and NEVER written to any cache,
  log, database, or output file.
- Public crystal structures, thermodynamic hulls, DFPT dielectric tensors, and elastic
  moduli fetched from Materials Project are cached in `data/mp_live_candidates_cache.json`
  so automated CI/pytest suites can also verify 100% of candidates deterministically.
"""

from __future__ import annotations

import json
from collections import Counter
import math
import os
import warnings
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from dotenv import dotenv_values
from pymatgen.analysis.dimensionality import get_dimensionality_larsen
from pymatgen.analysis.local_env import CrystalNN, MinimumDistanceNN
from pymatgen.core import Composition, Element, Structure
from pymatgen.io.cif import CifParser, CifWriter
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from .independent_verifier import (
    independently_verify_cross_layer_4t_pair,
    verify_candidate_dossier,
)
from .kinetics_and_optics import (
    _AM15G_E_EV,
    _AM15G_PHI_SUN,
    _AM15G_WL_NM,
    _solve_cell_iv,
    compute_4t_tandem_optics_wavelength_grid,
    compute_active_layer_cost_usd_m2,
    compute_antoine_vapor_pressure_pa,
    compute_pourbaix_max_dissolution,
    silicon_alone_radiative_percent,
)
from .gap_model import WINDOWS as GAP_WINDOWS, best_layer, load_model as load_gap_model, resolve_gap, window_probability, within_one_sigma
from .ledger import ContrastiveFailureLedger
from .physics_calculators import (
    ANION_ORDER,
    HBAR,
    E_CHARGE,
    IUPAC_ATOMIC_MASSES,
    _compute_min_periodic_distance_pbc,
    canonical_formula,
    compute_anderson_debye_temperature,
    compute_brown_altermatt_bvs_gii,
    compute_exact_frohlich_alpha,
    verify_charge_neutrality,
)
from .failure_evidence import synthesis_evidence
from .hull_repair import (
    DEFAULT_ENERGIES,
    DEFAULT_REFRESH_LIST,
    ENERGY_FILE,
    QUERY_LIMIT_MEV,
    VERIFIED,
    RepairedHull,
    apply_repaired_hull,
    fetch_energy_records,
    hull_summary,
    load_energy_records,
    refresh_check,
    save_energy_records,
    carry_over,
    split_intake,
    vanished_records,
)
from .methodology_checks import RULES_V, queue_from_summary, toxic_elements_present
from .schemas import (
    AdversarialAuditReport,
    CandidateMaterial,
    CrossLayerTandemPair,
    ElectronicDefectReport,
    OpticalTandemReport,
    ProvenanceTag,
    StabilityReport,
    SynthesisRouteReport,
)

warnings.filterwarnings("ignore", message=".*No oxidation states specified on sites.*")
warnings.filterwarnings("ignore", message=".*CrystalNN: cannot locate an appropriate radius.*")
warnings.filterwarnings("ignore", message=".*Issues encountered while parsing CIF.*")

_REPO_ROOT = Path(__file__).resolve().parent.parent
_DEFAULT_MP_CACHE = _REPO_ROOT / "data" / "mp_live_candidates_cache.json"
_NEGATIVE_PRIORS_PATH = _REPO_ROOT / "data" / "negative_synthesis_priors.json"

# Strict RoHS-Compliant, Non-Toxic Semiconductor Element Whitelist (Zero Pb, Cd, Hg, Tl, As, Te, P)
ALLOWED_ROHS_CLEAN_ELEMENTS = {
    "O", "S", "Se", "Cl", "Br", "I", "N",
    "Bi", "Sb", "Sn", "Cu", "Ag", "Zn", "Mg", "Ca", "Sr", "Ba",
    "In", "Ga", "Al", "Fe", "Ti", "Zr", "Ge",
}
LIVE_TIER1_BAN = {
    "Au", "Pt", "Ir", "Rh", "Pd", "Os", "Ru",
    "Hg", "Tl", "Be", "As", "Po", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu",
    "Pb", "Cd", "Te", "P",
    "Li", "Na", "K", "Rb", "Cs", "Fr",
    "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
    "V", "Cr", "Mn", "Co", "Ni", "Sc", "Y",
}
LIVE_TIER2_CONDITIONAL = {"Se", "Sb", "In", "Ga", "Ge", "Ag"}
LIVE_ACTIVE_CATIONS = {"Bi", "Sb", "Sn", "Cu", "Zn", "In", "Ga", "Ag", "Ba", "Sr", "Ca", "Zr", "Ti", "Fe"}

# Oxo-anion salt species where S/Se/Halogen is a positive cation (SO4^2-, SeO3^2-, ClO4^-, etc.)
BANNED_OXO_CATION_SPECIES = {
    "S2+", "S4+", "S6+", "Se2+", "Se4+", "Se6+", "Te4+", "Te6+",
    "Cl+", "Cl3+", "Cl5+", "Cl7+", "Br+", "Br3+", "Br5+", "I+", "I3+", "I5+", "I7+",
    "N3+", "N5+", "P3+", "P5+", "C4+",
}
# Bond lengths (angstrom) below which a nonmetal is bonded to oxygen as an oxo-anion centre
# (sulfate, selenite, chlorate, iodate, carbonate, nitrate, phosphate). Single bonds in these
# groups are 1.2 to 1.9 A; non-bonded contacts in oxychalcogenides and oxyhalides exceed 2.5 A.
OXO_CENTRE_MAX_BOND_ANG = 2.05
OXO_CENTRES = {"S", "Se", "Cl", "Br", "I", "C", "N", "P"}


def excluded_anion_chemistry(struct: Structure) -> Optional[str]:
    """Reason to leave a compound out of the search, or None.

    Decided from elements and bond lengths. An earlier version matched substrings of the
    formula, so "F" removed every iron compound and "IO", "BrO" and "ClO" removed the bismuth
    oxyhalides (BiIO, BiBrO, BiClO), which are solar-absorber candidates.
    """
    symbols = [site.specie.symbol for site in struct]
    if "F" in symbols:
        return "contains fluorine"
    for i, site in enumerate(struct):
        if symbols[i] not in OXO_CENTRES:
            continue
        for nb in struct.get_neighbors(site, OXO_CENTRE_MAX_BOND_ANG + 0.25):
            el = nb.specie.symbol
            if el == "O" and nb.nn_distance <= OXO_CENTRE_MAX_BOND_ANG:
                return f"oxo-anion ({symbols[i]} bonded to O)"
            if symbols[i] in ("S", "Se") and el == "Cl":
                return f"chalcogen(IV) chloride ({symbols[i]} bonded to Cl)"
    return None


# Search queries across mixed-anion chalcohalides, oxychalcogenides, and lone-pair multinary chalcogenides
LIVE_MP_SEARCH_PAIRS: List[List[str]] = [
    ["O", "S"],
    ["O", "Se"],
    ["S", "Cl"],
    ["S", "Br"],
    ["S", "I"],
    ["Se", "Cl"],
    ["Se", "Br"],
    ["Se", "I"],
    ["Bi", "S"],
    ["Bi", "Se"],
    ["Sb", "S"],
    ["Sb", "Se"],
    ["Sn", "S"],
    ["Sn", "Se"],
    ["Cu", "S"],
    ["Cu", "Se"],
    # Oxyhalides (BiOI). Without these three pairs no query could return one.
    ["O", "Cl"],
    ["O", "Br"],
    ["O", "I"],
]

# Standard preferred formal oxidation states for inorganic chalcohalides/oxychalcogenides
PREFERRED_OX_STATES: Dict[str, Tuple[int, ...]] = {
    "O": (-2,),
    "S": (-2,),
    "Se": (-2,),
    "Cl": (-1,),
    "Br": (-1,),
    "I": (-1,),
    "N": (-3,),
    "Cu": (1, 2),
    "Ag": (1,),
    "Zn": (2,),
    "Mg": (2,),
    "Ca": (2,),
    "Sr": (2,),
    "Ba": (2,),
    "Sn": (2, 4),
    "Ge": (2, 4),
    "Bi": (3,),
    "Sb": (3, 5),
    "In": (3,),
    "Ga": (3,),
    "Al": (3,),
    "Fe": (2, 3),
    "Ti": (4,),
    "Zr": (4,),
}


def _get_mp_api_key() -> Optional[str]:
    """Load MP_API_KEY securely from environment or untracked .env without logging or exposing it."""
    key = os.environ.get("MP_API_KEY")
    if key and len(key.strip()) >= 16:
        return key.strip()
    env_file = _REPO_ROOT / ".env"
    if env_file.exists():
        cfg = dotenv_values(env_file)
        val = cfg.get("MP_API_KEY")
        if val and len(val.strip()) >= 16:
            return val.strip()
    return None


def _resolve_integer_oxidation_states(
    stoich: Dict[str, int], possible_species: Optional[List[str]] = None
) -> Optional[Dict[str, int]]:
    """Resolve a unique integer formal oxidation state per element satisfying exact sum(n_i * z_i) == 0."""
    els = list(stoich.keys())
    if not all(e in PREFERRED_OX_STATES for e in els):
        return None
    anions = [e for e in els if e in ANION_ORDER]
    cations = [e for e in els if e not in ANION_ORDER]
    if not anions or not cations:
        return None

    # 1. Try extracting single oxidation state per element from MP's possible_species if in PREFERRED_OX_STATES
    if possible_species:
        parsed_sp: Dict[str, List[int]] = {}
        for sp_str in possible_species:
            el_part = "".join(ch for ch in sp_str if ch.isalpha())
            charge_part = sp_str[len(el_part):]
            if not el_part or not charge_part:
                continue
            sign = -1 if "-" in charge_part else 1
            digits = "".join(ch for ch in charge_part if ch.isdigit())
            val = sign * (int(digits) if digits else 1)
            parsed_sp.setdefault(el_part, []).append(val)
        if set(parsed_sp.keys()) == set(els) and all(len(v) == 1 for v in parsed_sp.values()):
            cand_ox = {k: v[0] for k, v in parsed_sp.items()}
            if all(cand_ox[e] in PREFERRED_OX_STATES[e] for e in els):
                if sum(stoich[e] * cand_ox[e] for e in els) == 0:
                    return cand_ox

    # 2. Deterministic backtracking strictly over PREFERRED_OX_STATES
    best_map: Dict[str, int] = {}

    def _search(idx: int, running_charge: int, current: Dict[str, int]) -> bool:
        if idx == len(els):
            if running_charge == 0:
                best_map.update(current)
                return True
            return False
        el = els[idx]
        cnt = stoich[el]
        for z in PREFERRED_OX_STATES[el]:
            current[el] = z
            if _search(idx + 1, running_charge + cnt * z, current):
                return True
        return False

    if _search(0, 0, {}):
        return best_map
    return None


MP_SUMMARY_FIELDS = [
    "material_id",
    "formula_pretty",
    "elements",
    "symmetry",
    "nsites",
    "energy_above_hull",
    "band_gap",
    "is_gap_direct",
    "theoretical",
    "possible_species",
    "structure",
    "density",
    "volume",
    "origins",
]


# Functionals the gap correction was fitted on, best first. Materials Project serves a meta-GGA gap for some
# entries; it is about 0.35 to 0.6 eV wider than PBE, so the PBE correction must not be added to it.
SEMILOCAL_RUN_TYPES = ("GGA", "GGA+U", "PBEsol")


def pick_semilocal_gap(tasks: List[Tuple[str, str, str, Optional[float]]]) -> Optional[Tuple[float, str]]:
    """(gap, functional) from (task id, run type, task type, gap) rows: PBE before PBEsol, static runs first."""
    usable = [t for t in tasks if t[1] in SEMILOCAL_RUN_TYPES and t[3] is not None]
    if not usable:
        return None
    best = min(usable, key=lambda t: (SEMILOCAL_RUN_TYPES.index(t[1]), t[2] != "Static", t[0]))
    return float(best[3]), best[1]


def _semilocal_gaps(mpr: Any, docs: List[Any]) -> Dict[str, Tuple[Optional[float], str]]:
    """Gap and functional for each summary document, replacing meta-GGA gaps by PBE (or PBEsol) ones."""
    origin = {str(d.material_id): str(o.task_id) for d in docs for o in (d.origins or []) if o.name == "electronic_structure"}

    def tasks(ids: List[str], fields: List[str]) -> List[Any]:
        return [t for i in range(0, len(ids), 100) for t in mpr.materials.tasks.search(task_ids=ids[i:i + 100], fields=fields)]

    run_type = {str(t.task_id): str(t.run_type) for t in tasks(sorted(set(origin.values())), ["task_id", "run_type"])}
    out: Dict[str, Tuple[Optional[float], str]] = {
        str(d.material_id): (float(d.band_gap or 0.0), run_type.get(origin.get(str(d.material_id), ""), "unknown")) for d in docs
    }
    redo = sorted(m for m, (_, f) in out.items() if f not in SEMILOCAL_RUN_TYPES)
    if redo:
        owner = {str(t): str(m.material_id)
                 for m in mpr.materials.search(material_ids=redo, fields=["material_id", "task_ids"]) for t in m.task_ids}
        rows: Dict[str, List[Tuple[str, str, str, Optional[float]]]] = {}
        for t in tasks(sorted(owner), ["task_id", "run_type", "task_type", "output"]):
            gap = t.output.bandgap if t.output else None
            rows.setdefault(owner[str(t.task_id)], []).append((str(t.task_id), str(t.run_type), str(t.task_type), gap))
        for m in redo:
            out[m] = pick_semilocal_gap(rows.get(m, [])) or (None, out[m][1])
    return out


def _dielectric_from_mp_doc(dd: Any) -> Optional[Dict[str, float]]:
    """Electronic and total dielectric constants (scalars in the API's documents), or None.

    Near-metallic PBE gaps give meaningless values (CuGaSe2: 204), so anything above 50 is dropped.
    The committed cache was fetched before 2026-12-22 by code that lost these values; only a
    refresh with an API key fills them in.
    """
    e_inf, e_tot = dd.e_electronic, dd.e_total
    if e_inf is None or e_tot is None or not 1.5 < e_inf <= 50.0 or e_tot <= e_inf:
        return None
    return {"eps_inf": round(float(e_inf), 2), "eps_static": round(float(e_tot), 2)}


def _elasticity_from_mp_doc(ed: Any) -> Optional[Dict[str, float]]:
    """Voigt-Reuss-Hill bulk and shear moduli, or None when missing or not above 1 GPa."""
    try:
        k_vrh = float(ed.bulk_modulus.vrh) if ed.bulk_modulus and ed.bulk_modulus.vrh else 0.0
        g_vrh = float(ed.shear_modulus.vrh) if ed.shear_modulus and ed.shear_modulus.vrh else 0.0
        if k_vrh > 1.0 and g_vrh > 1.0:
            return {"k_vrh_gpa": round(k_vrh, 1), "g_vrh_gpa": round(g_vrh, 1)}
    except Exception:
        pass
    return None


def _single_valued_species(possible_species: List[str], stoich: Dict[str, int]) -> Optional[Dict[str, int]]:
    """Oxidation states from Materials Project's species list, if one per element and neutral."""
    states: Dict[str, int] = {}
    for sp in possible_species:
        el = "".join(ch for ch in sp if ch.isalpha())
        digits = "".join(ch for ch in sp if ch.isdigit())
        if el in states or not (sp.endswith("+") or sp.endswith("-")):
            return None
        states[el] = (int(digits) if digits else 1) * (-1 if sp.endswith("-") else 1)
    if set(states) != set(stoich) or sum(stoich[e] * states[e] for e in stoich) != 0:
        return None
    return states


def _mp_docs_to_record(
    d: Any,
    dielectric: Optional[Dict[str, float]],
    elasticity: Optional[Dict[str, float]],
    allow_mp_oxidation_states: bool = False,
    gap: Optional[Tuple[Optional[float], str]] = None,
) -> Optional[Dict[str, Any]]:
    """One Materials Project summary document (plus dielectric and elastic data) as a cache record.

    Returns None when no neutral integer oxidation states are found or two atoms are closer than
    1.75 angstrom. allow_mp_oxidation_states also accepts the database's own species for elements
    that are missing from PREFERRED_OX_STATES (used for named entries only). gap is the value and
    functional from _semilocal_gaps; an entry without any semilocal gap gives None.
    """
    gap_ev, gap_functional = gap or (float(d.band_gap or 0.0), "unknown")
    if gap_ev is None:
        return None
    st: Structure = d.structure
    raw_comp = {el.symbol: int(round(cnt)) for el, cnt in st.composition.reduced_composition.items()}
    # Order stoichiometry keys: cations first (alphabetical), anions second in ANION_ORDER
    cations = sorted([e for e in raw_comp if e not in ANION_ORDER])
    anions = [e for e in ANION_ORDER if e in raw_comp]
    ordered_stoich = {e: raw_comp[e] for e in cations + anions}
    ox_states = _resolve_integer_oxidation_states(ordered_stoich, list(d.possible_species or []))
    if not ox_states and allow_mp_oxidation_states:
        ox_states = _single_valued_species(list(d.possible_species or []), ordered_stoich)
    if not ox_states:
        return None
    try:
        verify_charge_neutrality(ordered_stoich, ox_states)
    except ValueError:
        return None

    if _compute_min_periodic_distance_pbc(st) < 1.75:
        return None

    return {
        "mp_id": str(d.material_id),
        "formula_pretty": str(d.formula_pretty),
        "stoichiometry": ordered_stoich,
        "oxidation_states": ox_states,
        "energy_above_hull_mev": round(float(d.energy_above_hull or 0.0) * 1000.0, 2),
        "dft_pbe_band_gap_ev": round(gap_ev, 3),
        "dft_gap_functional": gap_functional,
        "dft_is_gap_direct": bool(d.is_gap_direct),
        "is_experimentally_known": not bool(d.theoretical),
        "nsites": int(len(st)),
        "density_g_cm3": round(float(d.density or 5.5), 3),
        "volume_ang3": round(float(d.volume or st.volume), 2),
        "sg_symbol_mp": str(d.symmetry.symbol) if d.symmetry else "P1",
        "sg_number_mp": int(d.symmetry.number) if d.symmetry else 1,
        "dfpt_dielectric": dielectric,
        "dft_elasticity": elasticity,
        "structure_dict": st.as_dict(),
    }


def fetch_live_mp_semiconductors(
    cache_path: Optional[Path] = None,
    refresh: bool = False,
    max_candidates: Optional[int] = None,
    accept_hull_changes: bool = False,
    hull_refresh_list: Path = DEFAULT_REFRESH_LIST,
) -> List[Dict[str, Any]]:
    """Query the live Materials Project API (`MPRester`) or load verified public cache.

    The database's hull column is wrong for many mixed-anion compounds, so a refresh asks for a wide
    range and lets a compound in if the database's or the repaired distance is within 50 meV (hull_repair.py). It writes the
    cache (database values, unrepaired), the energy records, and `<cache>_intake.json` with the
    entries held because their hull could not be verified. If a compound of the refresh list moved or
    an energy record vanished, nothing is written unless accept_hull_changes is set.

    Never writes `MP_API_KEY` to disk. Returns every record (or the first `max_candidates`): unique, ordered,
    charge-neutral mixed-anion & lone-pair multinary semiconductors with DFT structures,
    convex hull distances, DFPT dielectric constants (when available), and Voigt-Reuss-Hill
    elastic moduli (when available).
    """
    cpath = Path(cache_path) if cache_path else _DEFAULT_MP_CACHE
    if cpath.exists() and not refresh:
        raw_list = json.loads(cpath.read_text(encoding="utf-8"))
        return raw_list[:max_candidates]

    api_key = _get_mp_api_key()
    if not api_key:
        if cpath.exists():
            return json.loads(cpath.read_text(encoding="utf-8"))[:max_candidates]
        raise RuntimeError(
            "MP_API_KEY not found in environment or .env and no cache exists at " + str(cpath)
        )

    from mp_api.client import MPRester

    docs_by_id: Dict[str, Any] = {}
    with MPRester(api_key) as mpr:
        for pair in LIVE_MP_SEARCH_PAIRS:
            docs = mpr.materials.summary.search(
                elements=pair,
                num_elements=(3, 5),
                energy_above_hull=(0.0, QUERY_LIMIT_MEV / 1000.0),
                # Was (0.12, 2.05) for the committed cache, which lost real candidates: Cu2ZnSnS4 has PBE 0.09 eV
                band_gap=(0.02, 2.50),
                num_sites=(1, 48),
                theoretical=None,
                fields=MP_SUMMARY_FIELDS,
            )
            for d in docs:
                mid = str(d.material_id)
                els = {str(e) for e in d.elements}
                if not els.issubset(ALLOWED_ROHS_CLEAN_ELEMENTS):
                    continue
                if els & LIVE_TIER1_BAN:
                    continue
                if not (els & LIVE_ACTIVE_CATIONS):
                    continue
                has_mixed_anions = len(els & set(ANION_ORDER)) >= 2
                has_lone_pair = bool(els & {"Bi", "Sb", "Sn"})
                if not (has_mixed_anions or has_lone_pair):
                    continue
                ps = set(d.possible_species or [])
                if ps & BANNED_OXO_CATION_SPECIES:
                    continue
                if d.structure is None or not d.structure.is_ordered:
                    continue
                if excluded_anion_chemistry(d.structure):
                    continue
                docs_by_id[mid] = d

        mids = sorted(docs_by_id.keys())
        gaps = _semilocal_gaps(mpr, list(docs_by_id.values()))
        diel_docs = mpr.materials.dielectric.search(
            material_ids=mids, fields=["material_id", "e_electronic", "e_total"]
        )
        elas_docs = mpr.materials.elasticity.search(
            material_ids=mids, fields=["material_id", "bulk_modulus", "shear_modulus"]
        )
        listed = json.loads(Path(hull_refresh_list).read_text(encoding="utf-8"))["compounds"]
        systems = {frozenset(str(e) for e in d.elements) for d in docs_by_id.values()}
        systems |= {frozenset(el.symbol for el in Composition(c["formula"]).elements) for c in listed}
        energies = fetch_energy_records(mpr, systems)
        version = str(mpr.get_database_version())

    diel_map = {str(dd.material_id): v for dd in diel_docs if (v := _dielectric_from_mp_doc(dd))}
    elas_map = {str(ed.material_id): v for ed in elas_docs if (v := _elasticity_from_mp_doc(ed))}

    records: List[Dict[str, Any]] = []
    for mid, d in sorted(docs_by_id.items(), key=lambda kv: (float(kv[1].energy_above_hull or 0.0), kv[0])):
        rec = _mp_docs_to_record(d, diel_map.get(mid), elas_map.get(mid), gap=gaps[mid])
        if rec is not None:
            records.append(rec)

    hull = RepairedHull(energies)
    previous = cpath.with_name(ENERGY_FILE)
    previous = previous if previous.exists() else DEFAULT_ENERGIES
    previous_records = load_energy_records(previous)
    moved = refresh_check(hull, hull_refresh_list) + vanished_records(energies, previous_records, systems)
    if moved and not accept_hull_changes:
        raise RuntimeError(f"hull refresh check failed, nothing written; {len(moved)} changes: {moved[:5]}")
    intake = split_intake(records, hull)
    kept = {r["mp_id"] for r in intake["admitted"]}
    records = [r for r in records if r["mp_id"] in kept]

    cpath.parent.mkdir(parents=True, exist_ok=True)
    cpath.write_text(json.dumps(records, indent=2), encoding="utf-8")
    save_energy_records(carry_over(energies, previous_records, systems), cpath.with_name(ENERGY_FILE), {
        "database": "Materials Project", "version": version, "license": "CC BY 4.0", "thermo_type": "GGA_GGA+U",
        "energy": "uncorrected, eV per cell; adjustments as stored, eV per cell"})
    report = json.dumps({
        "admitted": len(records),
        "rejected_by_repaired_hull": len(intake["rejected"]),
        "held_hull_not_verified": [{"mp_id": r["mp_id"], "formula": r["formula_pretty"], **r["hull_check"]} for r in intake["held"]],
        "refresh_changes": moved,
    }, indent=2) + "\n"
    cpath.with_name(cpath.stem + "_intake.json").write_text(report, encoding="utf-8")
    return records[:max_candidates]


def fetch_mp_records_by_id(ids: List[str]) -> List[Dict[str, Any]]:
    """Records for named Materials Project entries, in the order given (needs MP_API_KEY).

    Uses the same document-to-record helper as fetch_live_mp_semiconductors but none of its
    element or chemistry filters, so known absorbers outside the search space can be fetched.
    Writes nothing. Raises if an entry is missing or cannot be turned into a record.
    """
    api_key = _get_mp_api_key()
    if not api_key:
        raise RuntimeError("MP_API_KEY not found in environment or .env")
    from mp_api.client import MPRester

    with MPRester(api_key) as mpr:
        docs = {str(d.material_id): d for d in mpr.materials.summary.search(
            material_ids=list(ids), fields=MP_SUMMARY_FIELDS)}
        gaps = _semilocal_gaps(mpr, list(docs.values()))
        diel_docs = mpr.materials.dielectric.search(
            material_ids=list(ids), fields=["material_id", "e_electronic", "e_total"])
        elas_docs = mpr.materials.elasticity.search(
            material_ids=list(ids), fields=["material_id", "bulk_modulus", "shear_modulus"])
    diel_map = {str(dd.material_id): _dielectric_from_mp_doc(dd) for dd in diel_docs}
    elas_map = {str(ed.material_id): _elasticity_from_mp_doc(ed) for ed in elas_docs}
    return mp_docs_to_records_by_id(ids, docs, diel_map, elas_map, gaps)


def mp_docs_to_records_by_id(
    ids: List[str], docs: Dict[str, Any], diel_map: Dict[str, Any], elas_map: Dict[str, Any],
    gaps: Optional[Dict[str, Tuple[Optional[float], str]]] = None,
) -> List[Dict[str, Any]]:
    """Turn already fetched documents into records, one per id, or raise naming the ids that failed."""
    records: List[Dict[str, Any]] = []
    failed: List[str] = []
    for mid in ids:
        rec = None
        if mid in docs:
            rec = _mp_docs_to_record(docs[mid], diel_map.get(mid), elas_map.get(mid), allow_mp_oxidation_states=True,
                                     gap=(gaps or {}).get(mid))
        if rec is None:
            failed.append(mid)
        else:
            records.append(rec)
    if failed:
        raise RuntimeError(f"no record could be built for: {failed}")
    return records


def compute_covalent_dimensionality_from_structure(struct: Structure) -> str:
    """Algorithmically classify 3D crystal connectivity (`3D`, `Quasi-2D`, `1D-Chain`, `0D-Isolated`)
    directly from atomic coordinates using Larsen topological rank over `MinimumDistanceNN(tol=0.08)`
    and `CrystalNN` graphs.

    Accurately detects covalent 1D ribbon chalcohalides (`mp-23318 BiSCl`, `mp-23041 SbSI`)
    without bridging across inter-chain van der Waals gaps.
    """
    dim_votes: List[int] = []
    try:
        bg_md = MinimumDistanceNN(tol=0.08).get_bonded_structure(struct)
        d_md = int(get_dimensionality_larsen(bg_md))
        dim_votes.append(d_md)
    except Exception:
        pass
    try:
        bg_cnn = CrystalNN().get_bonded_structure(struct)
        d_cnn = int(get_dimensionality_larsen(bg_cnn))
        dim_votes.append(d_cnn)
    except Exception:
        pass

    if not dim_votes:
        return "3D"
    # If CrystalNN and tight MinimumDistanceNN both detect <=1D (or CrystalNN=1D), it is a 1D chain/0D cluster
    min_d = min(dim_votes)
    max_d = max(dim_votes)
    if max_d == 0:
        return "0D-Isolated"
    if max_d == 1 or (min_d == 1 and len(dim_votes) == 2 and dim_votes[1] == 1):
        return "1D-Chain"
    if 2 in dim_votes or (min_d == 1 and max_d == 2):
        return "Quasi-2D"
    # Also check strong lattice aspect ratio for layered tetragonal/hexagonal oxychalcogenides
    a, b, c = struct.lattice.abc
    if max(a, b, c) / max(0.5, min(a, b, c)) >= 2.35:
        return "Quasi-2D"
    return "3D"


def _classify_crystal_family(stoich: Dict[str, int], dim: str, sg_sym: str) -> str:
    anions = [e for e in stoich if e in ANION_ORDER]
    has_o = "O" in anions
    has_chalc = any(e in anions for e in ("S", "Se", "Te"))
    has_hal = any(e in anions for e in ("Cl", "Br", "I"))
    if has_o and has_chalc and has_hal:
        return f"{dim} Mixed Oxy-Chalcohalide ({sg_sym})"
    if has_o and has_chalc:
        return f"{dim} Oxychalcogenide ({sg_sym})"
    if has_chalc and has_hal:
        return f"{dim} Chalcohalide ({sg_sym})"
    return f"{dim} Lone-Pair Multinary Chalcogenide ({sg_sym})"


def _estimate_gap_from_mp_pbe(
    rec: Dict[str, Any], stoich: Dict[str, int], dim: str
) -> Dict[str, Any]:
    """Best-available band gap plus heuristic carrier properties for a Materials Project entry.

    The gap comes from `gap_model.resolve_gap`, in this order of preference:
    a measured optical gap for this exact entry (LITERATURE), a gap computed with the
    DFT run kit (COMPUTED_HERE), or the calibrated correction to the Materials Project
    PBE gap (HEURISTIC, coefficients in `data/gap_model.json`). `gap_basis` records which.

    The pipeline itself runs no first-principles calculation. Effective masses, dielectric
    constants, LO frequency and defect depth below remain uncalibrated heuristics.
    """
    total_atoms = max(1, sum(stoich.values()))
    pbe_gap = float(rec["dft_pbe_band_gap_ev"])
    is_direct = bool(rec["dft_is_gap_direct"])

    bi_frac = (stoich.get("Bi", 0) + stoich.get("Pb", 0)) / total_atoms
    sb_sn_frac = (stoich.get("Sb", 0) + stoich.get("Sn", 0)) / total_atoms
    i_frac = (stoich.get("I", 0) + stoich.get("Te", 0)) / total_atoms
    br_se_frac = (stoich.get("Br", 0) + stoich.get("Se", 0)) / total_atoms
    o_frac = stoich.get("O", 0) / total_atoms

    # Composition-weighted 6p/5p SOC splitting heuristic (eV)
    soc_split = round(0.03 + 0.72 * bi_frac + 0.42 * i_frac + 0.20 * (sb_sn_frac + br_se_frac), 3)

    # Dielectric constants: use MP DFPT if available, else Penn dielectric heuristic
    diel = rec.get("dfpt_dielectric")
    has_dfpt_diel = bool(
        diel and diel.get("eps_inf", 0) >= 2.5 and diel.get("eps_static", 0) > diel.get("eps_inf", 0)
    )
    if has_dfpt_diel:
        eps_inf = round(float(diel["eps_inf"]), 2)
        eps_static = round(float(diel["eps_static"]), 2)
    else:
        eps_inf = round(float(np.clip(12.2 - 2.6 * pbe_gap - 1.8 * o_frac + 2.2 * (bi_frac + sb_sn_frac), 4.8, 15.5)), 2)
        ionic_polarizability = 2.65 + 0.55 * (bi_frac + sb_sn_frac) + 0.35 * o_frac
        eps_static = round(float(eps_inf * ionic_polarizability), 2)

    # Best-available fundamental gap: measured > computed with the DFT run kit > calibrated estimate
    gap_res = resolve_gap(str(rec["mp_id"]), pbe_gap, stoich)
    gap_ind = round(float(gap_res["gap_ev"]), 2)
    # Direct gap is not known separately; the small offset is a placeholder (HEURISTIC)
    gap_dir = round(gap_ind + (0.01 if is_direct else 0.04), 2)

    # Re-synchronize gap_nosoc so soc_splitting_ev == round(gap_est_nosoc_ev - gap_est_direct_ev, 3) holds
    gap_nosoc = round(gap_dir + soc_split, 2)
    soc_split = round(gap_nosoc - gap_dir, 3)
    gap_mgga_soc = round(0.5 * (pbe_gap + gap_ind), 2)

    # Effective masses from connectivity & orbital character heuristic
    dim_penalty = 0.28 if dim in ("1D-Chain", "0D-Isolated") else (0.04 if dim == "Quasi-2D" else 0.0)
    me = round(float(np.clip(0.18 + 0.07 * gap_ind + 0.12 * o_frac - 0.06 * (bi_frac + sb_sn_frac) + dim_penalty, 0.14, 1.45)), 2)
    mh = round(float(np.clip(me * (1.38 + 0.20 * o_frac) + 0.5 * dim_penalty, 0.20, 1.95)), 2)

    avg_mass = sum(IUPAC_ATOMIC_MASSES.get(el, 50.0) * cnt for el, cnt in stoich.items()) / total_atoms
    w_lo_thz = round(float(np.clip(1.75 / math.sqrt(avg_mass / 42.0), 0.85, 2.45)), 4)

    # Computed or measured carrier data replace the composition rules when a record carries them:
    # rec["carrier_data"] = {"electron_eff_mass_m0": {"value": 0.3, "provenance": "COMPUTED_HERE"}}
    carrier = rec.get("carrier_data") or {}
    me = float(carrier.get("electron_eff_mass_m0", {}).get("value", me))
    mh = float(carrier.get("hole_eff_mass_m0", {}).get("value", mh))

    m_dom = max(me, mh)
    omega_lo = 2.0 * math.pi * w_lo_thz * 1e12
    frohlich_a = round(compute_exact_frohlich_alpha(m_dom, eps_inf, eps_static, omega_lo), 4)
    pol_mev = round(
        1000.0 * ((HBAR * omega_lo) / E_CHARGE) * (frohlich_a + 0.0159196 * (frohlich_a ** 2)),
        2,
    )

    # Defect-depth heuristic: lone-pair ns^2 s-p antibonding VBM yields shallow vacancies; d^0 (Ti4+, Zr4+) or Fe3+ yields deeper traps
    has_lone_pair = any(e in stoich for e in ("Bi", "Sb", "Sn"))
    has_d0_or_fe = any(e in stoich for e in ("Ti", "Zr", "Fe"))
    if has_d0_or_fe and not has_lone_pair:
        vac_el = next(e for e in ("Ti", "Zr", "Fe") if e in stoich)
        dom_vac = f"V_{vac_el} (deep d-shell SRH center)"
        def_ev = 0.24
    elif not has_lone_pair and o_frac >= 0.25:
        vac_el = "O"
        dom_vac = "V_O (deep donor)"
        def_ev = 0.19
    else:
        if "Cu" in stoich:
            vac_el = "Cu"
            dom_vac = "V_Cu (shallow acceptor, ns2-screened)"
            def_ev = 0.06
        elif "Cl" in stoich or "Br" in stoich or "I" in stoich:
            vac_el = next(e for e in ("Cl", "Br", "I") if e in stoich)
            dom_vac = f"V_{vac_el} (resonant/shallow donor, ns2 antibonding)"
            def_ev = 0.08
        else:
            vac_el = next((e for e in ("S", "Se", "O", "Te") if e in stoich), next(iter(stoich)))
            dom_vac = f"V_{vac_el} (shallow donor, ns2 antibonding)"
            def_ev = 0.07

    def_ev = float(carrier.get("deepest_defect_level_from_band_edge_ev", {}).get("value", def_ev))

    prov_overrides: Dict[str, ProvenanceTag] = {k: ProvenanceTag(v["provenance"]) for k, v in carrier.items()}
    if gap_res["basis"] != "HEURISTIC":
        prov_overrides["gap_est_indirect_ev"] = ProvenanceTag(gap_res["basis"])
    if gap_res["basis"] == "LITERATURE":
        prov_overrides["gap_error_bar_ev"] = ProvenanceTag.ASSUMED
    if has_dfpt_diel:
        prov_overrides["eps_inf"] = ProvenanceTag.MP_DFT
        prov_overrides["eps_static"] = ProvenanceTag.MP_DFT

    return {
        "pbe_gap_ev": round(pbe_gap, 2),
        "gap_est_mgga_soc_ev": gap_mgga_soc,
        "gap_est_nosoc_ev": gap_nosoc,
        "gap_est_direct_ev": gap_dir,
        "gap_est_indirect_ev": gap_ind,
        "gap_error_bar_ev": float(gap_res["sigma_ev"]),
        "gap_basis": str(gap_res["basis"]),
        "gap_source": str(gap_res["source"]),
        "gap_heuristic_ev": float(gap_res["gap_heuristic_ev"]),
        "measured_polymorph_mp_id": gap_res.get("measured_polymorph_mp_id"),
        "measured_polymorph_gap_ev": gap_res.get("measured_polymorph_gap_ev"),
        "soc_splitting_ev": soc_split,
        "electron_eff_mass_m0": me,
        "hole_eff_mass_m0": mh,
        "eps_inf": eps_inf,
        "eps_static": eps_static,
        "lo_phonon_freq_thz": w_lo_thz,
        "frohlich_alpha": frohlich_a,
        "polaron_trapping_mev": pol_mev,
        "dominant_vacancy_element": vac_el,
        "dominant_vacancy_defect": dom_vac,
        "deepest_defect_level_from_band_edge_ev": def_ev,
        "provenance": prov_overrides,
    }


def _evaluate_structure_ion_migration_barrier(struct: Structure, stoich: Dict[str, int]) -> float:
    """Compute 3D structure-derived Cu+/Ag+ and halide ion-migration activation barrier (eV).

    Directly inspects the 3D crystal structure for short mobile-ion hops (`Cu-Cu` or `Ag-Ag` <= 3.30 A)
    in the presence of soft halide sublattices without oxide locking.
    """
    total_atoms = max(1, sum(stoich.values()))
    cu_ag = stoich.get("Cu", 0) + stoich.get("Ag", 0)
    halides = stoich.get("Cl", 0) + stoich.get("Br", 0) + stoich.get("I", 0)
    oxides = stoich.get("O", 0)

    if cu_ag == 0 and halides == 0:
        return 1.18

    # Measure minimum Cu/Ag - Cu/Ag hop distance in the 3D unit cell
    mobile_sites = [i for i, site in enumerate(struct) if site.specie.symbol in ("Cu", "Ag")]
    min_mobile_hop = 9.99
    if len(mobile_sites) >= 2:
        dm = struct.distance_matrix
        for idx_a in range(len(mobile_sites)):
            for idx_b in range(idx_a + 1, len(mobile_sites)):
                d_ab = float(dm[mobile_sites[idx_a], mobile_sites[idx_b]])
                if d_ab > 0.5 and d_ab < min_mobile_hop:
                    min_mobile_hop = d_ab

    cu_ag_frac = cu_ag / total_atoms
    hal_frac = halides / total_atoms

    if oxides > 0:
        # Rigid [M2O2] oxide layers pin monovalent cations
        return round(float(np.clip(0.84 + 0.15 * (oxides / total_atoms), 0.72, 1.25)), 2)

    if cu_ag_frac >= 0.30 and hal_frac >= 0.15 and min_mobile_hop <= 3.45:
        # Percolating Cu+/Ag+ + halide channel -> superionic drift risk (< 0.65 eV)
        return round(float(np.clip(0.38 + 0.08 * (min_mobile_hop - 2.60), 0.35, 0.58)), 2)

    if cu_ag_frac >= 0.38 and min_mobile_hop <= 3.05:
        # Dense Cu-rich chalcogenide sublattice with short Cu-Cu hops (< 3.05 A)
        return round(float(np.clip(0.48 + 0.10 * (min_mobile_hop - 2.50), 0.42, 0.62)), 2)

    return round(float(np.clip(0.76 + 0.05 * min(min_mobile_hop, 4.5) - 0.18 * hal_frac, 0.68, 1.15)), 2)


def load_negative_synthesis_priors() -> Dict[str, Any]:
    """Load the empirical LBNL 80k Impurity & A-Lab Precursor Genome negative synthesis priors."""
    if _NEGATIVE_PRIORS_PATH.exists():
        return json.loads(_NEGATIVE_PRIORS_PATH.read_text(encoding="utf-8"))
    return {
        "dataset_provenance": {},
        "chemsys_impurity_priors": {},
        "element_pair_impurity_sinks": {},
        "chalcogenide_halide_impure_recipes": [],
        "alab_precursor_genome_stalls_by_element": {},
        "alab_negative_reaction_samples": [],
    }


def build_live_mp_candidate_dossier(
    rec: Dict[str, Any],
    neg_priors: Dict[str, Any],
    ledger: ContrastiveFailureLedger,
) -> Dict[str, Any]:
    """Run all 5 physical & chemical screening stages + blinded redundancy verification on a live MP crystal."""
    mp_id = str(rec["mp_id"])
    stoich: Dict[str, int] = {str(k): int(v) for k, v in rec["stoichiometry"].items()}
    ox_states: Dict[str, int] = {str(k): int(v) for k, v in rec["oxidation_states"].items()}
    formula = canonical_formula(stoich)
    verify_charge_neutrality(stoich, ox_states)

    raw_struct = Structure.from_dict(rec["structure_dict"])
    cw = CifWriter(raw_struct, symprec=None)
    raw_cif = str(cw)
    cif_lines = ["# generated using failsmart-matengine from live Materials Project DFT structure (" + mp_id + ")"]
    for line in raw_cif.splitlines():
        if line.startswith("data_"):
            cif_lines.append(f"data_{formula}")
        else:
            cif_lines.append(line)
    cif_str = "\n".join(cif_lines) + "\n"

    parsed_struct = CifParser.from_str(cif_str, occupancy_tolerance=10.0).parse_structures(primitive=False)[0]
    bvs_gii = compute_brown_altermatt_bvs_gii(parsed_struct, ox_states)
    sga = SpacegroupAnalyzer(parsed_struct, symprec=0.1)
    sg_sym = sga.get_space_group_symbol()
    sg_num = int(sga.get_space_group_number())
    nsites_uc = int(len(parsed_struct))
    dim = compute_covalent_dimensionality_from_structure(parsed_struct)

    els = list(stoich.keys())
    enegs = [float(Element(e).X or 1.8) for e in els]
    chi_diff = round(max(enegs) - min(enegs), 2)
    tol = round(float(np.clip(1.0 - 0.04 * min(bvs_gii, 2.5), 0.78, 0.99)), 2)

    # Pre-evaluate gap heuristic to assign each MP semiconductor to Track A or Track B
    elec_dict = _estimate_gap_from_mp_pbe(rec, stoich, dim)
    elec_prov = elec_dict.pop("provenance", {})
    # Assign the layer whose target window the gap is more likely to fall in
    target_layer = best_layer(elec_dict["gap_est_indirect_ev"], elec_dict["gap_error_bar_ev"])
    family = _classify_crystal_family(stoich, dim, sg_sym)
    tier2 = [e for e in els if e in LIVE_TIER2_CONDITIONAL]
    emb = ContrastiveFailureLedger.compute_chemical_embedding(
        els, stoich, dim, sg_num, chi_diff, tol
    )

    cand = CandidateMaterial(
        candidate_id=mp_id,
        formula_reduced=formula,
        target_layer=target_layer,
        crystal_family=family,
        space_group_symbol=sg_sym,
        space_group_number=sg_num,
        nsites_unit_cell=nsites_uc,
        elements=els,
        stoichiometry=stoich,
        oxidation_states=ox_states,
        pauling_electronegativity_diff=chi_diff,
        structural_dimensionality=dim,
        tolerance_factor=tol,
        bond_valence_sum_deviation=bvs_gii,
        tier2_elements_present=tier2,
        cif_content=cif_str,
        embedding_128d=emb,
        mp_id=mp_id,
        dft_pbe_band_gap_ev=rec["dft_pbe_band_gap_ev"],
        dft_is_gap_direct=rec["dft_is_gap_direct"],
        is_experimentally_known=rec["is_experimentally_known"],
        data_source="LIVE_MP_API",
    )
    cand_dump = cand.model_dump()
    # Weak evidence adds a flag here. Only the hull distance and a measured gap reject
    # (docs/MATERIAL_EVALUATION_RULES.md, rule R2; methodology_checks.GATE_REGISTRY).
    screening_flags: List[str] = []

    def finish(dossier: Dict[str, Any]) -> Dict[str, Any]:
        if "hull_check" in rec:
            dossier["hull_check"] = rec["hull_check"]
        dossier["screening_flags"] = sorted(set(screening_flags))
        dossier["redundancy_verification"] = verify_candidate_dossier(dossier, raise_on_error=True)
        return dossier

    if toxic_elements_present(els):
        screening_flags.append("TOXIC_ELEMENT")

    # Stage 2: Live MP Convex Hull + Elasticity + Debye + 3D Structure Ion-Migration Gate
    ehull_mev = float(rec["energy_above_hull_mev"])
    hull_verified = rec.get("hull_check", {}).get("status") == VERIFIED
    elas = rec.get("dft_elasticity")
    has_mp_elasticity = bool(elas and elas.get("k_vrh_gpa", 0) > 1.0)
    if has_mp_elasticity:
        k_gpa = float(elas["k_vrh_gpa"])
        g_gpa = float(elas["g_vrh_gpa"])
    else:
        # Bond-density Gilman bulk/shear modulus heuristic from DFT volume
        vol_per_atom = float(parsed_struct.volume) / max(1, nsites_uc)
        o_frac = stoich.get("O", 0) / max(1, sum(stoich.values()))
        k_gpa = round(float(np.clip(820.0 / (vol_per_atom ** 0.95) + 22.0 * o_frac, 18.0, 115.0)), 1)
        g_gpa = round(0.51 * k_gpa, 1)

    cell_abc = tuple(float(x) for x in parsed_struct.lattice.abc)
    unit_cell_stoich = {el.symbol: int(round(cnt)) for el, cnt in parsed_struct.composition.items()}
    debye_k = compute_anderson_debye_temperature(
        k_gpa, g_gpa, cell_abc, unit_cell_stoich, cell_volume_ang3=float(parsed_struct.volume)
    )
    wmin_thz = round(float(np.clip(0.55 + 0.0032 * debye_k - 0.008 * ehull_mev, 0.35, 2.40)), 2)
    emig_ev = _evaluate_structure_ion_migration_barrier(parsed_struct, stoich)

    born_ok = (k_gpa > 15.0) and (g_gpa > 12.0)
    hull_ok = float(rec.get("entry_hull_mev", ehull_mev)) <= 50.0
    ion_ok = emig_ev >= 0.65
    passed_s2 = bool(hull_ok)
    if not born_ok:
        screening_flags.append("SOFT_LATTICE")
    if not ion_ok:
        screening_flags.append("ION_MIGRATION_HEURISTIC")

    s2_reason = None
    if not hull_ok:
        s2_reason = f"HULL_INSTABILITY: Live MP dE_hull = {ehull_mev:.1f} meV/atom (> 50 meV/atom threshold)"
        if "hull_check" in rec and not hull_verified:
            s2_reason += "; database value, hull not verified"

    # Empirical competing phases from LBNL 80k pair sinks (strictly filtered to candidate elements + O)
    pair_sinks = neg_priors.get("element_pair_impurity_sinks", {})
    comp_phases: List[str] = []
    sorted_els = sorted(els)
    allowed_sink_els = set(els) | {"O"}

    def _is_valid_sink_formula(s_str: str) -> bool:
        if not s_str or s_str.lower() in ("unknown", "none", "null", "amorphous"):
            return False
        if s_str == formula:
            return False
        try:
            c_s = Composition(s_str)
            s_els = {el.symbol for el in c_s.elements}
            return bool(s_els) and s_els.issubset(allowed_sink_els) and len(s_els) >= 2
        except Exception:
            return False

    for i in range(len(sorted_els)):
        for j in range(i + 1, len(sorted_els)):
            pk = f"{sorted_els[i]}-{sorted_els[j]}"
            for sink in pair_sinks.get(pk, []):
                if _is_valid_sink_formula(sink) and sink not in comp_phases:
                    comp_phases.append(sink)
                    if len(comp_phases) >= 4:
                        break
    # Deterministic binary decomposition fallbacks if needed
    cations_list = [e for e in els if e not in ANION_ORDER]
    anions_list = [e for e in els if e in ANION_ORDER]
    for c_el in cations_list:
        for a_el in anions_list:
            z_c = abs(ox_states.get(c_el, 2))
            z_a = abs(ox_states.get(a_el, 2))
            g_ca = math.gcd(z_c, z_a)
            n_c, n_a = z_a // g_ca, z_c // g_ca
            bin_f = f"{c_el}{n_c if n_c > 1 else ''}{a_el}{n_a if n_a > 1 else ''}"
            if bin_f != formula and bin_f not in comp_phases:
                comp_phases.append(bin_f)
    if not comp_phases:
        comp_phases = [f"{sorted_els[0]}2S3", f"{sorted_els[-1]}O"]

    stab_prov = (
        {"bulk_modulus_gpa": ProvenanceTag.MP_DFT, "shear_modulus_gpa": ProvenanceTag.MP_DFT}
        if has_mp_elasticity
        else {}
    )
    if hull_verified and rec["hull_check"]["adopted"]:  # rebuilt here from the database's energies, not its published hull column
        stab_prov["e_above_hull_0k_mev"] = ProvenanceTag.COMPUTED_HERE
    stab = StabilityReport(
        candidate_id=mp_id,
        e_above_hull_0k_mev=ehull_mev,
        g_above_hull_synth_mev=None,
        competing_hull_phases=comp_phases[:4],
        bulk_modulus_gpa=k_gpa,
        shear_modulus_gpa=g_gpa,
        born_elastic_stable=born_ok,
        omega_min_heuristic_thz=wmin_thz,
        debye_temperature_k=debye_k,
        dynamically_stable=None,
        ion_migration_barrier_ev=emig_ev,
        ion_migration_stable=ion_ok,
        passed_stage2=passed_s2,
        failure_reason=s2_reason,
        provenance=stab_prov,
    )
    stab_dump = stab.model_dump()

    if not passed_s2:
        dossier = {
            "candidate": cand_dump,
            "stage_reached": 2,
            "status": "REJECTED",
            "primary_failure_mode": (s2_reason or "STAGE2_FAIL").split(":")[0],
            "reason": s2_reason,
            "stability": stab_dump,
        }
        return finish(dossier)

    # Stage 3: Retrosynthesis grounded in LBNL 80k Impurity Dataset + A-Lab Precursor Genome
    chemsys_key = "-".join(sorted(els))
    cs_prior = neg_priors.get("chemsys_impurity_priors", {}).get(chemsys_key, {})
    has_refractory = any(e in els for e in ("Ba", "Sr", "Ca", "Mg", "Zr", "Ti"))

    if has_refractory:
        base_temp_c = float(cs_prior.get("median_temp_c") or (920.0 if any(e in els for e in ("Zr", "Ti")) else 680.0))
        temp_c = max(580.0, base_temp_c)
    else:
        # Solution / solvothermal / halide-flux low-T synthesis window for lone-pair pnictogen/chalcohalides
        has_halide = any(e in els for e in ("Cl", "Br", "I"))
        temp_c = 335.0 if has_halide else 375.0

    # Raw impurity rate of published recipes for this chemical system (None without recipes).
    # The estimate with its interval is in `synthesis_evidence`; neither ever rejects.
    n_prior_recipes = int(cs_prior.get("pure_count", 0)) + int(cs_prior.get("impure_count", 0))
    sink_risk: Optional[float] = (
        round(float(cs_prior["impurity_rate"]), 4)
        if (n_prior_recipes > 0 and cs_prior.get("impurity_rate") is not None)
        else None
    )

    raw_cs_sinks = [s for s in (cs_prior.get("top_impurities") or []) if _is_valid_sink_formula(s)]
    sinks = list(dict.fromkeys(raw_cs_sinks + comp_phases))[:4]
    if not sinks:
        sinks = comp_phases[:2]

    thickness_nm = 260.0 if target_layer == "TOP_ACTIVE_GLASS_185EV" else 340.0
    cost_m2 = compute_active_layer_cost_usd_m2(stoich, thickness_nm, float(parsed_struct.density))
    vap_pa = compute_antoine_vapor_pressure_pa(stoich, temp_c)
    pbx_mol = compute_pourbaix_max_dissolution(formula, stoich)
    synth_score, _, _ = ledger.score_contrastive_risk(emb)

    temp_ok = temp_c <= 500.0
    pbx_ok = pbx_mol <= 1.0e-6
    cost_ok = cost_m2 <= 0.50
    syn_evidence = synthesis_evidence(els)
    if not temp_ok:
        screening_flags.append("HIGH_TEMPERATURE_ROUTE_EXPECTED")
    if not pbx_ok:
        screening_flags.append("AQUEOUS_LEACHING_HEURISTIC")
    if not cost_ok:
        screening_flags.append("HIGH_ELEMENT_COST")
    if "SYNTHESIS_IMPURITY_RISK" in syn_evidence["flags"]:
        screening_flags.append("SYNTHESIS_IMPURITY_RISK")

    precursors = [f"{e}-Precursor" for e in els[:3]]
    synth = SynthesisRouteReport(
        candidate_id=mp_id,
        recommended_route=f"Low-T Solution / Halide-Assisted Anneal ({temp_c:.0f} C)" if temp_c <= 500 else f"High-T Solid-State Calcination ({temp_c:.0f} C)",
        precursors=precursors,
        min_synthesis_temp_c=round(temp_c, 1),
        rxn_driving_force_mev_atom=round(-145.0 + 0.8 * ehull_mev, 2),
        competing_impurity_sinks=sinks[:4],
        impurity_sink_risk_score=sink_risk,
        halide_volatility_pressure_pa=round(vap_pa, 3),
        pourbaix_max_dissolution_mol_l=float(f"{pbx_mol:.3e}"),
        pourbaix_stable_ph4_to_9=pbx_ok,
        active_layer_cost_usd_m2=cost_m2,
        contrastive_synthesizability_score=synth_score,
        synthesis_evidence=syn_evidence,
        passed_stage3=True,
        failure_reason=None,
    )
    synth_dump = synth.model_dump()

    # Gate A: Adversarial Red-Team Pre-DFT Veto (Topological 0D/1D Polaron Connectivity)
    # Anion mixing enthalpy and TCO interfacial reaction energy are not computed at Gate A -> None ("NOT_EVALUATED").
    hmix = None
    seg_risk = "NOT_EVALUATED"
    tco_rxn = None
    polaron_flag = dim in ("0D-Isolated", "1D-Chain")

    if polaron_flag:
        screening_flags.append("LOW_DIMENSIONAL_ORIENTATION_REQUIRED")
        critique = (
            f"FLAG: {dim} bonding network in the Materials Project structure ({mp_id} {formula}, "
            f"{sg_sym}). Films need the chains or ribbons oriented along the current direction."
        )
    else:
        critique = (
            f"PROMOTE: {dim} framework ({sg_sym}) passes topological connectivity check "
            "(anion mixing and TCO reaction not evaluated at Gate A)."
        )

    gate_a = AdversarialAuditReport(
        candidate_id=mp_id,
        gate_stage="GATE_A_PRE_DFT",
        anion_mixing_enthalpy_mev=hmix,
        photo_segregation_risk=seg_risk,
        tco_interface_rxn_energy_mev=tco_rxn,
        tco_compatible=None,
        polaron_dimensionality_flag=polaron_flag,
        epistemic_uncertainty_flag=False,
        decision="PROMOTE",
        critique_summary=critique,
        primary_failure_mode=None,
    )
    gate_a_dump = gate_a.model_dump()

    # Stage 4 & 5: Heuristic Gap/Polaron/Defect Prescreen & Sequential 4T Optics
    # Window gate: keep the candidate if its target window lies within one error bar of the gap.
    # The error bar depends on the basis: measured (LITERATURE), computed (COMPUTED_HERE) or the
    # calibrated estimate's leave-one-out RMSE (HEURISTIC). See gap_model.py.
    eg = elec_dict["gap_est_indirect_ev"]
    gap_err_bar = elec_dict["gap_error_bar_ev"]
    gap_basis = elec_dict["gap_basis"]
    w_lo, w_hi = GAP_WINDOWS[target_layer]
    gap_ok = within_one_sigma(eg, gap_err_bar, target_layer)
    win_prob = window_probability(eg, gap_err_bar, target_layer)
    elec_dict["window_probability"] = win_prob

    mass_ok = max(elec_dict["electron_eff_mass_m0"], elec_dict["hole_eff_mass_m0"]) <= 0.80 and elec_dict["frohlich_alpha"] <= 5.0
    srh_ok = elec_dict["deepest_defect_level_from_band_edge_ev"] <= 0.15
    # Masses and defect depths flag, whatever their source. A name ending in _HEURISTIC means a
    # composition rule, one ending in _REPORTED a value computed here or taken from the literature.
    strong = {"COMPUTED_HERE", "LITERATURE"}
    mass_basis = [
        ProvenanceTag(elec_prov.get(k, ProvenanceTag.HEURISTIC)).value
        for k in ("electron_eff_mass_m0", "hole_eff_mass_m0")
    ]
    srh_basis = ProvenanceTag(
        elec_prov.get("deepest_defect_level_from_band_edge_ev", ProvenanceTag.HEURISTIC)
    ).value
    gap_rejects = not gap_ok and gap_basis == "LITERATURE"  # a computed gap only flags (decision D53)
    heuristic_flags: List[str] = []
    if not mass_ok:
        reported = all(b in strong for b in mass_basis)
        heuristic_flags.append("HEAVY_CARRIER_MASS_REPORTED" if reported else "HEAVY_CARRIER_MASS_HEURISTIC")
    if not srh_ok:
        heuristic_flags.append("DEEP_DEFECT_REPORTED" if srh_basis in strong else "DEEP_DEFECT_HEURISTIC")
    screening_flags.extend(heuristic_flags)
    if not gap_ok and not gap_rejects:
        screening_flags.append("LOW_WINDOW_PROBABILITY")
    passed_s4 = not gap_rejects

    s4_reason = None
    if gap_rejects:
        s4_reason = (
            f"BANDGAP_OUT_OF_WINDOW: fundamental gap = {eg:.2f} +/- {gap_err_bar:.2f} eV ({gap_basis}; "
            f"MP PBE = {rec['dft_pbe_band_gap_ev']:.2f} eV, P_win = {win_prob:.3f}) misses {target_layer} "
            f"1-sigma window [{w_lo - gap_err_bar:.2f}, {w_hi + gap_err_bar:.2f}] eV"
        )

    elec = ElectronicDefectReport(
        candidate_id=mp_id,
        srh_recombination_safe=srh_ok,
        heuristic_flags=heuristic_flags,
        passed_stage4_and_5=passed_s4,
        failure_reason=s4_reason,
        provenance=elec_prov,
        **elec_dict,
    )
    elec_dump = elec.model_dump()

    opt_dict = compute_4t_tandem_optics_wavelength_grid(
        target_layer=target_layer,
        eg_ind_ev=elec.gap_est_indirect_ev,
        eg_dir_ev=elec.gap_est_direct_ev,
        eps_inf=elec.eps_inf,
        thickness_nm=thickness_nm,
        candidate_id=mp_id,
    )
    opt = OpticalTandemReport(**opt_dict)
    opt_dump = _beside_silicon_alone(opt.model_dump())

    # Every compound gets the same absorption constants, so the optical thresholds only repeat the
    # gap. They raise no flag: absorption is not evaluated (scorecard field "absorption").
    passed_all_stages = bool(elec.passed_stage4_and_5)
    final_reason = elec.failure_reason

    dossier = {
        "candidate": cand_dump,
        "stage_reached": 5 if passed_all_stages else 4,
        "status": "PROMOTED" if passed_all_stages else "REJECTED",
        "primary_failure_mode": None if passed_all_stages else (final_reason or "STAGE4_5_FAIL").split(":")[0],
        "reason": None if passed_all_stages else final_reason,
        "stability": stab_dump,
        "synthesis": synth_dump,
        "gate_a": gate_a_dump,
        "electronics": elec_dump,
        "optics": opt_dump,
    }
    return finish(dossier)


DEVICE_MODEL_EXEMPLARS_PER_LAYER = 4


def _beside_silicon_alone(dump: Dict[str, Any]) -> Dict[str, Any]:
    """Add the efficiency of the uncovered silicon cell of the same radiative model."""
    dump["silicon_alone_radiative_percent"] = silicon_alone_radiative_percent()
    dump["provenance"]["silicon_alone_radiative_percent"] = ProvenanceTag.HEURISTIC
    return dump


def build_ranked_shortlist(
    finalists: List[Dict[str, Any]],
    all_dossiers: List[Dict[str, Any]],
    raw_mp_records: List[Dict[str, Any]],
) -> Dict[str, Any]:
    """Shortlist ranked by window probability, plus what the measured gaps ruled out.

    `not_excluded` is every entry that passed all gates. It is a queue for first-principles
    calculation, not a list of predicted absorbers: with an estimated gap the window
    probability cannot exceed roughly 0.18.
    """
    known = {str(r["mp_id"]): bool(r.get("is_experimentally_known")) for r in raw_mp_records}

    def row(d: Dict[str, Any]) -> Dict[str, Any]:
        c, e = d["candidate"], d["electronics"]
        cid = c["candidate_id"]
        return {
            "candidate_id": cid,
            "formula_reduced": c["formula_reduced"],
            "target_layer": c["target_layer"],
            "gap_ev": e["gap_est_indirect_ev"],
            "gap_sigma_ev": e["gap_error_bar_ev"],
            "gap_basis": e["gap_basis"],
            "gap_source": e.get("gap_source"),
            "mp_pbe_gap_ev": e["pbe_gap_ev"],
            "window_probability": e["window_probability"],
            "is_experimentally_known": known.get(cid, False),
            "e_above_hull_mev": d["stability"]["e_above_hull_0k_mev"],
            "database_hull_mev": d.get("hull_check", {}).get("database_hull_mev"),
            "repaired_hull_mev": d.get("hull_check", {}).get("repaired_hull_mev"),
            "hull_status": d.get("hull_check", {}).get("status"),
            "nsites": c["nsites_unit_cell"],
            "measured_polymorph_mp_id": e.get("measured_polymorph_mp_id"),
            "measured_polymorph_gap_ev": e.get("measured_polymorph_gap_ev"),
            "screening_flags": d["screening_flags"],
        }

    not_excluded = [row(d) for d in finalists]
    excluded_by_known_gap = [
        {**row(d), "reason": d.get("reason")}
        for d in all_dossiers
        if d.get("electronics")
        and d["electronics"]["gap_basis"] == "LITERATURE"
        and d["status"] == "REJECTED"
        and d.get("stage_reached") == 4
    ]
    return {
        "not_excluded": not_excluded,
        "dft_queue": [],  # filled by finalise_queue once the scorecards exist
        "excluded_by_known_gap": excluded_by_known_gap,
        "max_window_probability_for_estimated_gap": {
            layer: window_probability(0.5 * (lo + hi), float(load_gap_model()["sigma_ev"]), layer)
            for layer, (lo, hi) in GAP_WINDOWS.items()
        },
    }


def finalise_queue(summary: Dict[str, Any]) -> None:
    """Add scorecards to the summary and order the calculation queue by expected in-window
    results per unit cost (tasks F1 and V6)."""
    from .failure_evidence import build_scorecards

    shortlist = summary["ranked_shortlist"]
    ordered = queue_from_summary(summary)
    by_id = {r["candidate_id"]: r for r in ordered}
    for row in shortlist["not_excluded"]:
        q = by_id.get(row["candidate_id"])
        if q is not None:
            for key in ("queue_class", "relative_cost", "queue_priority"):
                row[key] = q[key]
    shortlist["dft_queue"] = [r["candidate_id"] for r in ordered]
    shortlist["queue_cost_exponent"] = RULES_V["cost_exponent"]
    summary["scorecards"] = build_scorecards(summary)


def compute_cross_layer_4t_stack_wavelength(
    top_dossier: Dict[str, Any],
    bottom_dossier: Dict[str, Any],
    include_rear_ir_cell: bool = False,
) -> CrossLayerTandemPair:
    """Pair a discovered Track A Top Active Glass finalist with a discovered Track B Bottom IR Scavenger
    finalist around the 1.12 eV bifacial c-Si anchor and check against photon-energy Simpson quadrature.
    """
    _ = include_rear_ir_cell
    c_top = top_dossier["candidate"]
    e_top = top_dossier["electronics"]
    o_top = top_dossier["optics"]
    s_top = top_dossier["synthesis"]

    c_bot = bottom_dossier["candidate"]
    e_bot = bottom_dossier["electronics"]
    o_bot = bottom_dossier["optics"]
    s_bot = bottom_dossier["synthesis"]

    eg_ind_1 = float(e_top["gap_est_indirect_ev"])
    eg_dir_1 = float(e_top["gap_est_direct_ev"])
    eps_inf_1 = float(e_top["eps_inf"])
    d1_nm = float(o_top["film_thickness_nm"])
    d1_m = d1_nm * 1e-9

    eg_ind_3 = float(e_bot["gap_est_indirect_ev"])
    eg_dir_3 = float(e_bot["gap_est_direct_ev"])
    eps_inf_3 = float(e_bot["eps_inf"])
    d3_nm = float(o_bot["film_thickness_nm"])
    d3_m = d3_nm * 1e-9

    # Layer 1 (Top Active Glass — double-pass Beer-Lambert)
    n1 = math.sqrt(eps_inf_1)
    alpha1 = 1.2e5 * (np.maximum(0.0, _AM15G_E_EV - eg_ind_1) ** 2) + 2.8e7 * np.sqrt(np.maximum(0.0, _AM15G_E_EV - eg_dir_1))
    fabs1 = 1.0 - np.exp(-2.0 * alpha1 * d1_m)
    a1 = 0.98 * fabs1
    _, _, _, eta_top = _solve_cell_iv(a1, _AM15G_PHI_SUN, eg_dir_1, eg_ind_1)

    t_tco = np.exp(-2.0 * (0.015 + 0.028 * (_AM15G_WL_NM / 1000.0) ** 2))
    r_fresnel_1 = 0.25 * ((n1 - 1.85) / (n1 + 1.85)) ** 2
    t_stack_1 = (1.0 - 0.020 - 0.020 - r_fresnel_1) * (1.0 - fabs1) * t_tco
    phi2 = _AM15G_PHI_SUN * t_stack_1

    mask_sub = (_AM15G_E_EV >= 0.75) & (_AM15G_E_EV <= (eg_ind_1 - 0.02))
    flux_sub = float(np.trapezoid(_AM15G_PHI_SUN[mask_sub], _AM15G_WL_NM[mask_sub]))
    sub_trans = float(np.trapezoid(t_stack_1[mask_sub] * _AM15G_PHI_SUN[mask_sub], _AM15G_WL_NM[mask_sub]) / max(1e-12, flux_sub) * 100.0)

    # Layer 2 (Crystalline Silicon Wafer, 1.12 eV, 160 um)
    d_si_m = 160e-6
    alpha_si = 1.1e5 * (np.maximum(0.0, _AM15G_E_EV - 1.12) ** 2) + 1.5e7 * np.sqrt(np.maximum(0.0, _AM15G_E_EV - 3.40))
    fabs_si_2l = (49.0 * alpha_si * d_si_m) / (1.0 + 49.0 * alpha_si * d_si_m)
    _, _, _, eta_si_2l = _solve_cell_iv(0.98 * fabs_si_2l, phi2, 1.12, 1.12, j0_fixed=1.2e-12)

    fabs_si_3l = (16.0 * alpha_si * d_si_m) / (1.0 + 16.0 * alpha_si * d_si_m)
    _, _, _, eta_si_3l = _solve_cell_iv(0.98 * fabs_si_3l, phi2, 1.12, 1.12, j0_fixed=1.2e-12)

    t_si_fca_low = np.exp(-0.08 * (_AM15G_WL_NM / 1200.0) ** 2)
    t_si_fca_std = np.exp(-0.38 * (_AM15G_WL_NM / 1200.0) ** 2)
    phi3_low = phi2 * 0.96 * (1.0 - fabs_si_3l) * t_si_fca_low
    phi3_std = phi2 * 0.96 * (1.0 - fabs_si_3l) * t_si_fca_std

    # Layer 3 (Bottom IR Scavenger — double-pass Beer-Lambert)
    alpha3 = 1.2e5 * (np.maximum(0.0, _AM15G_E_EV - eg_ind_3) ** 2) + 2.8e7 * np.sqrt(np.maximum(0.0, _AM15G_E_EV - eg_dir_3))
    fabs3 = 1.0 - np.exp(-2.0 * alpha3 * d3_m)
    a3 = 0.98 * fabs3
    _, _, _, eta_bot_low = _solve_cell_iv(a3, phi3_low, eg_dir_3, eg_ind_3)
    _, _, _, eta_bot_std = _solve_cell_iv(a3, phi3_std, eg_dir_3, eg_ind_3)

    tandem_2l = round(eta_top + eta_si_2l, 2)
    tandem_4t_std = round(eta_top + eta_si_3l + eta_bot_std, 2)
    tandem_4t_low = round(eta_top + eta_si_3l + eta_bot_low, 2)

    # Blinded Independent Verifier Cross-Check in Photon-Energy Space (Simpson 1/3)
    sim_res = independently_verify_cross_layer_4t_pair(
        eg_ind_1=eg_ind_1,
        eg_dir_1=eg_dir_1,
        eps_inf_1=eps_inf_1,
        thickness_nm_1=d1_nm,
        eg_ind_3=eg_ind_3,
        eg_dir_3=eg_dir_3,
        eps_inf_3=eps_inf_3,
        thickness_nm_3=d3_nm,
    )
    sim_diff = round(abs(tandem_4t_low - sim_res["tandem_4t_low_fca_total_eff_percent"]), 4)
    if sim_diff > 0.10 or not sim_res["photon_conservation_holds"]:
        raise AssertionError(
            f"REDUNDANCY_MISMATCH_BLOCK: Cross-layer 4T pair {c_top['candidate_id']}+{c_bot['candidate_id']} "
            f"discrepancy {sim_diff:.4f}% > 0.10%"
        )

    return CrossLayerTandemPair(
        pair_id=f"{c_top['candidate_id']}__{c_bot['candidate_id']}",
        top_mp_id=c_top["candidate_id"],
        top_formula=c_top["formula_reduced"],
        top_eg_ind_ev=eg_ind_1,
        top_eg_dir_ev=eg_dir_1,
        bottom_mp_id=c_bot["candidate_id"],
        bottom_formula=c_bot["formula_reduced"],
        bottom_eg_ind_ev=eg_ind_3,
        bottom_eg_dir_ev=eg_dir_3,
        top_cell_eff_percent=round(eta_top, 2),
        sub_bandgap_transmittance_percent=round(sub_trans, 2),
        si_middle_cell_eff_percent=round(eta_si_3l, 2),
        bottom_ir_std_si_eff_percent=round(eta_bot_std, 2),
        bottom_ir_low_fca_eff_percent=round(eta_bot_low, 2),
        tandem_2layer_si_eff_percent=tandem_2l,
        tandem_4t_std_si_fca_eff_percent=tandem_4t_std,
        tandem_4t_low_fca_total_eff_percent=tandem_4t_low,
        combined_active_cost_usd_m2=round(float(s_top["active_layer_cost_usd_m2"]) + float(s_bot["active_layer_cost_usd_m2"]), 4),
        photon_conservation_verified=bool(sim_res["photon_conservation_holds"]),
        redundancy_simpson_diff_percent=sim_diff,
    )


def write_failsmart_dashboard_html(summary: Dict[str, Any], html_path: Path) -> None:
    """Write standalone HTML dashboard generated directly from campaign summary JSON."""
    counts = summary["funnel_counts"]
    p11b_rows = [
        {
            "stack": f"{r['top_formula']} + c-Si (+ {r['bottom_formula']} opt.)",
            "ids": r["pair_id"],
            "rad": (
                f"{r['radiative_2l_mono_pce_percent']:.2f}% (2L)"
                if r["radiative_3l_mono_pce_percent"] is None
                else f"{r['radiative_2l_mono_pce_percent']:.2f}% (2L) / {r['radiative_3l_mono_pce_percent']:.2f}% (3L)"
            ),
            "mono_tiers": (
                f"{r['demonstrated_2l_mono_pce_percent']:.2f}% | "
                f"{r['stretch_2l_mono_pce_percent']:.2f}% | "
                f"{r['ceiling_2l_mono_pce_percent']:.2f}%"
            ),
            "si_rad": f"{r['silicon_alone_radiative_percent']:.2f}%",
            "si_mono": f"{r['path0_si_mono_pce_percent']:.2f}%",
            "si_p2": f"{r['path0_si_bif20_equivalent_power_density_mw_cm2']:.2f} mW/cm2",
            "si_lcoe": f"{r['path0_utility_lcoe_cents_kwh']:.3f} c/kWh",
            "p2": f"{r['path2_2l_bif20_equivalent_power_density_mw_cm2']:.2f} mW/cm2 (${r['path2_module_cost_usd_m2']:.2f}/m2)",
            "p2_lcoe": f"{r['demonstrated_path2_utility_lcoe_cents_kwh']:.3f} (dem) / {r['path2_utility_lcoe_cents_kwh']:.3f} (ceil) c/kWh",
            "p1": (
                f"Break-even: {r['utility_breakeven_top_pce_percent']:.2f}% (util) / {r['rooftop_breakeven_top_pce_percent']:.2f}% (roof) / {r['optics_only_breakeven_top_pce_percent']:.2f}% (opt)"
                if r["path1_3l_bif20_equivalent_power_density_mw_cm2"] is None
                else f"{r['path1_3l_bif20_equivalent_power_density_mw_cm2']:.2f} mW/cm2 (${r['path1_module_cost_usd_m2']:.2f}/m2, {r['path1_utility_lcoe_cents_kwh']:.3f} c)"
            ),
            "flags": ", ".join(r["device_flags"]) or "-",
            "sha": r["sha256_digest"][:8],
        }
        for r in summary["phase11b_realistic_commercialization_dossiers"][:10]
    ]
    p11a_rows = [
        {
            "id": r["candidate_id"],
            "f": r["formula_reduced"],
            "role": r["target_layer"],
            "hull": "not evaluated" if r["mp_gga_hull_mev_per_atom"] is None else f"{r['mp_gga_hull_mev_per_atom']:.2f} meV",
            "win": (
                "not evaluated"
                if r["anion_chempot_window_ev"] is None
                else f"{r['anion_chempot_window_ev']:.3f} / {r['min_cation_chempot_window_ev']:.3f} eV"
            ),
            "rxn": (
                "not evaluated"
                if r["rxn_sno2_mev_per_atom"] is None
                else f"{r['rxn_sno2_mev_per_atom']:.2f} / {r['rxn_in2o3_mev_per_atom']:.2f} / {r['rxn_tio2_mev_per_atom']:.2f}"
            ),
            "etl": f"{r['contact_alignment_class']}: " + (
                "not evaluated"
                if r["best_cbo_ev"] is None
                else f"{r['recommended_etl_barrier']} ({r['best_cbo_ev']:+.2f} eV)"
            ),
            "pen": (
                f"not evaluated / {r['antisite_voltage_penalty_v']:.3f} V"
                if r["contact_voltage_penalty_v"] is None
                else f"{r['contact_voltage_penalty_v']:.3f} / {r['antisite_voltage_penalty_v']:.3f} V"
                + (
                    f" (unresolved contact loss of {r['unresolved_contact_penalty_v']:.3f} V not counted)"
                    if r["unresolved_contact_penalty_v"]
                    else ""
                )
            ),
            "sha": r["sha256_digest"][:8],
        }
        for r in summary["phase11a_synthesis_contact_dossiers"]
    ]
    p9a_rows = [
        {
            "id": r["candidate_id"],
            "formula": r["formula_reduced"],
            "mfu": f"{r['formula_unit_molar_mass_g_mol']:.2f} g/mol",
            "mass10": f"{r['target_product_mass_g']:.4f} g",
            "temp": f"{r['synthesis_temperature_c']:.0f} C ({r['dwell_time_hours']:.1f} h)",
            "sc": (
                f"{r['supercell_dims'][0]}x{r['supercell_dims'][1]}x{r['supercell_dims'][2]} "
                f"({r['supercell_total_sites']} sites, d_perp={r['supercell_min_image_dist_ang']:.2f} A)"
            ),
            "vac": f"V_{r['dominant_vacancy_element']} ({r['dominant_vacancy_species']})",
            "pc_img": f"{r['point_charge_image_estimate_ev']:.3f} / {r['point_charge_image_estimate_q2_ev']:.3f} eV",
            "sha": r["sha256_digest"][:8],
        }
        for r in summary["lab_synthesis_and_defect_dossiers"]
    ]

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>FailSmart-MatEngine — Provenance-Tagged Screening &amp; TMM Dashboard</title>
<style>
  :root {{
    --bg: #0b0f19; --panel: #111827; --panel-alt: #1e293b; --border: #334155;
    --text: #f8fafc; --muted: #94a3b8; --accent: #38bdf8; --emerald: #10b981; --amber: #f59e0b;
    --mono: 'JetBrains Mono', ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
    --sans: 'Inter', -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
  }}
  * {{ box-sizing: border-box; margin: 0; padding: 0; }}
  body {{ background: var(--bg); color: var(--text); font-family: var(--sans); padding: 16px; line-height: 1.45; }}
  .header {{ padding-bottom: 14px; border-bottom: 1px solid var(--border); margin-bottom: 16px; }}
  .header h1 {{ font-size: 1.15rem; font-weight: 700; }}
  .subtitle {{ font-size: 0.78rem; color: var(--muted); margin-top: 4px; }}
  .notice {{ background: rgba(245,158,11,0.12); border: 1px solid rgba(245,158,11,0.4); color: var(--amber); padding: 8px 12px; border-radius: 6px; font-size: 0.75rem; margin-bottom: 14px; }}
  .kpi-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(180px, 1fr)); gap: 10px; margin-bottom: 16px; }}
  .kpi-card {{ background: var(--panel); border: 1px solid var(--border); border-radius: 8px; padding: 10px 12px; }}
  .kpi-label {{ font-size: 0.67rem; text-transform: uppercase; color: var(--muted); }}
  .kpi-value {{ font-family: var(--mono); font-size: 1.05rem; font-weight: 700; margin-top: 4px; color: var(--accent); }}
  .tabs {{ display: flex; gap: 8px; margin-bottom: 12px; flex-wrap: wrap; }}
  .tab-btn {{ background: var(--panel); color: var(--muted); border: 1px solid var(--border); padding: 6px 12px; border-radius: 6px; font-size: 0.74rem; font-weight: 600; cursor: pointer; }}
  .tab-btn.active {{ background: rgba(56,189,248,0.15); color: var(--accent); border-color: var(--accent); }}
  .table-wrap {{ background: var(--panel); border: 1px solid var(--border); border-radius: 8px; overflow-x: auto; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 0.73rem; }}
  th, td {{ padding: 8px 10px; text-align: left; border-bottom: 1px solid rgba(51,65,85,0.6); white-space: nowrap; }}
  th {{ background: var(--panel-alt); color: var(--muted); font-weight: 600; text-transform: uppercase; font-size: 0.65rem; }}
  .mono {{ font-family: var(--mono); }}
</style>
</head>
<body>
  <div class="header">
    <h1>FailSmart-MatEngine — Provenance-Tagged Prescreening &amp; Coherent TMM Dashboard</h1>
    <div class="subtitle">Generated directly from <code>outputs/live_mp_discovery_summary.json</code></div>
  </div>
  <div class="notice">
    Provenance notice: Crystal structures and convex-hull energies are <code>MP_DFT</code>; band-gap shifts, pair-spring Gamma frequencies, ion-migration barriers, and defect depths are <code>HEURISTIC</code> estimates (phonons are machine-learned; hybrid DFT for a few compounds only; NEB and charged defect supercells not run). Efficiencies and costs come from an idealised model, not from devices.
  </div>
  <div class="kpi-grid">
    <div class="kpi-card">
      <div class="kpi-label">MP Funnel Counts</div>
      <div class="kpi-value">{counts['stage1_live_mp_ingested']} &rarr; {counts['stage2_hull_stable']} &rarr; {counts['stage3_synthesis_flags_assigned']} &rarr; {counts['gate_a_promoted_to_dft']} &rarr; {counts['stage4_5_prescreen_finalists']}</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Prescreen Finalists</div>
      <div class="kpi-value">{counts['top_active_glass_finalists']} Top / {counts['bottom_ir_scavenger_finalists']} Bottom</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Cross-Layer Pairs</div>
      <div class="kpi-value">{len(summary['cross_layer_4t_tandem_pairs'])} Optical / {len(summary['phase11b_realistic_commercialization_dossiers'])} Phase-11B</div>
    </div>
  </div>
  <div class="tabs">
    <button class="tab-btn active" onclick="switchTab('P11B', this)">Phase 11B/11C: Non-Radiative Sensitivity &amp; LCOE</button>
    <button class="tab-btn" onclick="switchTab('P11A', this)">Phase 11A: MP Hull Windows &amp; TCO Reactivity ({len(p11a_rows)})</button>
    <button class="tab-btn" onclick="switchTab('P9A', this)">Phase 9A: 10 mmol Batch &amp; Neutral Vacancy Supercells ({len(p9a_rows)})</button>
  </div>
  <div class="table-wrap" id="table-container"></div>
<script>
const P11B = {json.dumps(p11b_rows)};
const P11A = {json.dumps(p11a_rows)};
const P9A = {json.dumps(p9a_rows)};
function switchTab(tab, btn) {{
  document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
  btn.classList.add('active');
  const c = document.getElementById('table-container');
  if (tab === 'P11B') {{
    let h = '<table><thead><tr><th>Stack</th><th>Radiative (Mono / Bif20)</th><th>2L Mono Tiers</th><th>Path 2 (2L)</th><th>Path 2 utility LCOE</th><th>Top cell needed to match silicon</th><th>Cannot be built as modelled</th><th>Digest</th></tr></thead><tbody>';
    P11B.forEach(r => {{ h += `<tr><td><strong>${{r.stack}}</strong><br/><span class="mono">${{r.ids}}</span></td><td class="mono">${{r.rad}}<br/>silicon alone: ${{r.si_rad}}</td><td class="mono">${{r.mono_tiers}}<br/>silicon alone: ${{r.si_mono}}</td><td class="mono">${{r.p2}}<br/>silicon alone: ${{r.si_p2}}</td><td class="mono">${{r.p2_lcoe}}<br/>silicon alone: ${{r.si_lcoe}}</td><td class="mono">${{r.p1}}</td><td class="mono">${{r.flags}}</td><td class="mono">${{r.sha}}</td></tr>`; }});
    c.innerHTML = h + '</tbody></table>';
  }} else if (tab === 'P11A') {{
    let h = '<table><thead><tr><th>Formula (MP ID)</th><th>Layer</th><th>MP Hull</th><th>Window (Anion / Cation)</th><th>TCO Rxn SnO2 / In2O3 / TiO2 (meV/at)</th><th>Contact estimate (0.59 eV error, cannot rank contacts)</th><th>Penalties (Contact / Antisite)</th><th>Digest</th></tr></thead><tbody>';
    P11A.forEach(r => {{ h += `<tr><td><strong>${{r.f}}</strong> <span class="mono">(${{r.id}})</span></td><td>${{r.role}}</td><td class="mono">${{r.hull}}</td><td class="mono">${{r.win}}</td><td class="mono">${{r.rxn}}</td><td class="mono">${{r.etl}}</td><td class="mono">${{r.pen}}</td><td class="mono">${{r.sha}}</td></tr>`; }});
    c.innerHTML = h + '</tbody></table>';
  }} else {{
    let h = '<table><thead><tr><th>MP ID</th><th>Formula</th><th>M_FU</th><th>10 mmol Mass</th><th>Anneal</th><th>Neutral Vacancy Supercell</th><th>Vacancy</th><th>Point-Charge Image Est (q=1 / q=2)</th><th>Digest</th></tr></thead><tbody>';
    P9A.forEach(r => {{ h += `<tr><td class="mono">${{r.id}}</td><td><strong>${{r.formula}}</strong></td><td class="mono">${{r.mfu}}</td><td class="mono">${{r.mass10}}</td><td class="mono">${{r.temp}}</td><td class="mono">${{r.sc}}</td><td class="mono">${{r.vac}}</td><td class="mono">${{r.pc_img}}</td><td class="mono">${{r.sha}}</td></tr>`; }});
    c.innerHTML = h + '</tbody></table>';
  }}
}}
switchTab('P11B', document.querySelector('.tab-btn'));
</script>
</body>
</html>
"""
    html_path.write_text(html, encoding="utf-8")


def run_live_mp_discovery_campaign(
    output_dir: str | Path = _REPO_ROOT / "outputs",
    max_candidates: Optional[int] = None,
    refresh_mp_cache: bool = False,
    reset_ledger: bool = False,
) -> Dict[str, Any]:
    """Execute the Open-World Live Materials Project + LBNL 80k Impurity & A-Lab Precursor Genome Discovery Campaign."""
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    neg_priors = load_negative_synthesis_priors()
    raw_mp_records = apply_repaired_hull(
        fetch_live_mp_semiconductors(refresh=refresh_mp_cache, max_candidates=max_candidates),
        RepairedHull(load_energy_records()),
    )
    ledger = ContrastiveFailureLedger(db_path=str(_REPO_ROOT / "data" / "mp_live_failure_memory.db"))
    if reset_ledger:
        ledger.reset_to_historical_seeds()

    funnel_counts = {
        "stage1_live_mp_ingested": len(raw_mp_records),
        "stage2_hull_stable": 0,
        "stage3_synthesis_flags_assigned": 0,
        "gate_a_promoted_to_dft": 0,
        "stage4_5_prescreen_finalists": 0,
        "top_active_glass_finalists": 0,
        "bottom_ir_scavenger_finalists": 0,
        "redundancy_verifications_passed": 0,
    }

    all_dossiers: List[Dict[str, Any]] = []
    finalists: List[Dict[str, Any]] = []
    failure_mode_breakdown: Dict[str, int] = {}

    for rec in raw_mp_records:
        dossier = build_live_mp_candidate_dossier(rec, neg_priors, ledger)
        all_dossiers.append(dossier)
        funnel_counts["redundancy_verifications_passed"] += 1

        c = dossier["candidate"]
        st = dossier["stability"]
        sy = dossier.get("synthesis")
        el = dossier.get("electronics")
        op = dossier.get("optics")

        if st["passed_stage2"]:
            funnel_counts["stage2_hull_stable"] += 1
        if sy and sy["passed_stage3"]:
            funnel_counts["stage3_synthesis_flags_assigned"] += 1
        if dossier.get("gate_a") and dossier["gate_a"]["decision"] == "PROMOTE":
            funnel_counts["gate_a_promoted_to_dft"] += 1

        if dossier["status"] == "PROMOTED":
            funnel_counts["stage4_5_prescreen_finalists"] += 1
            if c["target_layer"] == "TOP_ACTIVE_GLASS_185EV":
                funnel_counts["top_active_glass_finalists"] += 1
            else:
                funnel_counts["bottom_ir_scavenger_finalists"] += 1
            finalists.append(dossier)

        else:
            fmode = dossier.get("primary_failure_mode") or "REJECTED"
            failure_mode_breakdown[fmode] = failure_mode_breakdown.get(fmode, 0) + 1

        ledger.record_evaluation(
            candidate_id=c["candidate_id"],
            formula_reduced=c["formula_reduced"],
            target_layer=c["target_layer"],
            crystal_family=c["crystal_family"],
            space_group_number=c["space_group_number"],
            structural_dimensionality=c["structural_dimensionality"],
            cif_structure=c["cif_content"],
            embedding=c["embedding_128d"],
            stage_reached=dossier["stage_reached"],
            status=dossier["status"],
            primary_failure_mode=dossier.get("primary_failure_mode"),
            e_above_hull_mev=st["e_above_hull_0k_mev"],
            omega_min_heuristic_thz=st["omega_min_heuristic_thz"],
            rxn_temp_celsius=sy["min_synthesis_temp_c"] if sy else 0.0,
            competing_impurity_phases=sy["competing_impurity_sinks"] if sy else st["competing_hull_phases"],
            pourbaix_max_dissolution_mol_l=sy["pourbaix_max_dissolution_mol_l"] if sy else 0.0,
            active_layer_cost_usd_m2=sy["active_layer_cost_usd_m2"] if sy else 0.0,
            gap_est_indirect_ev=el["gap_est_indirect_ev"] if el else None,
            direct_gap_ev=el["gap_est_direct_ev"] if el else None,
            soc_splitting_ev=el["soc_splitting_ev"] if el else None,
            max_carrier_eff_mass=max(el["electron_eff_mass_m0"], el["hole_eff_mass_m0"]) if el else None,
            frohlich_alpha=el["frohlich_alpha"] if el else None,
            deepest_defect_ev=el["deepest_defect_level_from_band_edge_ev"] if el else None,
            slme_percent=op["standalone_slme_percent"] if op else None,
            sub_bandgap_transmittance_percent=op["sub_bandgap_transmittance_percent"] if op else None,
            tandem_4t_efficiency_percent=op["tandem_4t_total_eff_percent"] if op else None,
            adversarial_notes=dossier.get("reason") or "PROMOTED_LIVE_MP_FINALIST",
            full_dossier=dossier,
        )

    # Step 1 (v4.0) & Phase 9A (v6.0): Pair-Spring Gamma Heuristic, Migration Heuristic & Lab/Defect Supercell Dossiers
    from .atomistic_and_tmm import (
        evaluate_coherent_abeles_tmm_4t_stack,
        evaluate_graded_arc_and_techno_economics_4t_stack,
        evaluate_phase9a_lab_synthesis_and_defect_supercell,
        evaluate_phase9c_real_world_lcoe_stress_test,
        evaluate_phase10_bifacial_and_string_dossier,
        evaluate_spring_and_migration_heuristics,
    )
    from .realistic_commercialization import (
        evaluate_phase11a_synthesis_and_contacts,
        evaluate_phase11b_realistic_commercialization,
        load_mp_thermo_interface_cache,
    )

    defect_deck_dir = out_path / "mp_live_neutral_vacancy_decks"
    defect_deck_dir.mkdir(parents=True, exist_ok=True)
    for old_d in defect_deck_dir.glob("*"):
        old_d.unlink()

    # Rank the shortlist by the probability that the gap is in its target window
    finalists.sort(key=lambda f: (-f["electronics"]["window_probability"], f["candidate"]["candidate_id"]))
    shortlist = build_ranked_shortlist(finalists, all_dossiers, raw_mp_records)

    thermo_interface_cache = load_mp_thermo_interface_cache()

    atomistic_reports: List[Dict[str, Any]] = []
    lab_defect_dossiers: List[Dict[str, Any]] = []
    phase11a_models: Dict[str, Any] = {}
    phase11a_dossiers: List[Dict[str, Any]] = []
    for fin in finalists:
        at_rep = evaluate_spring_and_migration_heuristics(fin)
        fin["spring_and_migration_heuristics"] = at_rep.model_dump()
        atomistic_reports.append(fin["spring_and_migration_heuristics"])

        lab_rep = evaluate_phase9a_lab_synthesis_and_defect_supercell(fin, str(defect_deck_dir))
        fin["lab_synthesis_and_defect_dossier"] = lab_rep.model_dump()
        lab_defect_dossiers.append(fin["lab_synthesis_and_defect_dossier"])

        p11a_rep = evaluate_phase11a_synthesis_and_contacts(fin, thermo_interface_cache)
        phase11a_models[fin["candidate"]["candidate_id"]] = p11a_rep
        fin["phase11a_synthesis_contact_dossier"] = p11a_rep.model_dump()
        phase11a_dossiers.append(fin["phase11a_synthesis_contact_dossier"])

    phase11a_dossiers.sort(
        key=lambda x: (
            x["synthesis_practicality_score_100"] is None,
            -(x["synthesis_practicality_score_100"] if x["synthesis_practicality_score_100"] is not None else -1.0),
            x["mp_gga_hull_mev_per_atom"] if x["mp_gga_hull_mev_per_atom"] is not None else 1e9,
        )
    )

    # Device-model exemplars: the downstream optics and cost models run on a few shortlist entries
    # per layer (they add no selection power). Entries with cached reaction energies come first,
    # because the contact and commercialisation models cannot be evaluated without them.
    def exemplars(layer: str) -> List[Dict[str, Any]]:
        of_layer = [f for f in finalists if f["candidate"]["target_layer"] == layer]
        of_layer.sort(key=lambda f: f["phase11a_synthesis_contact_dossier"]["contact_voltage_penalty_v"] is None)
        return of_layer[:DEVICE_MODEL_EXEMPLARS_PER_LAYER]

    top_finalists = exemplars("TOP_ACTIVE_GLASS_185EV")
    bot_finalists = exemplars("BOTTOM_IR_075EV")

    cross_pairs: List[Dict[str, Any]] = []
    coherent_tmm_stacks: List[Dict[str, Any]] = []
    graded_arc_te_stacks: List[Dict[str, Any]] = []
    real_world_lcoe_stacks: List[Dict[str, Any]] = []
    phase10_bifacial_string_stacks: List[Dict[str, Any]] = []
    phase11b_realistic_comm_stacks: List[Dict[str, Any]] = []
    for tf in top_finalists:
        for bf in bot_finalists:
            pair_model = compute_cross_layer_4t_stack_wavelength(tf, bf)
            pair_dump = _beside_silicon_alone(pair_model.model_dump())
            cross_pairs.append(pair_dump)

            # Step 2 (v4.0): Coherent 2x2 Abeles TMM vs Recursive Rouard/Airy Multilayer Optics
            tmm_model = evaluate_coherent_abeles_tmm_4t_stack(tf, bf, pair_dump)
            coherent_tmm_stacks.append(_beside_silicon_alone(tmm_model.model_dump()))

            # Step 3 (v5.0): 7-Medium Graded-ARC + TiO2 Impedance Matching & 4-Metric Techno-Economic Suite
            graded_model = evaluate_graded_arc_and_techno_economics_4t_stack(tf, bf, tmm_model)
            graded_arc_te_stacks.append(_beside_silicon_alone(graded_model.model_dump()))

            # Phase 9C (v6.0): Oblique-Incidence (0-60 deg) S/P TMM, Operating Temp (25-65 C) & 25-Year LCOE
            lcoe_model = evaluate_phase9c_real_world_lcoe_stress_test(tf, bf, graded_model)
            real_world_lcoe_stacks.append(lcoe_model.model_dump())

            # Phase 10 (v7.0): 2^4=16 Thickness/ARC Optimization, Bifacial Albedo Harvesting & String Matching
            p10_model = evaluate_phase10_bifacial_and_string_dossier(tf, bf, graded_model.pair_id)
            phase10_bifacial_string_stacks.append(_beside_silicon_alone(p10_model.model_dump()))
            # No efficiency or cost of this stack may be read without the reasons it cannot be built
            for stacks in (cross_pairs, coherent_tmm_stacks, graded_arc_te_stacks, real_world_lcoe_stacks):
                stacks[-1]["device_flags"] = list(p10_model.device_flags)

            # Phase 11B/11C (v8.0): Realistic Non-Radiative SRH Device Physics & 4-Path Commercialization Techno-Economics
            top_11a = phase11a_models[tf["candidate"]["candidate_id"]]
            bot_11a = phase11a_models[bf["candidate"]["candidate_id"]]
            if top_11a.contact_voltage_penalty_v is not None and bot_11a.contact_voltage_penalty_v is not None:
                p11b_model = evaluate_phase11b_realistic_commercialization(
                    top_dossier=tf,
                    bottom_dossier=bf,
                    top_11a=top_11a,
                    bot_11a=bot_11a,
                    p10_report=p10_model,
                )
                phase11b_realistic_comm_stacks.append(_beside_silicon_alone(p11b_model.model_dump()))

    cross_pairs.sort(key=lambda x: (-x["tandem_4t_low_fca_total_eff_percent"], x["combined_active_cost_usd_m2"]))
    coherent_tmm_stacks.sort(key=lambda x: (-x["tmm_4t_low_fca_pce_percent"], x["combined_active_cost_usd_m2"]))
    graded_arc_te_stacks.sort(key=lambda x: (-x["graded_4t_low_fca_pce_percent"], x["combined_raw_cost_usd_m2"]))
    real_world_lcoe_stacks.sort(key=lambda x: (x["lcoe_3layer_4t_cents_kwh"], -x["pce_4t_0deg_25c_percent"]))
    phase10_bifacial_string_stacks.sort(
        key=lambda x: (-x["bifacial_20pct_equivalent_power_density_mw_cm2"], x["bifacial_20pct_lcoe_cents_kwh"])
    )
    phase11b_realistic_comm_stacks.sort(
        key=lambda x: (
            x["path2_utility_lcoe_cents_kwh"],
            -x["path2_2l_bif20_equivalent_power_density_mw_cm2"],
            x["path1_utility_lcoe_cents_kwh"],
        )
    )

    summary = {
        "version": "0.8.0",
        "v5_graded_arc_and_techno_economics_enabled": True,
        "v6_phase9_lab_and_lcoe_enabled": True,
        "v7_phase10_bifacial_and_string_enabled": True,
        "v8_phase11_realistic_commercialization_enabled": True,
        "data_provenance": {
            "materials_project_live_api": True,
            "negative_synthesis_datasets": neg_priors.get("dataset_provenance", {}),
            "spring_gamma_and_migration_heuristics": True,
            "coherent_abeles_tmm_vs_rouard_airy": True,
            "graded_arc_tio2_and_techno_economic_fom": True,
            "phase9a_lab_synthesis_and_neutral_vacancy_supercells": True,
            "phase9c_oblique_thermal_arrhenius_lcoe": True,
            "phase10_thickness_opt_bifacial_and_string_matching": True,
            "phase11_live_dft_thermo_interface_and_4path_commercialization": True,
        },
        "funnel_counts": funnel_counts,
        "failure_mode_breakdown": failure_mode_breakdown,
        "screening_flag_counts": dict(sorted(Counter(f for d in all_dossiers for f in d["screening_flags"]).items())),
        "gap_model": {k: v for k, v in load_gap_model().items() if k in ("form", "coefficients", "n_benchmark", "leave_one_out", "leave_one_family_out", "sigma_ev", "sigma_basis")},
        "hull_check": hull_summary(raw_mp_records),
        "ranked_shortlist": shortlist,
        "device_model_exemplars_per_layer": DEVICE_MODEL_EXEMPLARS_PER_LAYER,
        "finalists": finalists,
        "spring_and_migration_reports": atomistic_reports,
        "lab_synthesis_and_defect_dossiers": lab_defect_dossiers,
        "phase11a_synthesis_contact_dossiers": phase11a_dossiers,
        "cross_layer_4t_tandem_pairs": cross_pairs,
        "coherent_tmm_4t_stacks": coherent_tmm_stacks,
        "graded_arc_techno_economic_stacks": graded_arc_te_stacks,
        "real_world_lcoe_stress_test_stacks": real_world_lcoe_stacks,
        "phase10_bifacial_and_string_dossiers": phase10_bifacial_string_stacks,
        "phase11b_realistic_commercialization_dossiers": phase11b_realistic_comm_stacks,
        "all_mp_records": all_dossiers,
    }
    finalise_queue(summary)
    (out_path / "live_mp_discovery_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    write_failsmart_dashboard_html(summary, out_path / "failsmart_dashboard.html")
    return summary


def main() -> int:
    """Command-line entry point: run the live Materials Project campaign."""
    # Committed outputs start from the literature seeds so a rerun reproduces them exactly.
    res = run_live_mp_discovery_campaign(reset_ledger=True)
    print("Live MP v4.0-v8.0 Funnel Counts:", json.dumps(res["funnel_counts"], indent=2))
    print(f"\n=== Phase 11A: Synthesis Practicality & Contact Alignment Ranking ({len(res['phase11a_synthesis_contact_dossiers'])} Finalists) ===")
    for p11a in res["phase11a_synthesis_contact_dossiers"]:
        if p11a["synthesis_practicality_score_100"] is None:
            print(
                f"  * {p11a['candidate_id']} ({p11a['formula_reduced']}, {p11a['target_layer']}): "
                "SPS=not evaluated (no cached thermo/interface entry)"
            )
        else:
            print(
                f"  * {p11a['candidate_id']} ({p11a['formula_reduced']}, {p11a['target_layer']}): "
                f"SPS={p11a['synthesis_practicality_score_100']:.2f}/100, "
                f"Hull={p11a['mp_gga_hull_mev_per_atom']:.2f} meV, dMu_an={p11a['anion_chempot_window_ev']:.3f} eV, "
                f"Rxn(In2O3/SnO2)={p11a['rxn_in2o3_mev_per_atom']:.1f}/{p11a['rxn_sno2_mev_per_atom']:.1f} meV/at, "
                f"ETL={p11a['recommended_etl_barrier']}({p11a['best_cbo_ev']:+.2f} eV)"
            )
    print(f"\n=== Phase 11B/11C: Non-Radiative Maturity Cases & Requirements TEA ({len(res['phase11b_realistic_commercialization_dossiers'])} Evaluated) ===")
    for p11b in res["phase11b_realistic_commercialization_dossiers"][:6]:
        print(
            f"  * {p11b['pair_id']} ({p11b['top_formula']} + c-Si): "
            f"Rad_2L={p11b['radiative_2l_mono_pce_percent']:.2f}% "
            f"(vs c-Si={p11b['silicon_alone_radiative_percent']:.2f}%) -> "
            f"Real_2L_Mono(Dem/Str/Ceil)={p11b['demonstrated_2l_mono_pce_percent']:.2f}% / "
            f"{p11b['stretch_2l_mono_pce_percent']:.2f}% / "
            f"{p11b['ceiling_2l_mono_pce_percent']:.2f}% (vs c-Si={p11b['path0_si_mono_pce_percent']:.2f}%) | "
            f"Path2(2L_Bif20)={p11b['path2_2l_bif20_equivalent_power_density_mw_cm2']:.2f} mW/cm2 (${p11b['path2_module_cost_usd_m2']:.1f}/m2, "
            f"Dem={p11b['demonstrated_path2_utility_lcoe_cents_kwh']:.3f} / Ceil={p11b['path2_utility_lcoe_cents_kwh']:.3f} c/kWh; "
            f"vs c-Si={p11b['path0_si_bif20_equivalent_power_density_mw_cm2']:.2f} mW/cm2, "
            f"{p11b['path0_utility_lcoe_cents_kwh']:.3f} c/kWh) | "
            f"BreakEven(Util/Roof/Optics)={p11b['utility_breakeven_top_pce_percent']:.2f}%/{p11b['rooftop_breakeven_top_pce_percent']:.2f}%/{p11b['optics_only_breakeven_top_pce_percent']:.2f}%"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
