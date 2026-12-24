"""Distance from the convex hull on PBE energies with every anion correction in place.

Why this exists: Materials Project adds a fitted energy correction per anion. In database version
2026.09.28 a compound with two or more anions usually carries it only for its most electronegative
one (BiBrO has the oxide correction, not the bromine one). Such compounds then look 10 to 400 meV per
atom less stable than they are. This module adds the missing published value and rebuilds the hull.

It corrects a known omission. It does not show that a compound is stable, and the restored values
have been compared with measured formation enthalpies for few compounds only (docs/HULL_RULE.md).
"""

from __future__ import annotations

import gzip
import io
import json
import re
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, FrozenSet, Iterable, List, Optional, Tuple

import numpy as np
from scipy.optimize import linprog

from .failure_evidence import RULES

_DATA = Path(__file__).resolve().parent.parent / "data"
ENERGY_FILE = "mp_pbe_energy_records.json.gz"
DEFAULT_ENERGIES = _DATA / ENERGY_FILE
DEFAULT_REFRESH_LIST = _DATA / "hull_refresh_list.json"

# Entry test (meV per atom)
HULL_LIMIT_MEV = 50.0
# False: the repaired value is shown beside the database value and can only let a compound in; the
# database value still ranks and parks. True: the repaired value replaces it everywhere (docs/HULL_RULE.md).
ADOPT_REPAIRED_HULL = False
# Stored distance up to which the database is asked. A repair lowers a PBE distance by at most the
# entry's own added correction, which is below 614 meV per atom (chlorine, the largest value).
QUERY_LIMIT_MEV = 700.0
# A recomputed PBE hull further than this from the stored one means records are missing or changed
REPRODUCTION_TOLERANCE_MEV = 1.0

# Published corrections in eV per atom of the anion: Wang et al., Sci. Rep. 11, 15496 (2021), as in
# pymatgen's MP2020Compatibility.yaml. S is absent from the restorable set: the scheme decides it from
# the structure and the records show it applied.
RESTORABLE: Dict[str, float] = {
    "F": -0.462, "Cl": -0.614, "Br": -0.534, "I": -0.379, "N": -0.361, "Se": -0.472, "Te": -0.422, "Sb": -0.192,
}
_KNOWN_ANION = {**RESTORABLE, "S": -0.503, "oxide": -0.687, "peroxide": -0.465, "superoxide": -0.161, "ozonide": 0.0}
_ANION_NAME = re.compile(r"^MP2020 anion correction \((\w+)\)$")
_METAL_NAME = re.compile(r"^MP2020 GGA/GGA\+U mixing correction \((\w+)\)$")

VERIFIED, NOT_VERIFIED = "VERIFIED", "NOT_VERIFIED"


def numeric_id(material_id: str) -> str:
    """Old-style id (mp-29558) for either spelling the database uses (mp-29558, mp-aaaabrsw)."""
    from emmet.core.mpid import AlphaID

    text = str(material_id)
    return text if re.fullmatch(r"[a-z]+-\d+", text) else f"mp-{int(AlphaID(text))}"


def restored_corrections(rec: Dict[str, Any], table: Dict[str, float] = RESTORABLE) -> Dict[str, float]:
    """Corrections (eV per cell) the published scheme gives this record and the database left out.

    An element qualifies if its stored average oxidation state is -1 or lower and no correction for it
    is present, so a record the database has already corrected gets nothing.
    """
    comp, states = rec["composition"], rec["oxidation_states"] or {}
    if len(comp) < 2 or rec["run_type"] not in ("GGA", "GGA+U"):
        return {}
    present = {m.group(1) for name, _ in rec["adjustments"] if (m := _ANION_NAME.match(name))}
    return {el: v * comp[el] for el, v in table.items()
            if el in comp and el not in present and states.get(el) is not None and states[el] <= -1}


def unknown_corrections(rec: Dict[str, Any]) -> List[str]:
    """Names of stored corrections this module does not know, or whose size is not the published one."""
    out = []
    for name, value in rec["adjustments"]:
        m = _ANION_NAME.match(name)
        if m is None:
            if not _METAL_NAME.match(name):
                out.append(name)
            continue
        kind = m.group(1)
        atoms = rec["composition"].get(kind if kind in rec["composition"] else "O", 0)
        if kind not in _KNOWN_ANION or abs(value - _KNOWN_ANION[kind] * atoms) > 1e-3 * max(atoms, 1):
            out.append(name)
    return out


class _Hull:
    """Lower convex hull by one linear programme per composition; energies in eV per atom."""

    def __init__(self, records: Iterable[Dict[str, Any]], table: Dict[str, float]):
        self.energy: Dict[str, float] = {}
        lowest: Dict[Tuple, Tuple[float, str, Dict[str, float]]] = {}
        for r in records:
            n = sum(r["composition"].values())
            e = (r["energy"] + sum(v for _, v in r["adjustments"]) + sum(restored_corrections(r, table).values())) / n
            x = {el: c / n for el, c in r["composition"].items()}
            self.energy[r["id"]] = e
            key = tuple((el, round(f, 6)) for el, f in sorted(x.items()))
            if key not in lowest or (e, r["id"]) < lowest[key][:2]:
                lowest[key] = (e, r["id"], x)
        self._phases: Dict[FrozenSet[str], List[Tuple[float, str, Dict[str, float]]]] = defaultdict(list)
        for phase in lowest.values():
            self._phases[frozenset(phase[2])].append(phase)

    def distance_mev(self, rec: Dict[str, Any]) -> Tuple[Optional[float], List[str]]:
        """Distance above the hull and the ids of the phases the entry is compared with."""
        els = sorted(rec["composition"])
        phases = [p for k in range(1, len(els) + 1) for c in combinations(els, k) for p in self._phases.get(frozenset(c), [])]
        n = sum(rec["composition"].values())
        a_eq = np.array([[p[2].get(el, 0.0) for p in phases] for el in els])
        res = linprog([p[0] for p in phases], A_eq=a_eq, b_eq=[rec["composition"][el] / n for el in els],
                      bounds=(0, None), method="highs") if phases else None
        if res is None or res.status != 0:
            return None, []
        gap = (self.energy[rec["id"]] - float(res.fun)) * 1000.0
        return (0.0 if abs(gap) < 1e-6 else gap), [phases[i][1] for i, w in enumerate(res.x) if w > 1e-7]


class RepairedHull:
    """Repaired and unrepaired PBE hulls over one set of energy records."""

    def __init__(self, records: List[Dict[str, Any]], table: Dict[str, float] = RESTORABLE):
        self.table = table
        self.records = {r["id"]: r for r in records}
        self._plain, self._fixed = _Hull(records, {}), _Hull(records, table)
        self._elements = {next(iter(r["composition"])) for r in records if len(r["composition"]) == 1}
        self._odd = [(frozenset(r["composition"]), r["id"], bad) for r in records if (bad := unknown_corrections(r))]

    def evaluate(self, mp_id: str) -> Dict[str, Any]:
        """Hull distances of one entry in meV per atom. `repaired_hull_mev` is None unless verified."""
        rec = self.records.get(numeric_id(mp_id))
        out: Dict[str, Any] = {"status": NOT_VERIFIED, "reason": None, "repaired_hull_mev": None, "pbe_hull_mev": None,
                               "stored_pbe_hull_mev": None, "restored_mev_per_atom": {}, "competitors": [], "mixes_gga_and_gga_u": []}
        if rec is None:
            return {**out, "reason": "no PBE energy record for this entry"}
        els = frozenset(rec["composition"])
        out["stored_pbe_hull_mev"] = rec["stored_hull_mev"]
        if els - self._elements:
            return {**out, "reason": "no elemental record for " + ", ".join(sorted(els - self._elements))}
        odd = [f"{i}: {', '.join(bad)}" for system, i, bad in self._odd if system <= els]
        if odd:
            return {**out, "reason": "unknown energy correction in " + "; ".join(odd[:3])}
        plain, _ = self._plain.distance_mev(rec)
        fixed, mix = self._fixed.distance_mev(rec)
        out["pbe_hull_mev"] = plain
        if plain is None or fixed is None:
            return {**out, "reason": "hull could not be computed"}
        out["mixes_gga_and_gga_u"] = self._mixes_run_types(rec, mix)
        if rec["stored_hull_mev"] is None or abs(plain - rec["stored_hull_mev"]) > REPRODUCTION_TOLERANCE_MEV:
            return {**out, "reason": f"PBE hull from the records ({plain:.1f} meV) differs from the stored one: "
                                     "a competitor record is missing or an energy changed"}
        n = sum(rec["composition"].values())
        return {**out, "status": VERIFIED, "repaired_hull_mev": fixed, "competitors": mix,
                "restored_mev_per_atom": {el: 1000.0 * v / n for el, v in restored_corrections(rec, self.table).items()}}

    def _mixes_run_types(self, rec: Dict[str, Any], competitors: List[str]) -> List[str]:
        """Metals whose compounds on both sides of the comparison were run partly with and partly without Hubbard U.

        CaFeSO (GGA+U) is compared with FeS (GGA): such a distance rests on a fitted offset per iron atom.
        """
        compounds = [r for r in (rec, *(self.records[i] for i in competitors)) if len(r["composition"]) > 1]
        metals = {m.group(1) for r in compounds for name, _ in r["adjustments"] if (m := _METAL_NAME.match(name))}
        return sorted(el for el in metals if len({r["run_type"] for r in compounds if el in r["composition"]}) > 1)


def cause_of_change(check: Dict[str, Any], database_hull_mev: float) -> str:
    """Why the repaired value differs from the database's hull column, in words."""
    if check["status"] != VERIFIED:
        return "not verified: " + str(check["reason"])
    if check["restored_mev_per_atom"]:
        return "own correction restored: " + "+".join(check["restored_mev_per_atom"])
    if abs(check["repaired_hull_mev"] - check["pbe_hull_mev"]) > 1.0:
        return "correction restored in a competitor"
    if abs(database_hull_mev - check["pbe_hull_mev"]) > 1.0:
        return "database column uses meta-GGA energies"
    return "unchanged"


def apply_repaired_hull(records: List[Dict[str, Any]], hull: RepairedHull, adopt: Optional[bool] = None) -> List[Dict[str, Any]]:
    """Copies of the candidate records with the repaired distance in `hull_check` and in the entry test.

    `entry_hull_mev` decides whether a compound enters. Without adoption it is the smaller of the two
    values, and `energy_above_hull_mev`, which ranks and parks, stays the database value. With adoption
    both are the repaired value. An entry that cannot be verified keeps the database value and says so.
    """
    adopt = ADOPT_REPAIRED_HULL if adopt is None else adopt
    out = []
    for rec in records:
        stored = float(rec.get("database_hull_mev", rec["energy_above_hull_mev"]))
        c = hull.evaluate(rec["mp_id"])
        fixed = round(c["repaired_hull_mev"], 2) if c["status"] == VERIFIED else None
        used = stored if fixed is None or not adopt else fixed
        out.append({
            **rec,
            "energy_above_hull_mev": used,
            "entry_hull_mev": used if fixed is None or adopt else min(stored, fixed),
            "database_hull_mev": stored,
            "hull_check": {
                "status": c["status"],
                "adopted": adopt,
                "database_hull_mev": stored,
                "repaired_hull_mev": fixed,
                "restored_mev_per_atom": {k: round(v, 1) for k, v in c["restored_mev_per_atom"].items()},
                "cause": cause_of_change(c, stored),
                "mixes_gga_and_gga_u": c["mixes_gga_and_gga_u"],
            },
        })
    return out


def split_intake(records: List[Dict[str, Any]], hull: RepairedHull, adopt: Optional[bool] = None) -> Dict[str, List[Dict[str, Any]]]:
    """Entry test. An unverified entry above the limit is held, not rejected."""
    out: Dict[str, List[Dict[str, Any]]] = {"admitted": [], "held": [], "rejected": []}
    for rec in apply_repaired_hull(records, hull, adopt):
        if rec["entry_hull_mev"] <= HULL_LIMIT_MEV:
            out["admitted"].append(rec)
        else:
            out["rejected" if rec["hull_check"]["status"] == VERIFIED else "held"].append(rec)
    return out


def hull_summary(records: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Block for the campaign summary: what was verified and what changed (records from apply_repaired_hull)."""
    def row(r: Dict[str, Any]) -> Dict[str, Any]:
        return {"candidate_id": r["mp_id"], "formula": r["formula_pretty"], "database_hull_mev": r["database_hull_mev"],
                "repaired_hull_mev": r["hull_check"]["repaired_hull_mev"], "cause": r["hull_check"]["cause"]}

    ok = [r for r in records if r["hull_check"]["status"] == VERIFIED]
    near = RULES["hull_near_mev"]
    return {
        "rule": "PBE hull with missing MP2020 anion corrections restored (docs/HULL_RULE.md)",
        "adopted_for_ranking": bool(ok and ok[0]["hull_check"]["adopted"]),
        "limit_mev": HULL_LIMIT_MEV,
        "verified": len(ok),
        "not_verified": [row(r) for r in records if r["hull_check"]["status"] != VERIFIED],
        "changed": [row(r) for r in ok if abs(r["hull_check"]["repaired_hull_mev"] - r["database_hull_mev"]) > 1.0],
        "below_parking_line_only_when_repaired": [
            row(r) for r in ok if r["hull_check"]["repaired_hull_mev"] <= near < r["database_hull_mev"]],
        "mixes_gga_and_gga_u": [row(r) for r in ok if r["hull_check"]["mixes_gga_and_gga_u"]],
    }


# ----------------------------------------------------------------------------
# Records: from the API, to and from disk
# ----------------------------------------------------------------------------

def record_from_thermo_doc(doc: Any) -> Dict[str, Any]:
    """Compact energy record from one Materials Project thermo document (thermo type GGA_GGA+U)."""
    entry = next(iter(doc.entries.values()))
    run_type = str(entry.parameters.get("run_type") or entry.data.get("run_type"))
    if run_type not in ("GGA", "GGA+U"):  # a record without it would silently get no correction
        raise ValueError(f"{doc.material_id}: run type {run_type!r} in a PBE energy record")
    return {
        "id": numeric_id(str(doc.material_id)),
        "formula": str(doc.formula_pretty),
        "composition": {el.symbol: float(n) for el, n in entry.composition.items()},
        "energy": float(entry.uncorrected_energy),
        "adjustments": [[a.name, float(a.value)] for a in entry.energy_adjustments],
        "oxidation_states": {str(k): float(v) for k, v in (entry.data.get("oxidation_states") or {}).items()},
        "run_type": run_type,
        "stored_hull_mev": float(doc.energy_above_hull) * 1000.0,
    }


def fetch_energy_records(mpr: Any, systems: Iterable[Iterable[str]]) -> List[Dict[str, Any]]:
    """PBE energy records of the given element sets and all their subsets."""
    names = sorted({"-".join(c) for s in systems for els in [sorted(set(s))]
                    for k in range(1, len(els) + 1) for c in combinations(els, k)})
    docs = [d for i in range(0, len(names), 100) for d in mpr.materials.thermo.search(
        chemsys=names[i:i + 100], thermo_types=["GGA_GGA+U"],
        fields=["material_id", "formula_pretty", "energy_above_hull", "entries"])]
    found = {r["id"]: r for r in map(record_from_thermo_doc, docs)}
    return [found[i] for i in sorted(found, key=lambda s: int(s.split("-")[1]))]


def save_energy_records(records: List[Dict[str, Any]], path: Path, source: Dict[str, Any]) -> None:
    """Write records as gzip JSON; the same records always give the same bytes."""
    text = json.dumps({"source": source, "records": records}, separators=(",", ":"))
    buf = io.BytesIO()
    with gzip.GzipFile(fileobj=buf, mode="wb", mtime=0, filename="") as f:
        f.write(text.encode("utf-8"))
    Path(path).write_bytes(buf.getvalue())


def load_energy_records(path: Path = DEFAULT_ENERGIES) -> List[Dict[str, Any]]:
    """Energy records from disk. A missing file is an error: the screen must not fall back silently."""
    return json.loads(gzip.decompress(Path(path).read_bytes()).decode("utf-8"))["records"]


# ----------------------------------------------------------------------------
# Refresh check
# ----------------------------------------------------------------------------

def refresh_check(hull: RepairedHull, path: Path = DEFAULT_REFRESH_LIST) -> List[Dict[str, Any]]:
    """Compounds of the fixed list whose repaired distance moved or can no longer be verified.

    An empty list means the check passed. The list holds known, made compounds with two or more
    anions, including some that stay above the limit.
    """
    spec = json.loads(Path(path).read_text(encoding="utf-8"))
    changes = []
    for item in spec["compounds"]:
        c = hull.evaluate(item["mp_id"])
        now = c["repaired_hull_mev"]
        if now is None or abs(now - item["repaired_hull_mev"]) > spec["tolerance_mev"]:
            changes.append({"mp_id": item["mp_id"], "formula": item["formula"], "expected_mev": item["repaired_hull_mev"],
                            "now_mev": None if now is None else round(now, 2), "reason": c["reason"] or "value moved"})
    return changes


def vanished_records(new: List[Dict[str, Any]], previous: List[Dict[str, Any]],
                     systems: Iterable[Iterable[str]]) -> List[Dict[str, Any]]:
    """Records of the previous energy file that a refresh of these element sets no longer returned.

    The per-entry check cannot see a lost phase that lies only on the repaired hull: in a trial with
    2,092 single deletions it missed 121 that moved a value by more than 1 meV.
    """
    have = {r["id"] for r in new}
    asked = {frozenset(s) for s in systems}
    return [{"mp_id": r["id"], "formula": r["formula"], "reason": "energy record vanished"} for r in previous
            if r["id"] not in have and any(frozenset(r["composition"]) <= s for s in asked)]


def carry_over(new: List[Dict[str, Any]], previous: List[Dict[str, Any]],
               systems: Iterable[Iterable[str]]) -> List[Dict[str, Any]]:
    """The fetched records plus the previous ones of element sets that were not asked for.

    The checks against measured enthalpies use systems outside the screen. A record outside the
    asked sets cannot be on the hull of an asked one, so old and new records never mix in a hull.
    """
    asked = {frozenset(s) for s in systems}
    kept = {r["id"]: r for r in previous if not any(frozenset(r["composition"]) <= s for s in asked)}
    merged = {**kept, **{r["id"]: r for r in new}}
    return [merged[i] for i in sorted(merged, key=lambda s: int(s.split("-")[1]))]


def main() -> int:
    """Check the committed energy records against the refresh list."""
    hull = RepairedHull(load_energy_records())
    changes = refresh_check(hull)
    for c in changes:
        print(f"{c['mp_id']} {c['formula']}: expected {c['expected_mev']}, now {c['now_mev']} ({c['reason']})")
    print(f"{len(hull.records)} energy records; refresh check: " + ("passed" if not changes else f"{len(changes)} compounds changed"))
    return 1 if changes else 0


if __name__ == "__main__":
    raise SystemExit(main())
