"""Optional screen with a machine-learned interatomic potential (task G6).

Everything here is tagged MLIP. It may flag a candidate, never reject one: universal potentials
tend to soften lattices, and an imaginary mode in a lone-pair compound is often real anharmonic
physics rather than a prediction that the phase cannot exist.

The module imports without torch. The potential is named in data/ml_potential_model.json (package,
model, licence, checksum), so the exact model is recorded in one place and in every output.

Install: a CUDA build of torch first (https://pytorch.org/get-started/locally/), then
    pip install -e ".[ml]"

Command (writes data/ml_screen_results.json):
    python -m failsmart_matengine.ml_screen mp-1218912 mp-861911
"""

from __future__ import annotations

import hashlib
import importlib
import importlib.metadata
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

from .methodology_checks import RULES_V
from .schemas import ProvenanceTag

_REPO_ROOT = Path(__file__).resolve().parents[1]
MODEL_JSON = _REPO_ROOT / "data" / "ml_potential_model.json"
RESULTS_JSON = _REPO_ROOT / "data" / "ml_screen_results.json"

_CALCULATORS: Dict[Tuple[str, str], Any] = {}


def select_device() -> str:
    """"cuda" if torch is installed and sees a GPU, else "cpu". Never raises."""
    try:
        import torch
    except ImportError:
        return "cpu"
    return "cuda" if torch.cuda.is_available() else "cpu"


def model_info() -> Dict[str, Any]:
    return json.loads(MODEL_JSON.read_text(encoding="utf-8"))


def model_version() -> Dict[str, Optional[str]]:
    """Versions of the packages that determine a result; None if a package is not installed."""
    out: Dict[str, Optional[str]] = {}
    for pkg in (model_info()["package"], "torch", "phonopy", "ase"):
        try:
            out[pkg] = importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:
            out[pkg] = None
    return out


def load_calculator(model: Optional[str] = None, device: Optional[str] = None) -> Any:
    """ASE calculator for the potential, double precision, cached per (model, device).

    model: None for the model in data/ml_potential_model.json, else another name or path that
    the package accepts. For the default model the downloaded checkpoint's checksum is verified.
    """
    info = model_info()
    name = model or info["model"]
    dev = device or select_device()
    if (name, dev) not in _CALCULATORS:
        try:
            module = importlib.import_module(info["calculator_module"])
        except ImportError as exc:
            raise RuntimeError('the potential is not installed: pip install -e ".[ml]"') from exc
        source = name
        if name == info["model"]:
            foundations = importlib.import_module(info["calculator_module"] + ".foundations_models")
            source = getattr(foundations, "download_" + info["calculator_factory"] + "_checkpoint")(name)
            digest = hashlib.sha256(Path(source).read_bytes()).hexdigest()
            if digest != info["sha256"]:
                raise RuntimeError(f"checkpoint checksum {digest} differs from {MODEL_JSON.name}")
        _CALCULATORS[(name, dev)] = getattr(module, info["calculator_factory"])(
            model=source, device=dev, default_dtype="float64")
    return _CALCULATORS[(name, dev)]


def relax(structure: Any, model: Optional[str] = None, fmax: Optional[float] = None,
          max_steps: int = 1000) -> Dict[str, Any]:
    """Relax cell and positions with the space group held fixed.

    Holding the symmetry means that a structure which wants to distort keeps its imaginary mode
    instead of silently relaxing into a different phase.

    Returns the relaxed pymatgen structure under "structure" and plain numbers for the rest.
    "energy_above_relaxed_mev_per_atom" is the energy of the input geometry above the relaxed one.
    """
    from ase.constraints import FixSymmetry
    from ase.filters import FrechetCellFilter
    from ase.optimize import BFGS
    from pymatgen.io.ase import AseAtomsAdaptor
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

    fmax = float(RULES_V["mlip_relax_fmax_ev_per_angstrom"] if fmax is None else fmax)
    atoms = AseAtomsAdaptor.get_atoms(structure, msonable=False)
    atoms.calc = load_calculator(model)
    e0 = atoms.get_potential_energy()
    v0, abc0 = atoms.get_volume(), atoms.cell.lengths()
    atoms.set_constraint(FixSymmetry(atoms, symprec=0.01))
    target = FrechetCellFilter(atoms)
    opt = BFGS(target, logfile=None, maxstep=0.05)
    converged = bool(opt.run(fmax=fmax, steps=max_steps))
    largest = float(np.linalg.norm(target.get_forces(), axis=1).max())
    e1 = atoms.get_potential_energy()
    atoms.set_constraint()
    relaxed = AseAtomsAdaptor.get_structure(atoms)
    lengths = atoms.cell.lengths()
    return {
        "structure": relaxed,
        "converged": converged,
        "steps": int(opt.nsteps),
        "fmax_target_ev_per_angstrom": fmax,
        "largest_generalised_force_ev_per_angstrom": largest,
        "volume_change_percent": round(100.0 * float(atoms.get_volume() / v0 - 1.0), 3),
        "lattice_change_percent": [round(100.0 * float(b / a - 1.0), 3) for a, b in zip(abc0, lengths)],
        "energy_above_relaxed_mev_per_atom": round(1000.0 * float(e0 - e1) / len(atoms), 3),
        "space_group_before": SpacegroupAnalyzer(structure, symprec=0.01).get_space_group_symbol(),
        "space_group_after": SpacegroupAnalyzer(relaxed, symprec=0.01).get_space_group_symbol(),
        "provenance": ProvenanceTag.MLIP.value,
    }


def supercell_for(structure: Any, min_length_angstrom: float) -> List[int]:
    """Smallest repeats along the three cell vectors that make each at least this long."""
    return [max(1, math.ceil(min_length_angstrom / float(x) - 1e-6)) for x in structure.lattice.abc]


def phonons(structure: Any, supercell: Optional[Sequence[int]] = None, model: Optional[str] = None,
            displacement: Optional[float] = None, mesh: Sequence[int] = (8, 8, 8)) -> Dict[str, Any]:
    """Harmonic phonons by finite displacements. The structure must already be relaxed with the
    same model. Frequencies are in THz; an imaginary frequency is reported as negative.

    The mesh covers the Brillouin zone of the primitive cell and includes its centre. Force
    constants are symmetrised, so the three acoustic modes at the centre are zero. The splitting
    of polar optical modes at the centre is not included; it raises frequencies only.
    """
    try:
        from phonopy import Phonopy
        from phonopy.structure.atoms import PhonopyAtoms
    except ImportError as exc:
        raise RuntimeError('phonopy is not installed: pip install -e ".[ml]"') from exc
    from ase import Atoms

    repeats = list(supercell) if supercell is not None else supercell_for(
        structure, float(RULES_V["phonon_min_supercell_angstrom"]))
    distance = float(RULES_V["phonon_displacement_angstrom"] if displacement is None else displacement)
    calc = load_calculator(model)
    cell = PhonopyAtoms(symbols=[s.specie.symbol for s in structure], cell=structure.lattice.matrix,
                        scaled_positions=structure.frac_coords)
    ph = Phonopy(cell, supercell_matrix=np.diag(repeats), primitive_matrix="auto", symprec=1e-3)
    ph.generate_displacements(distance=distance)

    def forces_of(sc: Any) -> np.ndarray:
        atoms = Atoms(symbols=sc.symbols, cell=sc.cell, scaled_positions=sc.scaled_positions, pbc=True)
        atoms.calc = calc
        return atoms.get_forces()

    residual = forces_of(ph.supercell)
    ph.forces = [forces_of(sc) - residual for sc in ph.supercells_with_displacements]
    ph.produce_force_constants(show_drift=False)
    ph.symmetrize_force_constants()
    ph.run_mesh(list(mesh), is_gamma_center=True)
    md = ph.get_mesh_dict()
    freqs, qpoints, weights = np.array(md["frequencies"]), np.array(md["qpoints"]), np.array(md["weights"])
    iq, _ = np.unravel_index(int(np.argmin(freqs)), freqs.shape)
    ph.run_qpoints([[0.0, 0.0, 0.0]])
    gamma = np.array(ph.get_qpoints_dict()["frequencies"])[0]
    threshold = float(RULES_V["phonon_imaginary_threshold_thz"])
    unstable = freqs < threshold
    return {
        "min_frequency_thz": round(float(freqs.min()), 4),
        "min_frequency_qpoint": [round(float(x), 4) for x in qpoints[iq]],
        "gamma_frequencies_thz": [round(float(x), 4) for x in gamma],
        "max_frequency_thz": round(float(freqs.max()), 4),
        "imaginary_modes_on_mesh": int((unstable.sum(axis=1) * weights).sum()),
        "modes_on_mesh": int(freqs.shape[1] * weights.sum()),
        "imaginary_threshold_thz": threshold,
        "supercell": repeats,
        "supercell_atoms": len(ph.supercell),
        "displacements": len(ph.supercells_with_displacements),
        "displacement_angstrom": distance,
        "mesh": list(mesh),
        "largest_residual_force_ev_per_angstrom": float(np.abs(residual).max()),
        "provenance": ProvenanceTag.MLIP.value,
    }


def screen_flags(relaxation: Dict[str, Any], phonon: Optional[Dict[str, Any]]) -> List[str]:
    """Flags for the scorecards. They never reject (rule R2)."""
    flags = []
    if abs(relaxation["volume_change_percent"]) > float(RULES_V["mlip_large_relaxation_volume_pct"]):
        flags.append("MLIP_LARGE_RELAXATION")
    if phonon is not None and phonon["min_frequency_thz"] < float(RULES_V["phonon_imaginary_threshold_thz"]):
        flags.append("MLIP_IMAGINARY_MODES")
    return flags


def screen(structure: Any, model: Optional[str] = None) -> Dict[str, Any]:
    """Relax, then phonons. Plain numbers only (the relaxed structure is under "structure_dict")."""
    start = time.perf_counter()
    relaxation = relax(structure, model=model)
    relaxed = relaxation.pop("structure")
    phonon = phonons(relaxed, model=model) if relaxation["converged"] else None
    return {
        "relaxation": relaxation,
        "phonons": phonon,
        "flags": screen_flags(relaxation, phonon),
        "structure_dict": relaxed.as_dict(),
        "wall_seconds": round(time.perf_counter() - start, 1),
        "provenance": ProvenanceTag.MLIP.value,
    }


def main(argv: Optional[Sequence[str]] = None) -> int:
    from pymatgen.core import Structure

    ids = list(sys.argv[1:] if argv is None else argv)
    if not ids:
        print(__doc__)
        return 2
    cache = json.loads((_REPO_ROOT / "data" / "mp_live_candidates_cache.json").read_text(encoding="utf-8"))
    records = {r["mp_id"]: r for r in cache}
    results = {}
    for mid in ids:
        results[mid] = {"formula": records[mid]["formula_pretty"],
                        **screen(Structure.from_dict(records[mid]["structure_dict"]))}
        print(mid, results[mid]["formula"], results[mid]["relaxation"]["volume_change_percent"],
              (results[mid]["phonons"] or {}).get("min_frequency_thz"), results[mid]["flags"], flush=True)
    text = json.dumps({
        "model": model_info()["model_name"], "model_version": model_version(), "device": select_device(),
        "provenance": ProvenanceTag.MLIP.value, "results": results}, indent=2)
    RESULTS_JSON.write_text(text + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
