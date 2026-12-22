"""Phonon checks with the machine-learned potential (task V10). Run in this order:

    python scripts/run_phonon_checks.py silicon        # machinery and model against a measurement
    python scripts/run_phonon_checks.py controls       # known phases; applies the decision rule
    python scripts/run_phonon_checks.py convergence    # numerical settings on one control
    python scripts/run_phonon_checks.py candidates     # refused unless the controls passed

The control list is fixed below, before any of them was run: every entry named in task V3 (13 ids).
None may be removed after seeing a result.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
from pymatgen.core import Lattice, Structure  # noqa: E402

from failsmart_matengine import ml_screen, phonon_check  # noqa: E402
from failsmart_matengine.methodology_checks import RULES_V  # noqa: E402

DATA = ROOT / "data"
CONTROL_IDS = [
    "mp-2809", "mp-2160", "mp-406", "mp-22811", "mp-4840", "mp-1079541", "mp-1078918",
    "mp-2231", "mp-22856", "mp-4468", "mp-20331", "mp-29678", "mp-22987",
]
CONVERGENCE_ID = "mp-2231"  # SnS: layered, low symmetry, small enough for a large supercell

# Crystalline silicon, first-order Raman line at room temperature (zone-centre optical phonon)
SI_CM1 = 520.5
SI_SOURCE = {
    "source_url": "https://arxiv.org/pdf/0912.2945",
    "quote": "For silicon (Si), a 4 cm\u22121 broad symmetric Raman line-shape centered at 520.5 cm\u22121 "
             "is observed at room temperature.",
    "opened_on": "2026-12-22",
}
THZ_PER_CM1 = 0.0299792458


def header() -> Dict[str, Any]:
    return {"model": ml_screen.model_info()["model_name"], "model_version": ml_screen.model_version(),
            "device": ml_screen.select_device(), "provenance": "MLIP"}


def write(name: str, content: Dict[str, Any]) -> None:
    (DATA / name).write_text(json.dumps(content, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def structures(cache: str) -> Dict[str, Dict[str, Any]]:
    records = json.loads((DATA / cache).read_text(encoding="utf-8"))
    return {r["mp_id"]: r for r in records}


def timed(rec: Dict[str, Any], **settings: Any) -> Dict[str, Any]:
    start = time.perf_counter()
    result = phonon_check.phonon_stability(Structure.from_dict(rec["structure_dict"]), **settings)
    return {"formula": rec["formula_pretty"], "nsites": rec["nsites"], "space_group": rec["sg_symbol_mp"],
            **result, "wall_seconds": round(time.perf_counter() - start, 1)}


def frozen_phonon_thz(primitive: Structure, model: str, h: float = 0.01) -> float:
    """Zone-centre optical frequency of silicon from the force on two atoms moved apart along
    [111]. Uses neither phonopy nor a supercell, so it checks the phonon code independently."""
    from ase import units
    from pymatgen.io.ase import AseAtomsAdaptor

    atoms = AseAtomsAdaptor.get_atoms(primitive, msonable=False)
    atoms.calc = ml_screen.load_calculator(model)
    bond = atoms.get_distance(0, 1, mic=True, vector=True)
    unit = bond / np.linalg.norm(bond)
    base = atoms.get_positions()
    projected = []
    for sign in (1, -1):
        pos = base.copy()
        pos[0] -= sign * unit * h / 2
        pos[1] += sign * unit * h / 2
        atoms.set_positions(pos)
        projected.append(float(atoms.get_forces()[1] @ unit))
    k = -(projected[0] - projected[1]) / (2 * h)
    mu = atoms.get_masses()[0] / 2
    return float(np.sqrt(k / mu * units._e / 1e-20 / units._amu) / (2 * np.pi) / 1e12)


def silicon() -> None:
    measured = SI_CM1 * THZ_PER_CM1
    prim = Structure.from_spacegroup("Fd-3m", Lattice.cubic(5.43), ["Si"], [[0, 0, 0]]).get_primitive_structure()
    rows = []
    for model in ("medium-0b3", "medium-mpa-0"):
        rel = ml_screen.relax(prim, model=model)
        relaxed = rel.pop("structure")
        for sc in ([3, 3, 3], [5, 5, 5]):
            ph = ml_screen.phonons(relaxed, supercell=sc, model=model)
            top = ph["gamma_frequencies_thz"][-1]
            rows.append({"model": model, "supercell": sc,
                         "lattice_constant_angstrom": round(float(relaxed.lattice.a) * 2 ** 0.5, 4),
                         "optical_phonon_thz": top,
                         "optical_phonon_thz_frozen_phonon": round(frozen_phonon_thz(relaxed, model), 4),
                         "error_against_measured_percent": round(100 * (top / measured - 1), 2),
                         "lowest_frequency_thz": ph["min_frequency_thz"]})
            print(rows[-1], flush=True)
    write("phonon_silicon_check.json", {
        **header(), "measured_cm1": SI_CM1, "measured_thz": round(measured, 3), **SI_SOURCE, "results": rows,
        "reading": "The two routes to the frequency share only the potential, so their agreement tests the phonon "
                   "code. The remaining difference from the measurement is the potential's own error (plus room-"
                   "temperature softening, which is not in a harmonic calculation)."})


def controls() -> None:
    records = structures("positive_controls_cache.json")
    results: Dict[str, Any] = {}
    for mid in CONTROL_IDS:
        results[mid] = timed(records[mid])
        r = results[mid]
        print(mid, r["formula"], r["lowest_frequency_thz"], r["stable"], r["relaxation"]["volume_change_percent"],
              (r["phonons"] or {}).get("supercell_atoms"), r["wall_seconds"], flush=True)
    summary = phonon_check.summarise_controls(results)
    write("phonon_controls.json", {
        **header(), "supercell_rule": phonon_check.SUPERCELL_RULE,
        "imaginary_threshold_thz": RULES_V["phonon_imaginary_threshold_thz"], **summary, "results": results})
    print(json.dumps(summary, indent=2))


def convergence() -> None:
    rec = structures("positive_controls_cache.json")[CONVERGENCE_ID]
    variants = {
        "default": {},
        "displacement_0.005": {"displacement": 0.005},
        "displacement_0.03": {"displacement": 0.03},
        "fmax_0.01": {"fmax": 1e-2},
        "fmax_0.001": {"fmax": 1e-3},
        "fmax_0.00001": {"fmax": 1e-5},
        "supercell_4x4x2": {"supercell": [4, 4, 2]},
        "supercell_5x5x2": {"supercell": [5, 5, 2]},
    }
    rows = {}
    for name, settings in variants.items():
        r = timed(rec, **settings)
        rows[name] = {"settings": settings, "converged": r["relaxation"]["converged"],
                      "lowest_frequency_thz": r["lowest_frequency_thz"],
                      "lowest_optical_at_centre_thz": r["phonons"] and r["phonons"]["gamma_frequencies_thz"][3],
                      "max_frequency_thz": r["phonons"] and r["phonons"]["max_frequency_thz"],
                      "supercell": r["phonons"] and r["phonons"]["supercell"],
                      "supercell_atoms": r["phonons"] and r["phonons"]["supercell_atoms"],
                      "wall_seconds": r["wall_seconds"]}
        print(name, rows[name], flush=True)
    write("phonon_convergence.json", {**header(), "mp_id": CONVERGENCE_ID, "formula": rec["formula_pretty"],
                                      "results": rows})


def candidates(limit: int) -> None:
    gate = json.loads((DATA / "phonon_controls.json").read_text(encoding="utf-8"))
    if not gate["candidates_allowed"] or gate["model"] != ml_screen.model_info()["model_name"]:
        raise SystemExit("the controls did not pass with this model: candidates are not run (task V10 step 5)")
    queue = json.loads(subprocess.run([sys.executable, "-m", "failsmart_matengine.methodology_checks", "queue"],
                                      cwd=ROOT, capture_output=True, text=True, check=True).stdout)
    records = structures("mp_live_candidates_cache.json")
    path = DATA / "phonon_candidates.json"
    results = json.loads(path.read_text(encoding="utf-8"))["results"] if path.exists() else {}
    order = sorted(queue, key=lambda r: (r["nsites"], r["candidate_id"]))
    for row in order[:limit]:
        mid = row["candidate_id"]
        if mid in results:
            continue
        try:
            results[mid] = timed(records[mid])
        except Exception as exc:  # recorded as not computed
            results[mid] = {"formula": records[mid]["formula_pretty"], "nsites": row["nsites"], "stable": None,
                            "lowest_frequency_thz": None, "error": f"{type(exc).__name__}: {exc}"[:300]}
        r = results[mid]
        print(mid, r["formula"], r["nsites"], r["lowest_frequency_thz"], r["stable"], r.get("wall_seconds"), flush=True)
        write("phonon_candidates.json", {
            **header(), "supercell_rule": phonon_check.SUPERCELL_RULE,
            "imaginary_threshold_thz": RULES_V["phonon_imaginary_threshold_thz"],
            "queue_length": len(queue), "n_run": len(results),
            "not_run": [q["candidate_id"] for q in order if q["candidate_id"] not in results],
            "note": "Flags only: a result from a machine-learned potential never rejects a candidate.",
            "results": results})


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", choices=["silicon", "controls", "convergence", "candidates"])
    ap.add_argument("--limit", type=int, default=1000, help="candidates: how many, smallest cells first")
    args = ap.parse_args()
    if args.what == "candidates":
        candidates(args.limit)
    else:
        {"silicon": silicon, "controls": controls, "convergence": convergence}[args.what]()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
