"""Vibrational stability from the machine-learned potential, known phases first (task V10).

Results are tagged MLIP and may only flag. Run the controls before any candidate:
    python scripts/run_phonon_checks.py silicon | convergence | controls | candidates
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional

from .methodology_checks import RULES_V
from .ml_screen import phonons, relax, supercell_for
from .schemas import ProvenanceTag

# More than 1 false alarm in 8 known phases: the model is not usable for this (task V10 step 5).
MAX_FALSE_UNSTABLE_FRACTION = 0.125

SUPERCELL_RULE = (
    "smallest whole-number repeats of the input cell whose three lattice vectors are all at least "
    f"{RULES_V['phonon_min_supercell_angstrom']:g} angstrom"
)


def phonon_stability(structure: Any, supercell: Optional[List[int]] = None,
                     displacement: Optional[float] = None, fmax: Optional[float] = None) -> Dict[str, Any]:
    """Relax the cell, compute harmonic phonons, report the lowest frequency.

    "stable" is True when the lowest frequency on an 8x8x8 mesh is above RULES_V's threshold,
    False when it is not, and None when the relaxation did not converge (nothing was computed,
    because phonons of an unrelaxed cell show imaginary modes that mean nothing).
    """
    relaxation = relax(structure, fmax=fmax)
    relaxed = relaxation.pop("structure")
    out: Dict[str, Any] = {
        "lowest_frequency_thz": None,
        "stable": None,
        "relaxation": relaxation,
        "phonons": None,
        "provenance": ProvenanceTag.MLIP.value,
    }
    if not relaxation["converged"]:
        return out
    repeats = supercell or supercell_for(relaxed, float(RULES_V["phonon_min_supercell_angstrom"]))
    result = phonons(relaxed, supercell=repeats, displacement=displacement)
    out["phonons"] = result
    out["lowest_frequency_thz"] = result["min_frequency_thz"]
    out["stable"] = bool(result["min_frequency_thz"] > float(RULES_V["phonon_imaginary_threshold_thz"]))
    return out


def summarise_controls(results: Dict[str, Dict[str, Any]]) -> Dict[str, Any]:
    """Count false alarms among known phases and apply the pre-stated decision rule.

    A control whose relaxation did not converge raises: it is neither a pass nor a false alarm.
    """
    undecided = [k for k, r in results.items() if r["stable"] is None]
    if undecided:
        raise ValueError(f"no result for {undecided}")
    false_unstable = [k for k, r in results.items() if not r["stable"]]
    fraction = len(false_unstable) / len(results)
    return {
        "n_controls": len(results),
        "false_unstable": false_unstable,
        "false_unstable_fraction": fraction,
        "max_false_unstable_fraction": MAX_FALSE_UNSTABLE_FRACTION,
        "candidates_allowed": fraction <= MAX_FALSE_UNSTABLE_FRACTION,
    }
