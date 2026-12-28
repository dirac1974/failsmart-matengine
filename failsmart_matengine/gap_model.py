"""Calibrated band-gap model, measured-gap lookup and window probability.

This module is the single place the pipeline gets a band gap from. For a
Materials Project entry it returns the best available value, in this order:

1. ``LITERATURE``    a measured optical gap for that exact entry
                     (``data/gap_benchmark.csv``, rows with an ``mp_id`` whose
                     ``verification`` is CONFIRMED or SECOND_HAND; the evidence
                     is in ``data/gap_benchmark_audit.json``).
2. ``COMPUTED_HERE`` a first-principles gap computed with the DFT run kit
                     (``data/dft_results.json``, written by ``dft_slice collect``).
3. ``HEURISTIC``     the calibrated correction to the Materials Project PBE gap
                     (coefficients in ``data/gap_model.json``).

The calibrated correction is

    E_g = max(0, E_PBE + c0 + c1 / max(4.5, eps_inf) - c2 * soc_raw)

with non-negative coefficients fitted to the measured gaps in
``data/gap_benchmark.csv``. Its error bar is the leave-one-out RMSE, because a
normal error model needs a standard deviation, not a mean absolute error.

Run ``python -m failsmart_matengine.gap_model`` to refit and rewrite
``data/gap_model.json`` from the benchmark file.
"""

from __future__ import annotations

import csv
import json
import math
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[1]
BENCHMARK_CSV = _REPO_ROOT / "data" / "gap_benchmark.csv"
MODEL_JSON = _REPO_ROOT / "data" / "gap_model.json"
DFT_RESULTS_JSON = _REPO_ROOT / "data" / "dft_results.json"
SUPERCELL_HYBRID_JSON = _REPO_ROOT / "data" / "cp2k_hybrid_gaps.json"
DATABASE_CELL_RESULTS_JSON = _REPO_ROOT / "data" / "database_cell_results.json"

# Target windows (eV)
WINDOWS: Dict[str, Tuple[float, float]] = {
    "TOP_ACTIVE_GLASS_185EV": (1.75, 1.95),
    "BOTTOM_IR_075EV": (0.70, 0.85),
}

# Only a gap whose source was opened and supports it is served as measured, because a measured gap
# can reject a compound. Other benchmark rows stay in the fit only.
SERVED_VERIFICATIONS = ("CONFIRMED", "SECOND_HAND")

# Two database entries that are mirror images of each other are one material. The measured gap serves both, but the
# compound enters the fit once: with both rows, leaving one out would leave its twin in.
MIRROR_IMAGES = {"mp-16988": "mp-17322"}  # Cu2SrSnS4, P3_121 and P3_221

# Error bars (eV, one standard deviation) by basis.
# ASSUMED: spread between reported optical gaps of the same compound (method, temperature, film vs crystal).
SIGMA_LITERATURE_EV = 0.10
# LITERATURE: RMSE of one-shot screened-hybrid gaps against 116 measured gaps (Kim et al., Sci. Data 7, 387, 2020). Replaced by the run kit's own controls once they exist.
SIGMA_DFT_DEFAULT_EV = 0.36
# With few controls the kit's own error is not known well: for the first five (RMSE 0.17 eV) the 95% upper
# limit is 0.36 eV. Until this many controls exist the published error is the minimum.
MIN_CONTROLS_TO_TRUST_KIT_SIGMA = 10


# ----------------------------------------------------------------------------
# Features (HEURISTIC inputs to the correction)
# ----------------------------------------------------------------------------

def _frac(stoich: Dict[str, float], elements: Sequence[str]) -> float:
    total = max(1e-12, float(sum(stoich.values())))
    return float(sum(stoich.get(e, 0) for e in elements)) / total


def soc_raw_ev(stoich: Dict[str, float]) -> float:
    """Composition-weighted spin-orbit proxy (HEURISTIC)."""
    return round(
        0.03
        + 0.72 * _frac(stoich, ("Bi", "Pb"))
        + 0.42 * _frac(stoich, ("I", "Te"))
        + 0.20 * (_frac(stoich, ("Sb", "Sn")) + _frac(stoich, ("Br", "Se"))),
        3,
    )


def eps_inf_heuristic(pbe_gap_ev: float, stoich: Dict[str, float]) -> float:
    """Penn-style high-frequency dielectric constant proxy (HEURISTIC)."""
    val = (
        12.2
        - 2.6 * pbe_gap_ev
        - 1.8 * _frac(stoich, ("O",))
        + 2.2 * (_frac(stoich, ("Bi", "Pb")) + _frac(stoich, ("Sb", "Sn")))
    )
    return round(float(np.clip(val, 4.8, 15.5)), 2)


def _design_row(pbe_gap_ev: float, stoich: Dict[str, float], eps_inf: Optional[float] = None) -> List[float]:
    eps = eps_inf if eps_inf is not None else eps_inf_heuristic(pbe_gap_ev, stoich)
    return [1.0, 1.0 / max(4.5, eps), -soc_raw_ev(stoich)]


# ----------------------------------------------------------------------------
# Benchmark and fit
# ----------------------------------------------------------------------------

def load_benchmark(path: Path = BENCHMARK_CSV, mirror_images: bool = False) -> List[Dict[str, Any]]:
    """Benchmark rows that have both a Materials Project PBE gap and a measured gap, each material once unless asked."""
    rows: List[Dict[str, Any]] = []
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if not r.get("mp_pbe_gap_ev") or not r.get("measured_gap_ev") or not r.get("mp_id"):
                continue
            if r["mp_id"].strip() in MIRROR_IMAGES and not mirror_images:
                continue
            rows.append(
                {
                    "formula": r["formula"],
                    "mp_id": r["mp_id"].strip(),
                    "family": r["chemical_family"],
                    "stoich": {k: float(v) for k, v in json.loads(r["stoichiometry_json"]).items()},
                    "pbe": float(r["mp_pbe_gap_ev"]),
                    "measured": float(r["measured_gap_ev"]),
                    "doi": r.get("source_doi", ""),
                    "url": r.get("source_url", ""),
                    "verification": (r.get("verification") or "UNVERIFIED").strip(),
                }
            )
    return rows


def _nnls(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    from scipy.optimize import nnls

    coef, _ = nnls(a, b)
    return coef


def _cv_errors(x: np.ndarray, target: np.ndarray, groups: Sequence[Any]) -> np.ndarray:
    """Held-out residuals (prediction minus target) with each group left out in turn."""
    groups_arr = np.array([str(g) for g in groups])
    resid = np.zeros_like(target)
    for g in sorted(set(groups_arr)):
        test = groups_arr == g
        coef = _nnls(x[~test], target[~test])
        resid[test] = x[test] @ coef - target[test]
    return resid


def _summary(resid: np.ndarray) -> Dict[str, float]:
    return {
        "mae_ev": round(float(np.mean(np.abs(resid))), 4),
        "rmse_ev": round(float(np.sqrt(np.mean(resid ** 2))), 4),
        "bias_ev": round(float(np.mean(resid)), 4),
        "max_abs_ev": round(float(np.max(np.abs(resid))), 4),
    }


def fit_from_benchmark(path: Path = BENCHMARK_CSV) -> Dict[str, Any]:
    """Fit the correction and cross-validate it. Returns the model dictionary."""
    rows = load_benchmark(path)
    x = np.array([_design_row(r["pbe"], r["stoich"]) for r in rows], dtype=float)
    pbe = np.array([r["pbe"] for r in rows], dtype=float)
    measured = np.array([r["measured"] for r in rows], dtype=float)
    target = measured - pbe  # the correction to learn

    coef = _nnls(x, target)
    in_sample = np.maximum(0.0, pbe + x @ coef) - measured
    loo = _cv_errors(x, target, list(range(len(rows))))
    lofo = _cv_errors(x, target, [r["family"] for r in rows])
    has_cu_ag = np.array([(r["stoich"].get("Cu", 0) + r["stoich"].get("Ag", 0)) > 0 for r in rows])

    return {
        "form": "E_g = max(0, E_PBE + c0 + c1 / max(4.5, eps_inf) - c2 * soc_raw)",
        "coefficients": {"c0": round(float(coef[0]), 4), "c1": round(float(coef[1]), 4), "c2": round(float(coef[2]), 4)},
        "n_benchmark": len(rows),
        "benchmark_file": "data/gap_benchmark.csv",
        "in_sample": _summary(in_sample),
        "leave_one_out": _summary(loo),
        "leave_one_family_out": _summary(lofo),
        "leave_one_out_cu_ag": _summary(loo[has_cu_ag]),
        "leave_one_out_no_cu_ag": _summary(loo[~has_cu_ag]),
        "raw_pbe": _summary(pbe - measured),
        "sigma_ev": round(float(np.sqrt(np.mean(loo ** 2))), 2),
        "sigma_basis": "leave-one-out RMSE",
        "provenance": "COMPUTED_HERE (fit) on MP_DFT (PBE gaps) and LITERATURE (measured gaps)",
    }


@lru_cache(maxsize=1)
def load_model() -> Dict[str, Any]:
    """Load the committed model; refit from the benchmark if the file is missing."""
    if MODEL_JSON.exists():
        return json.loads(MODEL_JSON.read_text(encoding="utf-8"))
    return fit_from_benchmark()


def predict_gap(pbe_gap_ev: float, stoich: Dict[str, float], eps_inf: Optional[float] = None) -> Tuple[float, float]:
    """Calibrated gap estimate and its one-sigma error bar (eV). Provenance: HEURISTIC."""
    model = load_model()
    c = model["coefficients"]
    row = _design_row(pbe_gap_ev, stoich, eps_inf)
    eg = max(0.0, pbe_gap_ev + c["c0"] * row[0] + c["c1"] * row[1] + c["c2"] * row[2])
    return round(float(eg), 2), float(model["sigma_ev"])


# ----------------------------------------------------------------------------
# Measured and computed gaps
# ----------------------------------------------------------------------------

@lru_cache(maxsize=1)
def measured_gap_table() -> Dict[str, Dict[str, Any]]:
    """Verified measured optical gaps keyed by Materials Project id (LITERATURE)."""
    table: Dict[str, Dict[str, Any]] = {}
    if BENCHMARK_CSV.exists():
        for r in load_benchmark(mirror_images=True):
            if r["verification"] not in SERVED_VERIFICATIONS:
                continue
            table[r["mp_id"]] = {"gap_ev": r["measured"], "doi": r["doi"], "url": r["url"], "formula": r["formula"]}
    return table


@lru_cache(maxsize=1)
def dft_gap_table() -> Dict[str, Dict[str, Any]]:
    """Usable first-principles gaps from the DFT run kit, keyed by id (COMPUTED_HERE).

    Entries not marked usable (for example a semilocal gap of a control compound) are dropped.
    A run in the database's cell gets the error bar of the controls run in that cell (decisions D55 and D61),
    not the one of the controls in the experimental cell."""
    if not DFT_RESULTS_JSON.exists():
        return {}
    data = json.loads(DFT_RESULTS_JSON.read_text(encoding="utf-8"))
    trusted = data.get("sigma", {}).get("n_controls", 0) >= MIN_CONTROLS_TO_TRUST_KIT_SIGMA
    floor = 0.0 if trusted else SIGMA_DFT_DEFAULT_EV
    database_cell_bar = None
    if DATABASE_CELL_RESULTS_JSON.exists():
        database_cell_bar = float(json.loads(DATABASE_CELL_RESULTS_JSON.read_text(encoding="utf-8"))["bar_in_force_ev"])

    def bar(v: Dict[str, Any]) -> float:
        if database_cell_bar is not None and v.get("experimental_geometry") is not True:
            return database_cell_bar
        return max(floor, v.get("sigma_ev") or SIGMA_DFT_DEFAULT_EV)

    return {
        k: {**v, "sigma_ev": bar(v)} for k, v in data.get("results", {}).items()
        if v.get("best_gap_ev") is not None
        and v.get("usable_as_candidate_gap") is True
        and v.get("gap_level") == "HYBRID_PLUS_SOC_SHIFT"
    }


@lru_cache(maxsize=1)
def supercell_hybrid_table() -> Dict[str, Dict[str, Any]]:
    """Hybrid gaps of larger cells from CP2K, keyed by id (COMPUTED_HERE, no spin-orbit coupling).

    Empty unless the method passed the test that was fixed before it was run (decisions D43 and D44)."""
    if not SUPERCELL_HYBRID_JSON.exists():
        return {}
    data = json.loads(SUPERCELL_HYBRID_JSON.read_text(encoding="utf-8"))
    if data["test"]["accepted"] is not True:
        return {}
    floor = 0.0 if data["test"]["controls"] >= MIN_CONTROLS_TO_TRUST_KIT_SIGMA else SIGMA_DFT_DEFAULT_EV
    sigma = max(floor, float(data["test"]["rmse_ev"]))
    return {k: {"gap_ev": float(v["gap_ev"]), "sigma_ev": sigma} for k, v in data["gaps"].items() if v["gap_ev"] > 0}


@lru_cache(maxsize=1)
def measured_polymorph_table() -> Dict[str, Tuple[str, float]]:
    """Measured gaps keyed by reduced formula, so a different polymorph can be flagged.

    With several measured polymorphs the first by id is shown: one is enough to say that this
    composition has been measured.
    """
    from pymatgen.core import Composition

    table: Dict[str, Tuple[str, float]] = {}
    for mp_id, row in sorted(measured_gap_table().items()):
        table.setdefault(Composition(row["formula"]).reduced_formula, (mp_id, round(float(row["gap_ev"]), 2)))
    return table


def measured_polymorph(mp_id: str, stoich: Dict[str, float]) -> Optional[Tuple[str, float]]:
    """(id, measured gap) of another polymorph of this composition, or None."""
    from pymatgen.core import Composition

    hit = measured_polymorph_table().get(Composition(stoich).reduced_formula)
    return hit if hit and hit[0] != mp_id else None


def clear_caches() -> None:
    load_model.cache_clear()
    measured_polymorph_table.cache_clear()
    supercell_hybrid_table.cache_clear()
    measured_gap_table.cache_clear()
    dft_gap_table.cache_clear()


def resolve_gap(mp_id: str, pbe_gap_ev: float, stoich: Dict[str, float], eps_inf: Optional[float] = None) -> Dict[str, Any]:
    """Best available gap for an entry, with error bar, basis and source."""
    est, est_sigma = predict_gap(pbe_gap_ev, stoich, eps_inf)
    out: Dict[str, Any] = {"gap_heuristic_ev": est, "gap_heuristic_sigma_ev": est_sigma}

    measured = measured_gap_table().get(mp_id)
    if measured:
        out.update(
            gap_ev=round(float(measured["gap_ev"]), 2),
            sigma_ev=SIGMA_LITERATURE_EV,
            basis="LITERATURE",
            source=measured["doi"] or measured["url"],
        )
        return out

    polymorph = measured_polymorph(mp_id, stoich)
    if polymorph:
        out.update(measured_polymorph_mp_id=polymorph[0], measured_polymorph_gap_ev=polymorph[1])

    dft = dft_gap_table().get(mp_id)
    if dft:
        out.update(
            gap_ev=round(float(dft["best_gap_ev"]), 2),
            sigma_ev=float(dft["sigma_ev"]),
            basis="COMPUTED_HERE",
            source=str(dft.get("method", "dft_slice")),
        )
        return out

    hybrid = supercell_hybrid_table().get(mp_id)
    if hybrid:
        out.update(
            gap_ev=round(hybrid["gap_ev"], 2),
            sigma_ev=round(hybrid["sigma_ev"], 3),
            basis="COMPUTED_HERE",
            source="database PBE gap plus hybrid shift from one supercell (cp2k_slice), no spin-orbit coupling",
        )
        return out

    out.update(gap_ev=est, sigma_ev=est_sigma, basis="HEURISTIC", source="data/gap_model.json")
    return out


# ----------------------------------------------------------------------------
# Window probability and gate
# ----------------------------------------------------------------------------

def window_probability(gap_ev: float, sigma_ev: float, layer: str) -> float:
    """Probability that the true gap lies in the layer's target window, for a normal error model."""
    lo, hi = WINDOWS[layer]
    s = max(1e-9, sigma_ev) * math.sqrt(2.0)
    return round(0.5 * (math.erf((hi - gap_ev) / s) - math.erf((lo - gap_ev) / s)), 6)


def best_layer(gap_ev: float, sigma_ev: float) -> str:
    """Layer whose window the gap is more likely to be in."""
    return max(WINDOWS, key=lambda layer: window_probability(gap_ev, sigma_ev, layer))


def within_one_sigma(gap_ev: float, sigma_ev: float, layer: str) -> bool:
    """Gate rule: the target window lies within one error bar of the gap."""
    lo, hi = WINDOWS[layer]
    return (lo - sigma_ev) <= gap_ev <= (hi + sigma_ev)


def refresh_benchmark_estimates(path: Path = BENCHMARK_CSV) -> None:
    """Rewrite the fitted and leave-one-out estimate columns of the benchmark for the current rows."""
    rows = load_benchmark(path)
    x = np.array([_design_row(r["pbe"], r["stoich"]) for r in rows], dtype=float)
    pbe = np.array([r["pbe"] for r in rows], dtype=float)
    target = np.array([r["measured"] for r in rows], dtype=float) - pbe
    fitted = np.maximum(0.0, pbe + x @ _nnls(x, target))
    held_out = np.maximum(0.0, pbe + target + _cv_errors(x, target, list(range(len(rows)))))
    by_id = {r["mp_id"]: (f, h) for r, f, h in zip(rows, fitted, held_out)}
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        fields, table = list(reader.fieldnames or []), list(reader)
    for row in table:
        mp_id = MIRROR_IMAGES.get(row["mp_id"].strip(), row["mp_id"].strip())
        if mp_id in by_id:
            f, h = by_id[mp_id]
            row["refit_gap_est_ev"], row["loocv_gap_est_ev"] = str(round(float(f), 3)), str(round(float(h), 3))
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)


def main() -> None:
    refresh_benchmark_estimates()
    model = fit_from_benchmark()
    MODEL_JSON.write_text(json.dumps(model, indent=2) + "\n", encoding="utf-8")
    clear_caches()
    print(json.dumps(model, indent=2))
    print(f"\nWrote {MODEL_JSON.relative_to(_REPO_ROOT)}")


if __name__ == "__main__":
    main()
