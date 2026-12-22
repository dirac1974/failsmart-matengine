"""V8: compare the heuristic band-edge estimate with measured electron affinities.

Reads  data/band_edge_benchmark.csv (one measured value per compound) and
       data/band_edge_benchmark_alternates.csv (second measurements of the same compounds).
Writes data/band_edge_model.json.

The estimate is also compared with a trivial baseline that ignores chemistry: predict, for each
compound, the mean measured affinity of the other compounds (leave-one-out).

Rule used to choose the main value when a compound had several, fixed before any error was computed:
single crystal before film, then directly measured conduction band before ionisation potential minus
gap, then the more recent paper.

Run from the repository root: python scripts/benchmark_band_edges.py
"""

from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, List

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from pymatgen.core import Composition  # noqa: E402

from failsmart_matengine.realistic_commercialization import estimate_band_edges  # noqa: E402

DATA = ROOT / "data"
OXYGEN = "O"
LONE_PAIR = ("Bi", "Sb")


def read_rows(name: str) -> List[Dict[str, str]]:
    with (DATA / name).open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def stoichiometry(formula: str) -> Dict[str, int]:
    return {str(el): int(n) for el, n in Composition(formula).get_el_amt_dict().items()}


def estimated_affinity(row: Dict[str, str]) -> float:
    cbm, _ = estimate_band_edges(stoichiometry(row["formula"]), float(row["measured_gap_ev"]))
    return -cbm


def stats(errors: List[float]) -> Dict[str, Any]:
    n = len(errors)
    return {
        "n": n,
        "mae_ev": round(sum(abs(e) for e in errors) / n, 3),
        "rmse_ev": round(math.sqrt(sum(e * e for e in errors) / n), 3),
        "bias_ev": round(sum(errors) / n, 3),
        "max_abs_ev": round(max(abs(e) for e in errors), 3),
    }


def leave_one_out_mean_errors(measured: List[float]) -> List[float]:
    total, n = sum(measured), len(measured)
    return [(total - m) / (n - 1) - m for m in measured]


def pearson_r(x: List[float], y: List[float]) -> float:
    mx, my = sum(x) / len(x), sum(y) / len(y)
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    return sxy / math.sqrt(sum((a - mx) ** 2 for a in x) * sum((b - my) ** 2 for b in y))


def compare(rows: List[Dict[str, str]]) -> Dict[str, Any]:
    """Estimate and baseline errors on the same rows; the baseline mean uses only these rows."""
    measured = [float(r["measured_electron_affinity_ev"]) for r in rows]
    est = stats([estimated_affinity(r) - m for r, m in zip(rows, measured)])
    base = stats(leave_one_out_mean_errors(measured))
    return {"estimate": est, "baseline_mean": base, "estimate_beats_baseline_rmse": est["rmse_ev"] < base["rmse_ev"]}


def main() -> Dict[str, Any]:
    rows = read_rows("band_edge_benchmark.csv")
    alternates = read_rows("band_edge_benchmark_alternates.csv")
    measured = [float(r["measured_electron_affinity_ev"]) for r in rows]
    estimated = [estimated_affinity(r) for r in rows]
    errors = [e - m for e, m in zip(estimated, measured)]
    base_errors = leave_one_out_mean_errors(measured)

    main_by_formula = {r["formula"]: float(r["measured_electron_affinity_ev"]) for r in rows}
    alt_by_formula = {r["formula"]: r for r in alternates}
    spread = [
        abs(float(r["measured_electron_affinity_ev"]) - main_by_formula[r["formula"]]) for r in alternates
    ]
    has = lambda r, els: any(el in stoichiometry(r["formula"]) for el in els)  # noqa: E731
    result: Dict[str, Any] = {
        "description": "Error of the HEURISTIC estimate_band_edges against measured electron affinities. "
        "error = estimated minus measured affinity.",
        "provenance": {"measured": "LITERATURE", "estimate": "HEURISTIC", "errors": "COMPUTED_HERE"},
        "generated_by": "scripts/benchmark_band_edges.py",
        **stats(errors),
        "pearson_r_estimate_vs_measured": round(pearson_r(estimated, measured), 3),
        "baseline_mean_affinity_leave_one_out": stats(base_errors),
        "estimate_beats_baseline_rmse": stats(errors)["rmse_ev"] < stats(base_errors)["rmse_ev"],
        "subsets": {
            "chalcogenides_without_oxygen": compare([r for r in rows if not has(r, (OXYGEN,))]),
            "bismuth_or_antimony": compare([r for r in rows if has(r, LONE_PAIR)]),
        },
        "alternate_measurements_swapped_in": compare([alt_by_formula.get(r["formula"], r) for r in rows]),
        "spread_between_two_measurements_of_one_compound_ev": {
            "n": len(spread),
            "mean": round(sum(spread) / len(spread), 3),
            "max": round(max(spread), 3),
        },
        "per_compound": [
            {
                "formula": r["formula"],
                "measured_affinity_ev": m,
                "estimated_affinity_ev": round(e, 3),
                "error_ev": round(err, 3),
                "baseline_error_ev": round(b, 3),
            }
            for r, m, e, err, b in zip(rows, measured, estimated, errors, base_errors)
        ],
    }
    (DATA / "band_edge_model.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
