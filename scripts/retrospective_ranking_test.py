"""Does the ranking find in-window materials faster than simpler choices?

    python scripts/retrospective_ranking_test.py     # writes data/ranking_retrospective.json

Each benchmark compound has a measured gap. Its gap is predicted with that compound (or its whole
chemical family) left out of the fit, compounds are ranked by the predicted chance of lying in a
window, and the ranking is scored on the measured gaps. Compared with: random order, ranking on the
raw PBE gap, and PBE plus one constant shift fitted the same way.

Score: the fraction of in-window compounds among the first 10 of the list, divided by the fraction
in the whole list ("enrichment"; 1.0 is random). One window holds few compounds, so the score is
averaged over windows of the same width centred from 1.0 to 2.2 eV. The interval comes from
resampling compounds. Provenance: COMPUTED_HERE on MP_DFT and LITERATURE gaps.

Limits: the benchmark is not a random draw from the search space (it favours well-studied solar
materials), and this tests the gap ranking only, not whether a material makes a good cell.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List

import numpy as np

from failsmart_matengine import gap_model as gm

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "ranking_retrospective.json"
TOP_N, RESAMPLES = 10, 1000
CENTRES = np.arange(1.0, 2.2001, 0.05)


def predictions() -> Dict[str, np.ndarray]:
    rows = gm.load_benchmark()
    pbe = np.array([r["pbe"] for r in rows])
    y = np.array([r["measured"] for r in rows])
    x = np.array([gm._design_row(r["pbe"], r["stoich"]) for r in rows])
    singles = list(range(len(rows)))
    ones = np.ones((len(rows), 1))
    return {
        "measured": y,
        "calibrated, compound left out": y + gm._cv_errors(x, y - pbe, singles),
        "calibrated, family left out": y + gm._cv_errors(x, y - pbe, [r["family"] for r in rows]),
        "PBE plus constant shift": y + gm._cv_errors(ones, y - pbe, singles),
        "raw PBE": pbe,
    }


def enrichment(pred: np.ndarray, y: np.ndarray, width: float) -> float:
    scores: List[float] = []
    for c in CENTRES:
        hits = np.abs(y - c) <= width / 2
        if not hits.any():
            continue
        # With one error bar for all, the window probability falls with distance from the centre
        order = np.argsort(np.abs(pred - c), kind="stable")[:TOP_N]
        scores.append(hits[order].mean() / hits.mean())
    return float(np.mean(scores))


def run() -> Dict[str, object]:
    preds = predictions()
    y = preds.pop("measured")
    rng = np.random.default_rng(20261222)
    picks = [rng.integers(0, len(y), len(y)) for _ in range(RESAMPLES)]
    out: Dict[str, object] = {
        "method": __doc__.split("\n\n")[2].replace("\n", " "),
        "n_compounds": len(y), "top_n": TOP_N, "resamples": RESAMPLES, "enrichment": {},
    }
    for width in (0.20, 0.45):
        table = {}
        base = np.array([enrichment(preds["PBE plus constant shift"][p], y[p], width) for p in picks])
        for name, pred in preds.items():
            boots = np.array([enrichment(pred[p], y[p], width) for p in picks])
            table[name] = {
                "value": round(enrichment(pred, y, width), 2),
                "interval_95": [round(float(v), 2) for v in np.percentile(boots, [2.5, 97.5])],
                "minus_constant_shift_95": [round(float(v), 2) for v in np.percentile(boots - base, [2.5, 97.5])],
            }
        best = [min(1.0, (np.abs(y - c) <= width / 2).sum() / TOP_N) / (np.abs(y - c) <= width / 2).mean()
                for c in CENTRES if (np.abs(y - c) <= width / 2).any()]
        table["perfect knowledge"] = {"value": round(float(np.mean(best)), 2)}
        out["enrichment"][f"window {width:.2f} eV wide"] = table
    out["rmse_ev"] = {n: round(math.sqrt(float(np.mean((p - y) ** 2))), 3) for n, p in preds.items()}
    return out


if __name__ == "__main__":
    result = run()
    OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(result, indent=2))
