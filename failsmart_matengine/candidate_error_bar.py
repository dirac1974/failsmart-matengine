"""Error bar of computed gaps for candidates, from controls run in the database's cell.

Candidates are calculated in the cell stored by Materials Project, so only controls run in that
cell say how wrong a candidate's gap may be. The compounds, their measured gaps and the rule were
written down before any of the runs (data/database_cell_controls.json, decision D55). Measured gaps
corrected later are scored beside the published ones, and the larger error bar is used (decision D61).

    python -m failsmart_matengine.candidate_error_bar ID=FOLDER [ID=FOLDER ...]
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence

from scipy.stats import chi2

from . import dft_slice

_REPO_ROOT = Path(__file__).resolve().parents[1]
NAMED_JSON = _REPO_ROOT / "data" / "database_cell_controls.json"
RESULTS_JSON = _REPO_ROOT / "data" / "database_cell_results.json"

PUBLISHED_ERROR_EV = 0.36   # RMSE of one-shot screened hybrid gaps, Kim et al. 2020 (gap_model.SIGMA_DFT_DEFAULT_EV)
MAX_RMSE_TO_TRUST_EV = 0.25
MIN_COUNTED = 21
MIN_COPPER = 3
MIN_ANTIMONY = 2
MAX_SHARE_WITHOUT_NUMBER = 0.25


def judge(named: Mapping[str, Mapping[str, Any]], errors: Mapping[str, float]) -> Dict[str, Any]:
    """Apply the rule. ``named`` holds every planned control, ``errors`` the computed minus measured gaps in eV.

    A planned control without an error is a run that gave no number: it is listed and counts against the set.
    """
    unknown = set(errors) - set(named)
    if unknown:
        raise ValueError(f"not on the list fixed beforehand: {sorted(unknown)}")
    n = len(errors)
    missing = sorted(set(named) - set(errors))
    with_element = {el: sum(el in named[i]["elements"] for i in errors) for el in ("Cu", "Sb")}
    rmse = math.sqrt(sum(e * e for e in errors.values()) / n) if n else None
    upper = rmse * math.sqrt(n / chi2.ppf(0.05, n)) if n else None
    short: List[str] = []
    if n < MIN_COUNTED:
        short.append(f"{n} counted controls, {MIN_COUNTED} needed")
    if with_element["Cu"] < MIN_COPPER:
        short.append(f"{with_element['Cu']} with copper, {MIN_COPPER} needed")
    if with_element["Sb"] < MIN_ANTIMONY:
        short.append(f"{with_element['Sb']} with antimony, {MIN_ANTIMONY} needed")
    if len(missing) > MAX_SHARE_WITHOUT_NUMBER * len(named):
        short.append(f"{len(missing)} of {len(named)} planned runs gave no number")
    trusted = not short and rmse is not None and rmse <= MAX_RMSE_TO_TRUST_EV
    bar = upper if trusted else max(PUBLISHED_ERROR_EV, upper or 0.0)
    return {
        "bar_ev": round(bar, 4), "own_error_trusted": trusted, "not_enough_evidence": short,
        "rmse_ev": None if rmse is None else round(rmse, 4),
        "upper_limit_95_ev": None if upper is None else round(upper, 4),
        "mean_error_ev": round(sum(errors.values()) / n, 4) if n else None,
        "n_counted": n, "n_planned": len(named), "with_element": with_element, "without_number": missing,
    }


def collect(folders: Mapping[str, Sequence[str | Path]], out: Optional[str | Path] = RESULTS_JSON,
            named_path: str | Path = NAMED_JSON) -> Dict[str, Any]:
    """Read the run folders, check that each used the stored database cell, and apply the rule."""
    listed = json.loads(Path(named_path).read_text(encoding="utf-8"))
    named = listed["controls"]
    corrected = {i: v["gap_ev"] for i, v in listed.get("corrected_measured_gaps", {}).get("values", {}).items()}
    unknown = (set(folders) | set(corrected)) - set(named)
    if unknown:
        raise ValueError(f"not on the list fixed beforehand: {sorted(unknown)}")
    results: Dict[str, Any] = {}
    errors: Dict[str, float] = {}
    for i, paths in folders.items():
        files = [f for p in paths for f in sorted(Path(p).glob("*.out"))]
        cell = {**named[i]["structure"], "source": "Materials Project relaxed cell (MP_DFT)"}
        r = dft_slice._collect_one(i, files, True, stored=cell)
        counted = bool(r["usable_as_candidate_gap"] and r["structure_source"] == cell["source"])
        err = round(r["best_gap_ev"] - named[i]["measured_gap_ev"], 4) if counted else None
        if err is not None:
            errors[i] = err
        results[i] = {"formula": named[i]["formula"], "measured_gap_ev": named[i]["measured_gap_ev"],
                      "computed_gap_ev": r["best_gap_ev"] if counted else None, "error_ev": err, "counted": counted, "run": r}
    published = judge(named, errors)
    better = judge(named, {i: round(results[i]["computed_gap_ev"] - corrected[i], 4) if i in corrected else e for i, e in errors.items()})
    payload = {"bar_in_force_ev": max(published["bar_ev"], better["bar_ev"]), "judgement": published,
               "judgement_with_corrected_gaps": better, "results": results}
    if out is not None:
        Path(out).write_text(json.dumps(payload, indent=1) + "\n", encoding="utf-8")
    return payload


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Error bar for candidates from controls in the database's cell")
    ap.add_argument("pairs", nargs="+", metavar="ID=FOLDER")
    ap.add_argument("--out", default=str(RESULTS_JSON))
    a = ap.parse_args(argv)
    folders: Dict[str, List[str]] = {}
    for pair in a.pairs:
        i, p = pair.split("=", 1)
        folders.setdefault(i, []).append(p)
    got = collect(folders, a.out)
    for i, r in got["results"].items():
        print(i, r["formula"], r["measured_gap_ev"], r["computed_gap_ev"], r["error_ev"], *r["run"]["problems"], sep=" | ")
    print(json.dumps({k: v for k, v in got.items() if k != "results"}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
