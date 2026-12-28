"""Results shown in the README, rendered from the pipeline summary and the committed ranking test.

    python -m failsmart_matengine.report_blocks --write    # rewrite the block in README.md

The auditor and `tests/test_gap_closure.py` compare the committed block with a fresh render, so a
number in it cannot drift from `outputs/live_mp_discovery_summary.json`.
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

_REPO_ROOT = Path(__file__).resolve().parents[1]
SUMMARY_JSON = _REPO_ROOT / "outputs" / "live_mp_discovery_summary.json"
RANKING_JSON = _REPO_ROOT / "data" / "ranking_retrospective.json"
LITERATURE_JSON = _REPO_ROOT / "data" / "literature_checks.json"
README = _REPO_ROOT / "README.md"
BEGIN = "<!-- BEGIN GENERATED RESULTS -->\n"
END = "<!-- END GENERATED RESULTS -->"

_LAYER = {"TOP_ACTIVE_GLASS_185EV": "top", "BOTTOM_IR_075EV": "bottom"}
_COUNT_LABELS = (
    ("stage1_live_mp_ingested", "compounds screened"),
    ("stage2_hull_stable", "within 50 meV per atom of the convex hull, on the database's or the repaired value"),
    ("stage4_5_prescreen_finalists", "not excluded by strong evidence"),
    ("top_active_glass_finalists", "of those, closer to the top-cell window"),
    ("bottom_ir_scavenger_finalists", "of those, closer to the bottom-cell window"),
)


def _table(header: Sequence[str], rows: Sequence[Sequence[Any]]) -> List[str]:
    return [
        "| " + " | ".join(header) + " |",
        "|" + "---|" * len(header),
        *("| " + " | ".join(str(c) for c in row) + " |" for row in rows),
        "",
    ]


def _literature_gap(row: Dict[str, Any], checks: Dict[str, Any]) -> str:
    """A reported measured gap that is not used as this entry's gap, because the phase differs or is not stated."""
    if row.get("measured_polymorph_mp_id"):
        return f"{row['measured_polymorph_gap_ev']:.2f} eV (other phase, {row['measured_polymorph_mp_id']})"
    c = checks.get(row["candidate_id"], {})
    if c.get("measured_gap_ev") is None:
        return "-"
    phase = {True: "same phase", False: "other phase", None: "phase not stated"}[c.get("gap_phase_matches_entry")]
    reason = c.get("not_used_because")
    return f"{c['measured_gap_ev']:.2f} eV ({phase}{', ' + reason if reason else ''})"


def _ranking_test(rows: Dict[str, Any], queue: Sequence[str]) -> List[str]:
    """What the ranking is worth, from scripts/retrospective_ranking_test.py."""
    res = json.loads(RANKING_JSON.read_text(encoding="utf-8"))
    out = [
        "**Does the ranking work?** (`python scripts/retrospective_ranking_test.py`)",
        "",
        f"{res['n_compounds']} compounds with measured gaps were ranked with each one left out of the fit. The table "
        f"shows how many times more in-window compounds the first {res['top_n']} contain than a random pick. "
        "1.0 means no better than random.",
        "",
    ]
    names = list(next(iter(res["enrichment"].values())))
    cell = lambda e: f"{e['value']:.2f}" + (f" ({e['interval_95'][0]:.2f} to {e['interval_95'][1]:.2f})" if "interval_95" in e else "")
    out += _table(["Ranking"] + [f"{w} (95% interval)" for w in res["enrichment"]],
                  [[n] + [cell(t[n]) for t in res["enrichment"].values()] for n in names])
    ours = [t["calibrated, compound left out"] for t in res["enrichment"].values()]
    # New candidates mostly come from chemistries outside the benchmark, so the family test counts too
    unseen = [t["calibrated, family left out"] for t in res["enrichment"].values()]
    above_one = lambda entries: all(e["interval_95"][0] > 1.0 for e in entries)
    against_random = ("better than random" if above_one(ours + unseen) else
                      "**not shown to beat random order for a chemistry it was not fitted to**" if above_one(ours) else
                      "**not shown to beat random order**")
    beats_shift = all(e["minus_constant_shift_95"][0] > 0.0 for e in ours)
    out += [
        "The calibrated ranking is " + against_random
        + " and " + ("better than" if beats_shift else "**not shown to beat**")
        + " adding one constant to the PBE gap, although its gap error is smaller "
        f"({res['rmse_ev']['calibrated, compound left out']:.2f} against {res['rmse_ev']['PBE plus constant shift']:.2f} eV).",
        "",
    ]
    # The queue is ordered by class and cost as well, which this test does not cover
    mean = lambda ids: sum(rows[c]["window_probability"] for c in ids) / len(ids)
    by_p = sorted(queue, key=lambda c: -rows[c]["window_probability"])
    out += [
        "**This tests the gap ranking, not the queue below.** The queue also sorts by class and computing cost. Its first "
        f"10 have a mean chance of {mean(queue[:10]):.2f} of being in the window, all {len(queue)} have {mean(queue):.2f}, "
        f"and the 10 most likely have {mean(by_p[:10]):.2f}: the order favours cheap calculations on known phases, "
        "not likely hits.",
        "",
    ]
    return out


def _hull_line(h: Dict[str, Any]) -> str:
    """The repaired hull in two sentences ([rule](docs/HULL_RULE.md))."""
    below = [r["formula"] for r in h["below_parking_line_only_when_repaired"]]
    names = f"these below the 25 meV parking line: {', '.join(below) or 'none'}" if len(below) <= 12 else f"{len(below)} below the 25 meV parking line"
    use = "ranks and parks" if h["adopted_for_ranking"] else "is shown only and does not rank or park"
    return (f"**Hull distance.** The database leaves out energy corrections for many compounds with two anions. The repaired "
            f"value ([rule](docs/HULL_RULE.md)) {use}. It differs by more than 1 meV per atom for {len(h['changed'])} compounds, "
            f"cannot be verified for {len(h['not_verified'])}, and would bring {names}.")


def render_results_block(summary: Dict[str, Any]) -> str:
    """Markdown for the generated README block. Uses committed results only; no inline math."""
    counts, shortlist, model = summary["funnel_counts"], summary["ranked_shortlist"], summary["gap_model"]
    rows = {r["candidate_id"]: r for r in shortlist["not_excluded"]}
    ceiling = shortlist["max_window_probability_for_estimated_gap"]
    loo = model["leave_one_out"]
    checks = json.loads(LITERATURE_JSON.read_text(encoding="utf-8"))["checks"]
    out: List[str] = [
        "Generated by `python -m failsmart_matengine.report_blocks --write` from "
        "`outputs/live_mp_discovery_summary.json`. Do not edit by hand.",
        "",
        "**What the screen did**",
        "",
        *_table(("Count", "Meaning"), [(counts[k], label) for k, label in _COUNT_LABELS]),
        "Only a hull distance above 50 meV per atom, or a measured gap more than one error bar "
        "outside the window, rejects a compound. Everything else is a flag, including gaps computed here and "
        "calculated or published carrier masses and defect levels. Absorption strength is **not evaluated**.",
        "",
        _hull_line(summary["hull_check"]),
        "",
        "**Gap estimate** (used where no measured or computed gap exists)",
        "",
        f"`{model['form']}` with "
        + ", ".join(f"{k} = {v}" for k, v in model["coefficients"].items())
        + f", fitted to {model['n_benchmark']} measured gaps. Leave-one-out error: "
        f"MAE {loo['mae_ev']:.2f} eV, RMSE {loo['rmse_ev']:.2f} eV. "
        f"With an error bar of {model['sigma_ev']:.2f} eV, even a perfectly placed estimate has at most a "
        f"{ceiling['TOP_ACTIVE_GLASS_185EV']:.2f} chance of being inside the top window "
        f"and {ceiling['BOTTOM_IR_075EV']:.2f} inside the bottom window.",
        "",
    ]
    out += _ranking_test(rows, shortlist["dft_queue"])
    settled = [r for r in shortlist["not_excluded"] if r["gap_basis"] != "HEURISTIC"]
    if settled:
        out += ["**Not excluded, with a measured or computed gap**", ""]
        out += _table(
            ("ID", "Formula", "Layer", "Gap (eV)", "Basis", "P(window)", "Made before", "Flags"),
            [
                (r["candidate_id"], r["formula_reduced"], _LAYER[r["target_layer"]],
                 f"{r['gap_ev']:.2f} +/- {r['gap_sigma_ev']:.2f}", r["gap_basis"], f"{r['window_probability']:.2f}",
                 "yes" if r["is_experimentally_known"] else "no", ", ".join(r["screening_flags"]) or "-")
                for r in settled
            ],
        )
    kept = [c for c in summary["scorecards"] if c["stable"]["made_and_stable"] and c["queue_class"] != "PARK"]
    if kept:
        out += [
            "**Far from the hull in the database, but not parked** (shown to be made and to survive at room temperature, "
            "[rule](docs/MADE_BUT_PARKED.md); this says they exist, not that they are good absorbers)",
            "",
            *_table(("ID", "Formula", "Hull distance (meV per atom)", "Open problem"),
                    [(c["candidate_id"], c["formula_reduced"], f"{c['stable']['e_above_hull_mev']:.0f}",
                      c["stable"]["made_and_stable"]["open_problem"]) for c in kept]),
        ]
    out += [
        "**Calculation queue** (estimated gaps; ordered by class, then chance of being in the window "
        "per unit of computing cost)",
        "",
        "This is a list of what to calculate next, not a list of predicted absorbers.",
        "",
        *_table(
            ("Rank", "ID", "Formula", "Layer", "Class", "Gap (eV)", "P(window)", "Relative cost", "Priority",
             "Made before", "Measured gap in the literature, not used", "Flags"),
            [
                (i, cid, r["formula_reduced"], _LAYER[r["target_layer"]], r["queue_class"],
                 f"{r['gap_ev']:.2f} +/- {r['gap_sigma_ev']:.2f}", f"{r['window_probability']:.2f}",
                 f"{r['relative_cost']:.2f}", f"{r['queue_priority']:.4f}",
                 "yes" if r["is_experimentally_known"] else "no", _literature_gap(r, checks),
                 ", ".join(r["screening_flags"]) or "-")
                for i, (cid, r) in enumerate(((c, rows[c]) for c in shortlist["dft_queue"]), start=1)
                if r["queue_class"] != "PARK"
            ],
        ),
    ]
    parked = sum(1 for c in shortlist["dft_queue"] if rows[c]["queue_class"] == "PARK")
    out += [f"A further {parked} compounds are parked (critical elements, far from the hull, or large cells).", ""]
    out += ["**Excluded by a measured gap**", ""]
    out += _table(
        ("ID", "Formula", "Gap (eV)", "Basis"),
        [(r["candidate_id"], r["formula_reduced"], f"{r['gap_ev']:.2f}", r["gap_basis"])
         for r in shortlist["excluded_by_known_gap"]],
    )
    flags = summary["screening_flag_counts"]
    out += ["**How many compounds carry each flag**", "", *_table(("Flag", "Compounds"), list(flags.items()))]
    return "\n".join(out)


def readme_block(text: str) -> Optional[str]:
    m = re.search(re.escape(BEGIN) + "(.*?)" + re.escape(END), text, re.DOTALL)
    return m.group(1) if m else None


def write_readme_block(summary: Dict[str, Any], path: Path = README) -> None:
    text = path.read_text(encoding="utf-8")
    old = readme_block(text)
    if old is None:
        raise ValueError(f"{path} has no generated results markers")
    text = text.replace(BEGIN + old + END, BEGIN + render_results_block(summary) + END)
    path.write_text(text, encoding="utf-8", newline="\n")


def main(argv: Optional[Sequence[str]] = None) -> int:
    summary = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))
    if "--write" in (sys.argv[1:] if argv is None else argv):
        write_readme_block(summary)
        print("Rewrote the generated block in README.md")
    else:
        print(render_results_block(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
