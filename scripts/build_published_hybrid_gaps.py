"""Match published screened-hybrid gaps to our entries and test them before use (task V5).

Source: Kim et al., Sci. Data 7, 387 (2020), figshare doi:10.6084/m9.figshare.12839240, version 7,
file hybrid_bandgap_210413.zip (CC BY 4.0). The raw archive is not committed. Download it from
https://ndownloader.figshare.com/files/27536420 and run, from the repository root:

    python scripts/build_published_hybrid_gaps.py <path to zip> --downloaded-on YYYY-MM-DD

Writes data/published_hybrid_gaps.json and data/hybrid_lookup_ablation.json.
The adoption rule is fixed in docs/METHODOLOGY_TASKS_V.md: at least 15 matched compounds and the
lower end of the paired bootstrap interval above zero. No correction is fitted to the published gaps.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import warnings
import zipfile
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Composition, Structure
from pymatgen.symmetry.groups import SpaceGroup

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
SOURCE = "Kim et al., Sci. Data 7, 387 (2020), doi:10.6084/m9.figshare.12839240"
SOURCE_MD5 = "c54c47eb1a27e2db46aafd74da275421"  # version 7, as listed by figshare
LICENSE = (
    "CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/legalcode), from the DataCite record that figshare "
    "registered for doi:10.6084/m9.figshare.12839240.v7; the figshare API returned an empty licence field"
)


def entry_formula(name: str, rec: Dict[str, Any]) -> str:
    """Reduced formula from the relaxed structure; some file names are truncated, so they are only a fallback."""
    poscar = rec.get("Structure_rlx")
    if poscar:
        lines = poscar.split("\n")
        amounts: Dict[str, int] = defaultdict(int)
        for symbol, count in zip(lines[5].split(), lines[6].split(), strict=True):
            amounts[symbol] += int(count)
        return Composition(amounts).reduced_formula
    return Composition(name.rsplit("_", 1)[0]).reduced_formula


def load_database(zip_path: Path) -> Dict[str, List[Dict[str, Any]]]:
    """Database entries with a hybrid gap, grouped by reduced formula."""
    by_formula: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    with zipfile.ZipFile(zip_path) as archive:
        for name in sorted(archive.namelist()):
            if not name.endswith(".json"):
                continue
            rec = json.loads(archive.read(name))
            if rec.get("Band_gap_HSE") is None:
                continue
            formula = entry_formula(name, rec)
            by_formula[formula].append(
                {
                    "file": name,
                    "gap_ev": round(float(rec["Band_gap_HSE"]), 4),
                    "soc": str(rec["SOC"]) == "True",
                    "space_group": int(rec["Space_group_rlx"]),
                    "poscar": rec.get("Structure_rlx"),
                }
            )
    return by_formula


def as_entry(rec: Dict[str, Any]) -> Dict[str, Any]:
    return {"gap_ev": rec["gap_ev"], "soc_included": rec["soc"], "database_file": rec["file"]}


def match_all(db: Dict[str, List[Dict[str, Any]]]) -> Dict[str, Any]:
    entries: Dict[str, Any] = {}
    bench: Dict[str, Any] = {}
    ambiguous: List[Dict[str, Any]] = []

    def settle(kind: str, mp_id: str, hits: List[Dict[str, Any]], out: Dict[str, Any]) -> None:
        if len(hits) == 1:
            out[mp_id] = as_entry(hits[0])
        elif hits:
            ambiguous.append({"kind": kind, "mp_id": mp_id, "matches": [as_entry(h) for h in hits]})

    matcher = StructureMatcher()
    for cand in json.loads((DATA / "mp_live_candidates_cache.json").read_text(encoding="utf-8")):
        structure = Structure.from_dict(cand["structure_dict"])
        same = db.get(structure.composition.reduced_formula, [])
        hits = [r for r in same if r["poscar"] and matcher.fit(structure, Structure.from_str(r["poscar"], fmt="poscar"))]
        settle("candidate", cand["mp_id"], hits, entries)

    with open(DATA / "gap_benchmark.csv", newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if not row["mp_id"].strip():
                continue
            formula = Composition(json.loads(row["stoichiometry_json"])).reduced_formula
            number = SpaceGroup(row["space_group"]).int_number
            hits = [r for r in db.get(formula, []) if r["space_group"] == number]
            settle("benchmark", row["mp_id"].strip(), hits, bench)
    return {"source": SOURCE, "entries": entries, "benchmark_matches": bench, "ambiguous": ambiguous}


def rmse(err: np.ndarray) -> float:
    return round(float(np.sqrt(np.mean(err ** 2))), 4)


def ablation(matches: Dict[str, Any], downloaded_on: str) -> Dict[str, Any]:
    rows = []
    with open(DATA / "gap_benchmark.csv", newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            hit = matches["benchmark_matches"].get(row["mp_id"].strip())
            if hit and row["measured_gap_ev"]:
                measured = float(row["measured_gap_ev"])
                rows.append((row["mp_id"], row["formula"], measured, hit["gap_ev"], float(row["loocv_gap_est_ev"])))
    measured = np.array([r[2] for r in rows])
    err_pub = np.array([r[3] for r in rows]) - measured
    err_est = np.array([r[4] for r in rows]) - measured
    d = np.abs(err_est) - np.abs(err_pub)
    rng = np.random.default_rng(0)
    means = d[rng.integers(0, len(d), (10_000, len(d)))].mean(axis=1)
    lo, hi = (float(v) for v in np.percentile(means, [2.5, 97.5]))
    return {
        "source": SOURCE,
        "license": LICENSE,
        "downloaded_on": downloaded_on,
        "source_file_md5": SOURCE_MD5,
        "n_overlap": len(rows),
        "rmse_published_hybrid_ev": rmse(err_pub),
        "rmse_calibrated_estimate_ev": rmse(err_est),
        "bias_published_hybrid_ev": round(float(err_pub.mean()), 4),
        "mean_improvement_ev": round(float(d.mean()), 4),
        "improvement_interval_95_ev": [round(lo, 4), round(hi, 4)],
        "adopted": bool(len(rows) >= 15 and lo > 0.0),
        "decision_rule": "n_overlap >= 15 and lower end of improvement_interval_95_ev > 0",
        "provenance": "COMPUTED_HERE on LITERATURE values (published hybrid gaps, measured gaps)",
        "compounds": [
            {"mp_id": r[0], "formula": r[1], "measured_ev": r[2], "published_hybrid_ev": r[3], "calibrated_loo_ev": r[4]}
            for r in rows
        ],
    }


def write_json(path: Path, payload: Dict[str, Any]) -> None:
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("zip_path", type=Path)
    ap.add_argument("--downloaded-on", required=True, help="date the archive was downloaded, YYYY-MM-DD")
    args = ap.parse_args()
    if hashlib.md5(args.zip_path.read_bytes()).hexdigest() != SOURCE_MD5:
        raise SystemExit("Archive does not match the published checksum")
    warnings.filterwarnings("ignore", module="pymatgen")
    matches = match_all(load_database(args.zip_path))
    result = ablation(matches, args.downloaded_on)
    write_json(DATA / "published_hybrid_gaps.json", matches)
    write_json(DATA / "hybrid_lookup_ablation.json", result)
    print(json.dumps({k: v for k, v in result.items() if k != "compounds"}, indent=2))
    print(f"candidates matched: {len(matches['entries'])}, ambiguous: {len(matches['ambiguous'])}")


if __name__ == "__main__":
    main()
