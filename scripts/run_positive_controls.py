"""Run every positive control (a material with a published working cell) through the funnel.

    python scripts/run_positive_controls.py                 # ids from data/positive_controls.csv
    python scripts/run_positive_controls.py --ids mp-2809 --out some.json

Records come from data/positive_controls_cache.json when it exists (see
scripts/build_positive_controls_cache.py, which needs no key); otherwise they are fetched with
MP_API_KEY and that file is written. The failure ledger is a temporary file, never a committed one.
An id with a record but whose dossier raises is reported with primary_failure_mode
"PIPELINE_ERROR" and the message, so that it cannot be mistaken for a pass.
"""

from __future__ import annotations

import argparse
import csv
import datetime
import json
import sys
import tempfile
from pathlib import Path
from typing import Any, Dict, List

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from failsmart_matengine.ledger import ContrastiveFailureLedger  # noqa: E402
from failsmart_matengine.mp_live_discovery import (  # noqa: E402
    build_live_mp_candidate_dossier,
    fetch_mp_records_by_id,
    load_negative_synthesis_priors,
)

CONTROLS_CSV = ROOT / "data" / "positive_controls.csv"
CACHE = ROOT / "data" / "positive_controls_cache.json"
RESULTS = ROOT / "data" / "positive_control_results.json"


def load_records(ids: List[str]) -> List[Dict[str, Any]]:
    if CACHE.exists():
        by_id = {r["mp_id"]: r for r in json.loads(CACHE.read_text(encoding="utf-8"))}
        missing = [i for i in ids if i not in by_id]
        if missing:
            raise SystemExit(f"{CACHE.name} has no record for {missing}; rebuild it first")
        return [by_id[i] for i in ids]
    records = fetch_mp_records_by_id(ids)
    CACHE.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
    return records


def summarise(rec: Dict[str, Any], dossier: Dict[str, Any]) -> Dict[str, Any]:
    cand = dossier.get("candidate") or {}
    elec = dossier.get("electronics") or {}
    return {
        "formula": rec["formula_pretty"],
        "structural_dimensionality": cand.get("structural_dimensionality"),
        "target_layer": cand.get("target_layer"),
        "gap_basis": elec.get("gap_basis"),
        "primary_failure_mode": dossier.get("primary_failure_mode"),
        # null (not an empty list) while the pipeline does not produce flags
        "screening_flags": dossier.get("screening_flags"),
        "stage_reached": dossier.get("stage_reached"),
        "reason": dossier.get("reason"),
    }


def run(ids: List[str]) -> Dict[str, Any]:
    priors = load_negative_synthesis_priors()
    results: Dict[str, Any] = {}
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        ledger = ContrastiveFailureLedger(Path(tmp) / "controls_ledger.db")
        for rec in load_records(ids):
            try:
                dossier = build_live_mp_candidate_dossier(rec, priors, ledger)
            except Exception as exc:  # reported, not hidden: see the module docstring
                dossier = {"primary_failure_mode": "PIPELINE_ERROR", "reason": f"{type(exc).__name__}: {exc}"}
            results[rec["mp_id"]] = summarise(rec, dossier)
    return {"generated_on": datetime.date.today().isoformat(), "results": results}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ids", nargs="*")
    ap.add_argument("--out", type=Path, default=RESULTS)
    args = ap.parse_args()
    ids = args.ids
    if not ids:
        with CONTROLS_CSV.open(encoding="utf-8", newline="") as f:
            ids = [r["mp_id"] for r in csv.DictReader(f)]
    out = run(ids)
    args.out.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    for mid, r in out["results"].items():
        print(f"{mid:12s} {r['formula']:12s} {str(r['structural_dimensionality']):12s} "
              f"stage {r['stage_reached']} {r['primary_failure_mode']}: {r['reason']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
