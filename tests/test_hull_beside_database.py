"""Default use of the repaired hull: shown, may let a compound in, never ranks, parks or rejects."""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

from failsmart_matengine import failure_evidence as fe
from failsmart_matengine import hull_repair as hr
from failsmart_matengine import mp_live_discovery as live
from failsmart_matengine.ledger import ContrastiveFailureLedger

ROOT = Path(__file__).resolve().parents[1]


class _Fake:
    """A hull that answers one fixed value, so that the use of the value is tested and not its size."""

    def __init__(self, repaired, status=hr.VERIFIED):
        self.answer = {"status": status, "reason": "no record", "repaired_hull_mev": repaired, "pbe_hull_mev": repaired,
                       "restored_mev_per_atom": {}, "competitors": [], "mixes_gga_and_gga_u": []}

    def evaluate(self, _):
        return dict(self.answer)


def _dossier(stored, hull, tmp_path):
    rec = copy.deepcopy(next(r for r in live.fetch_live_mp_semiconductors() if r["mp_id"] == "mp-1192595"))
    rec["energy_above_hull_mev"] = stored
    rec = hr.apply_repaired_hull([rec], hull)[0]
    return live.build_live_mp_candidate_dossier(rec, live.load_negative_synthesis_priors(), ContrastiveFailureLedger(tmp_path / "l.db"))


def _entry(stored, hull):
    got = hr.split_intake([{"mp_id": "mp-1", "formula_pretty": "X", "energy_above_hull_mev": stored}], hull)
    return next(k for k, v in got.items() if v)


def test_the_default_is_not_full_adoption():
    assert hr.ADOPT_REPAIRED_HULL is False


@pytest.mark.parametrize("stored,hull,expected", [
    (80.0, _Fake(0.0), "admitted"),       # let in by the repaired value
    (10.0, _Fake(80.0), "admitted"),      # never put out by it
    (80.0, _Fake(60.0), "rejected"),      # both above the limit
    (50.01, _Fake(50.01), "rejected"),
    (80.0, _Fake(None, hr.NOT_VERIFIED), "held"),
    (10.0, _Fake(None, hr.NOT_VERIFIED), "admitted"),
])
def test_entry_test(stored, hull, expected):
    assert _entry(stored, hull) == expected


def test_full_adoption_can_reject_what_the_default_keeps():
    rec = [{"mp_id": "mp-1", "formula_pretty": "X", "energy_above_hull_mev": 10.0}]
    assert len(hr.split_intake(rec, _Fake(80.0), adopt=True)["rejected"]) == 1


def test_the_pipeline_gate_follows_the_entry_test_and_reports_the_database_value(tmp_path):
    let_in = _dossier(80.0, _Fake(0.0), tmp_path)
    assert let_in["status"] == "PROMOTED"
    assert let_in["stability"]["e_above_hull_0k_mev"] == 80.0
    assert let_in["stability"]["provenance"]["e_above_hull_0k_mev"] == "MP_DFT"
    assert let_in["hull_check"]["repaired_hull_mev"] == 0.0
    out = _dossier(80.0, _Fake(60.0), tmp_path)
    assert out["status"] == "REJECTED" and out["primary_failure_mode"] == "HULL_INSTABILITY"


def test_ranking_and_parking_use_the_database_value():
    """BiOI: 44 meV in the database, 0 repaired, both on its row. Only the sourced list (rule R7a) unparks, not the repair."""
    summary = json.loads((ROOT / "outputs" / "live_mp_discovery_summary.json").read_text(encoding="utf-8"))
    row = next(r for r in summary["ranked_shortlist"]["not_excluded"] if r["candidate_id"] == "mp-22987")
    assert (row["e_above_hull_mev"], row["repaired_hull_mev"]) == (pytest.approx(44.09, abs=0.01), 0.0)
    cards = {c["candidate_id"]: c["queue_class"] for c in fe.build_scorecards(summary)}
    below = [r["candidate_id"] for r in summary["hull_check"]["below_parking_line_only_when_repaired"]]
    excluded = {r["candidate_id"] for r in summary["ranked_shortlist"]["excluded_by_known_gap"]}
    listed = set(fe.made_and_stable())
    assert "mp-22987" in below and "mp-22987" in listed
    assert {cards[i] for i in below if i not in excluded and i not in listed} == {"PARK"}


def test_iron_compared_across_two_kinds_of_calculation_is_marked():
    hull = hr.RepairedHull(hr.load_energy_records())
    ids = {r["formula"]: i for i, r in sorted(hull.records.items(), key=lambda x: -x[1]["stored_hull_mev"])}
    assert hull.evaluate(ids["CaFeSO"])["mixes_gga_and_gga_u"] == ["Fe"]
    assert hull.evaluate(ids["BiBrO"])["mixes_gga_and_gga_u"] == []
