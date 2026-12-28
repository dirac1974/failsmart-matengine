"""Reported masses and defect levels flag only, absorption is not evaluated, unresolved contacts carry no weight,
and only controls in the experimental cell set the error bar (decisions D48 and D49)."""
import copy
import csv
import json
import zipfile
from pathlib import Path
from unittest import mock

import pytest

import failsmart_matengine.mp_live_discovery as mld
from failsmart_matengine import dft_slice, gap_model
from failsmart_matengine.ledger import ContrastiveFailureLedger

ROOT = Path(__file__).resolve().parents[1]
LIVE = "mp-1192595"  # Ba2SnSe4, measured gap 1.90 eV


def _load(name):
    return {r["mp_id"]: r for r in json.loads((ROOT / "data" / name).read_text(encoding="utf-8"))}


def _known():
    controls = _load("positive_controls_cache.json")
    ids = [r["mp_id"] for r in csv.DictReader((ROOT / "data" / "positive_controls.csv").open(encoding="utf-8"))]
    return {**{i: controls[i] for i in ids}, LIVE: _load("mp_live_candidates_cache.json")[LIVE]}


def _summary():
    return json.loads((ROOT / "outputs" / "live_mp_discovery_summary.json").read_text(encoding="utf-8"))


@pytest.fixture
def judge(tmp_path):
    priors, ledger = mld.load_negative_synthesis_priors(), ContrastiveFailureLedger(tmp_path / "l.db")

    def run(rec, depth=None, mass=None, provenance="COMPUTED_HERE", **changes):
        r = {**copy.deepcopy(rec), **changes}
        data = {}
        if depth is not None:
            data["deepest_defect_level_from_band_edge_ev"] = {"value": depth, "provenance": provenance}
        if mass is not None:
            data.update({k: {"value": mass, "provenance": provenance} for k in ("electron_eff_mass_m0", "hole_eff_mass_m0")})
        if data:
            r["carrier_data"] = data
        return mld.build_live_mp_candidate_dossier(r, priors, ledger)
    return run


# Masses, defect levels, absorption ------------------------------------------------------------

@pytest.mark.parametrize("provenance", ["COMPUTED_HERE", "LITERATURE"])
@pytest.mark.parametrize("fault, flag", [({"depth": 0.5}, "DEEP_DEFECT_REPORTED"), ({"mass": 2.0}, "HEAVY_CARRIER_MASS_REPORTED")])
def test_one_carrier_or_defect_number_flags_and_never_rejects(judge, provenance, fault, flag):
    with mock.patch.object(mld, "within_one_sigma", lambda *a: True):  # reach the later gates for every compound
        for cid, rec in _known().items():
            d = judge(rec, provenance=provenance, **fault)
            assert d["status"] == "PROMOTED", cid
            assert flag in d["screening_flags"], cid


def test_hull_or_measured_gap_alone_rejects_whatever_the_flags_say(judge):
    """Each rejection below rests on ONE gate. Defects and masses add flags, no weight."""
    rec, bad = _known()[LIVE], dict(depth=0.6, mass=2.5, provenance="LITERATURE")
    assert judge(rec)["status"] == "PROMOTED"
    for faults in ({}, bad):
        assert judge(rec, energy_above_hull_mev=200.0, **faults)["primary_failure_mode"] == "HULL_INSTABILITY"
        # CdTe's id carries a measured gap of 1.5 eV, in neither window.
        d = judge(rec, mp_id="mp-406", energy_above_hull_mev=0.0, **faults)
        assert d["primary_failure_mode"] == "BANDGAP_OUT_OF_WINDOW"
    assert {"DEEP_DEFECT_REPORTED", "HEAVY_CARRIER_MASS_REPORTED"} <= set(d["screening_flags"])


@pytest.mark.parametrize("gap", [0.2, 1.5, 6.0])
def test_a_gap_computed_here_flags_and_never_rejects(judge, monkeypatch, gap):
    """Decision D53. The same value from a measurement does reject."""
    from failsmart_matengine import gap_model

    rec = {**_known()[LIVE], "mp_id": "mp-0", "energy_above_hull_mev": 0.0}
    entry = {"best_gap_ev": gap, "sigma_ev": 0.05, "method": "test"}
    monkeypatch.setattr(gap_model, "dft_gap_table", lambda: {"mp-0": entry})
    d = judge(rec)
    assert d["electronics"]["gap_basis"] == "COMPUTED_HERE"
    assert d["status"] == "PROMOTED" and "LOW_WINDOW_PROBABILITY" in d["screening_flags"]
    monkeypatch.setattr(gap_model, "measured_gap_table", lambda: {"mp-0": {"gap_ev": gap, "doi": "x", "url": "", "formula": "Ba2SnSe4"}})
    assert judge(rec)["primary_failure_mode"] == "BANDGAP_OUT_OF_WINDOW"


def test_no_rejection_in_the_outputs_rests_on_a_gap_that_was_not_measured():
    rejected = [r for r in _summary()["all_mp_records"] if r.get("primary_failure_mode") == "BANDGAP_OUT_OF_WINDOW"]
    assert rejected and all(r["electronics"]["gap_basis"] == "LITERATURE" for r in rejected)


def test_x4_deep_and_heavy_with_good_gap_and_hull_is_kept_with_two_flags(judge):
    """Known gap of the rule, accepted because 'deep and heavy' would also reject Sb2Se3."""
    d = judge(_known()[LIVE], energy_above_hull_mev=0.0, depth=0.6, mass=2.5, provenance="LITERATURE")
    assert d["status"] == "PROMOTED" and d["primary_failure_mode"] is None
    assert {"DEEP_DEFECT_REPORTED", "HEAVY_CARRIER_MASS_REPORTED"} <= set(d["screening_flags"])


def test_absorption_is_not_evaluated():
    s = _summary()
    assert not any("LOW_MODELLED_ABSORPTION" in (r.get("screening_flags") or []) for r in s["all_mp_records"])
    cards = s["scorecards"]
    cards = cards.values() if isinstance(cards, dict) else cards
    assert all(c["effective"]["absorption"] == "T0_NOT_EVALUATED" for c in cards)


def test_silicon_alone_stands_beside_tandem_figures():
    from failsmart_matengine.kinetics_and_optics import silicon_alone_radiative_percent

    def walk(x):
        if isinstance(x, dict):
            if "silicon_alone_radiative_percent" in x:
                yield x["silicon_alone_radiative_percent"]
            for v in x.values():
                yield from walk(v)
        elif isinstance(x, list):
            for v in x:
                yield from walk(v)

    found = [v for v in walk(_summary()) if isinstance(v, float)]  # the provenance maps hold a tag here
    assert len(found) > 100
    assert found == pytest.approx([silicon_alone_radiative_percent()] * len(found), abs=0.01)


# Contacts -------------------------------------------------------------------------------------

def test_unresolved_contact_has_no_weight():
    def walk(x):
        if isinstance(x, dict):
            if "unresolved_contact_penalty_v" in x:
                yield x
            for v in x.values():
                yield from walk(v)
        elif isinstance(x, list):
            for v in x:
                yield from walk(v)

    raw = [r["unresolved_contact_penalty_v"] for r in walk(_summary())]
    assert any(isinstance(v, float) and v > 0.1 for v in raw), "BiInS3's loss must still be shown"
    text = json.dumps(_summary())
    assert "86.31" in text and "80.79" not in text


# Error bar of the kit -------------------------------------------------------------------------

def test_kit_labels_come_from_the_archived_inputs(tmp_path):
    with zipfile.ZipFile(ROOT / "data" / "dft_control_runs.zip") as z:
        z.extractall(tmp_path)
    data = json.loads((ROOT / "data" / "dft_results.json").read_text(encoding="utf-8"))
    for cid, entry in data["results"].items():
        files = sorted((tmp_path / cid).rglob("*.out"))
        assert (entry["structure_source"], entry["experimental_geometry"]) == dft_slice.structure_that_was_run(cid, files), cid
    assert [c for c in data["controls"] if data["results"][c]["experimental_geometry"] is False] == []


def test_only_experimental_cells_set_the_error_bar():
    data = json.loads((ROOT / "data" / "dft_results.json").read_text(encoding="utf-8"))
    counted = [c for c in data["controls"].values() if c["counted_in_sigma"]]
    assert data["sigma"]["n_controls"] == len(counted) == 12
    assert all(data["controls"][c]["counted_in_sigma"] for c in ("mp-4468", "mp-23041"))
    rmse = (sum(c["error_ev"] ** 2 for c in counted) / len(counted)) ** 0.5
    assert data["sigma"]["sigma_ev"] == pytest.approx(rmse, abs=1e-3) == pytest.approx(0.214, abs=1e-3)


def test_runs_in_the_database_cell_or_unfinished_are_still_refused(tmp_path):
    """The runs replaced on 2026-12-24 give a gap that must not count, and the unfinished one gives none."""
    with zipfile.ZipFile(ROOT / "data" / "dft_runs_not_counted.zip") as z:
        z.extractall(tmp_path)
    old = tmp_path / "database_cell"
    pairs = [(f, c) for c in ("mp-4468", "mp-23041") for f in sorted((old / c).rglob("*.out"))]
    unfinished = sorted((tmp_path / "unfinished_second_attempt").rglob("*.out"))
    got = dft_slice.collect([f for f, _ in pairs] + unfinished, tmp_path / "r.json",
                            [c for _, c in pairs] + ["mp-1079541"] * len(unfinished))
    assert got["sigma"]["n_controls"] == 0
    assert [round(got["results"][c]["best_gap_ev"], 2) for c in ("mp-4468", "mp-23041")] == [1.47, 2.05]
    assert not any(got["results"][c]["experimental_geometry"] for c in ("mp-4468", "mp-23041"))
    assert got["results"]["mp-1079541"]["usable_as_candidate_gap"] is False


# Mirror-image entries ---------------------------------------------------------------------------

def test_a_mirror_image_is_served_as_measured_but_counts_once_in_the_fit():
    served = gap_model.measured_gap_table()
    fitted = [r["mp_id"] for r in gap_model.load_benchmark()]
    for twin, original in gap_model.MIRROR_IMAGES.items():
        assert served[twin]["gap_ev"] == served[original]["gap_ev"]
        assert original in fitted and twin not in fitted
