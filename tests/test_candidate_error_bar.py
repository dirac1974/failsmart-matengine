"""The rule for the candidates' error bar, fixed before the runs (decision D55)."""

import json
import math
import zipfile
from pathlib import Path

import pytest

from failsmart_matengine import candidate_error_bar as ceb
from failsmart_matengine import gap_model

ROOT = Path(__file__).resolve().parents[1]


def planned(n=24, cu=4, sb=3):
    return {f"c{i}": {"elements": ["S"] + (["Cu"] if i < cu else []) + (["Sb"] if cu <= i < cu + sb else [])} for i in range(n)}


def errors(names, size):
    return {i: size * (-1) ** k for k, i in enumerate(names)}


def test_a_small_error_gives_its_upper_limit():
    named = planned()
    got = ceb.judge(named, errors(named, 0.20))
    # 95 % limit for 24 values: chi-square(5 %, 24) = 13.848 (printed tables)
    assert got["own_error_trusted"] and got["bar_ev"] == pytest.approx(0.20 * math.sqrt(24 / 13.848), abs=1e-3)


@pytest.mark.parametrize("size,trusted", [(0.25, True), (0.2501, False)])
def test_the_limit_on_the_error_is_exact(size, trusted):
    named = planned()
    got = ceb.judge(named, errors(named, size))
    assert got["own_error_trusted"] is trusted and got["bar_ev"] >= (0.0 if trusted else 0.36)


@pytest.mark.parametrize("named,n_done,word", [
    (planned(), 20, "counted controls"), (planned(cu=2), 24, "copper"), (planned(sb=1), 24, "antimony"), (planned(n=29), 21, "gave no number"),
])
def test_too_little_evidence_keeps_the_published_error(named, n_done, word):
    got = ceb.judge(named, errors(list(named)[:n_done], 0.05))
    assert got["bar_ev"] == 0.36 and not got["own_error_trusted"] and word in " ".join(got["not_enough_evidence"])


def test_a_large_error_is_never_hidden_by_the_published_one():
    named = planned()
    assert ceb.judge(named, errors(named, 0.40))["bar_ev"] > 0.5


def test_a_compound_that_was_not_planned_is_refused():
    with pytest.raises(ValueError, match="fixed beforehand"):
        ceb.judge(planned(), {"extra": 0.0})


def test_the_fixed_list_can_meet_its_own_rule():
    named = json.loads(ceb.NAMED_JSON.read_text(encoding="utf-8"))["controls"]
    assert len(named) == 24 and all(c["measured_source"] and c["verification"] in ("CONFIRMED", "SECOND_HAND") for c in named.values())
    assert all(sorted({s[0] for s in c["structure"]["sites"]}) == c["elements"] for c in named.values())
    assert ceb.judge(named, errors(named, 0.1))["own_error_trusted"]


def test_runs_on_file_are_read_and_a_run_in_another_cell_is_not_counted(tmp_path):
    with zipfile.ZipFile(ROOT / "data" / "dft_runs_not_counted.zip") as z:
        z.extractall(tmp_path)
    base = tmp_path / "database_cell"
    folders = {i: [base / i / f"{i}_{lv}" for lv in ("hse_nosoc", "pbesol_soc")] for i in ("mp-4468", "mp-23041")}
    got = ceb.collect(folders, out=None)["results"]
    assert got["mp-4468"]["computed_gap_ev"] == pytest.approx(1.4686) and got["mp-23041"]["computed_gap_ev"] == pytest.approx(2.0503)
    for f in (base / "mp-4468").rglob("*.in"):  # the same run with a cell 1 % longer is not this control
        lines = f.read_text(encoding="utf-8").split("\n")
        k = lines.index("CELL_PARAMETERS angstrom") + 1
        lines[k] = "  ".join(str(float(x) * 1.01) for x in lines[k].split())
        f.write_text("\n".join(lines), encoding="utf-8")
    assert ceb.collect(folders, out=None)["results"]["mp-4468"]["counted"] is False


def test_only_runs_in_the_database_cell_get_this_error_bar(tmp_path, monkeypatch):
    run = {"best_gap_ev": 1.5, "usable_as_candidate_gap": True, "gap_level": "HYBRID_PLUS_SOC_SHIFT", "sigma_ev": 0.2}
    (tmp_path / "r.json").write_text(json.dumps({"sigma": {"n_controls": 12}, "results": {
        "candidate": {**run, "experimental_geometry": False}, "control": {**run, "experimental_geometry": True},
        "unknown": run}}), encoding="utf-8")
    monkeypatch.setattr(gap_model, "DFT_RESULTS_JSON", tmp_path / "r.json")
    monkeypatch.setattr(gap_model, "DATABASE_CELL_RESULTS_JSON", tmp_path / "bar.json")
    try:
        gap_model.clear_caches()
        assert {v["sigma_ev"] for v in gap_model.dft_gap_table().values()} == {0.2}
        (tmp_path / "bar.json").write_text(json.dumps({"bar_in_force_ev": 0.45}), encoding="utf-8")
        gap_model.clear_caches()
        assert {k: v["sigma_ev"] for k, v in gap_model.dft_gap_table().items()} == {"candidate": 0.45, "control": 0.2, "unknown": 0.45}
    finally:
        monkeypatch.undo()
        gap_model.clear_caches()


def test_committed_result_follows_from_the_archived_runs(tmp_path):
    with zipfile.ZipFile(ROOT / "data" / "database_cell_runs.zip") as z:
        z.extractall(tmp_path / "new")
    with zipfile.ZipFile(ROOT / "data" / "dft_runs_not_counted.zip") as z:
        z.extractall(tmp_path / "on_file")
    named = json.loads(ceb.NAMED_JSON.read_text(encoding="utf-8"))["controls"]
    bases = (tmp_path / "new", tmp_path / "on_file" / "database_cell")
    folders = {i: sorted(d for b in bases if (b / i).is_dir() for d in (b / i).iterdir()) for i in named}
    assert all(len(f) == 2 for f in folders.values())
    committed = json.loads(ceb.RESULTS_JSON.read_text(encoding="utf-8"))
    assert json.loads(json.dumps(ceb.collect(folders, out=None))) == committed
    judged = committed["judgement"]
    assert judged["without_number"] == ["mp-15221"] and judged["n_counted"] == 23 and not judged["own_error_trusted"]


def test_corrected_gaps_are_scored_beside_the_published_ones():
    listed = json.loads(ceb.NAMED_JSON.read_text(encoding="utf-8"))
    got = json.loads(ceb.RESULTS_JSON.read_text(encoding="utf-8"))
    values = listed["corrected_measured_gaps"]["values"]
    assert {i: listed["controls"][i]["measured_gap_ev"] for i in values} == {"mp-10695": 3.6, "mp-23041": 2.05}  # as published
    assert {i: v["gap_ev"] for i, v in values.items()} == {i: gap_model.measured_gap_table()[i]["gap_ev"] for i in values}
    errors = [r["computed_gap_ev"] - values.get(i, {"gap_ev": r["measured_gap_ev"]})["gap_ev"] for i, r in got["results"].items() if r["counted"]]
    better = got["judgement_with_corrected_gaps"]
    assert better["rmse_ev"] == pytest.approx(math.sqrt(sum(e * e for e in errors) / len(errors)), abs=1e-4)
    assert got["bar_in_force_ev"] == max(got["judgement"]["bar_ev"], better["bar_ev"])


def test_the_screen_uses_this_error_bar_for_its_calculated_candidates():
    bar = json.loads(ceb.RESULTS_JSON.read_text(encoding="utf-8"))["bar_in_force_ev"]
    records = json.loads((ROOT / "outputs" / "live_mp_discovery_summary.json").read_text(encoding="utf-8"))["all_mp_records"]
    used = {r["electronics"]["candidate_id"]: r["electronics"]["gap_error_bar_ev"] for r in records
            if (r.get("electronics") or {}).get("gap_basis") == "COMPUTED_HERE"}
    assert used == {"mp-29678": bar, "mp-1218912": bar}
