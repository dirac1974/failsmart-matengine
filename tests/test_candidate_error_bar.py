"""The rule for the candidates' error bar, fixed before the runs (decision D55)."""

import json
import math
import zipfile
from pathlib import Path

import pytest

from failsmart_matengine import candidate_error_bar as ceb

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
