"""CP2K run kit: charged-cell correction, inputs, and the committed defect results of Ba2SnSe4."""
import json
import sys
import zipfile
from pathlib import Path

import numpy as np
import pytest

from failsmart_matengine import cp2k_slice as c

ROOT = Path(__file__).resolve().parents[1]
ZIP = ROOT / "data" / "ba2snse4_defect_runs.zip"


@pytest.mark.parametrize("cell, eps, scale, expected", [
    (np.eye(3) * 10, np.eye(3), 10, 2.837297),                                                       # simple cubic
    (np.array([[0, 5, 5], [5, 0, 5], [5, 5, 0.0]]), np.eye(3) * 5, 50, 4.584862),                     # fcc, uniform medium
    (np.diag([3.0, 6, 9]) ** 0.5 * 10, np.diag([3.0, 6, 9]), 10 * 162**0.5, 2.837297),                # anisotropic, maps to cubic
])
def test_point_charge_reproduces_madelung_constants(cell, eps, scale, expected):
    assert -c.point_charge_potential(cell, eps, 1) * scale == pytest.approx(expected, abs=1e-5)


def test_lattice_correction_grows_with_the_square_of_the_charge():
    cell, eps = np.eye(3) * 25, np.eye(3) * 12
    one = c.lattice_correction(cell, eps, 1)
    assert one == pytest.approx(2.837297 / 2 / 12 / 25 * c.HA, rel=1e-5)
    assert c.lattice_correction(cell, eps, -2) == pytest.approx(4 * one)
    assert c.lattice_correction(cell, eps, 0) == 0.0


def test_potential_offset_finds_a_known_shift_and_removes_the_point_charge():
    cell, eps, q = np.eye(3) * 24.0, np.eye(3) * 10.0, 1
    n = 24
    pos = np.array([[x, y, z] for x in (3, 9, 15, 21) for y in (3, 9, 15, 21) for z in (3, 9, 15, 21)], float)
    grid = np.stack(np.meshgrid(*[np.arange(n)] * 3, indexing="ij"), -1).reshape(-1, 3) * 24.0 / n
    rng = np.random.default_rng(1)
    k = 2 * np.pi / 24 * rng.integers(1, 3, 3)
    base = 0.1 * np.cos(grid @ k)
    charge = np.zeros(len(grid))
    away = np.linalg.norm((grid + 12) % 24 - 12, axis=1) > 1e-6     # defect at the origin
    charge[away] = c.point_charge_potential(cell, eps, q, grid[away])
    shifted = base - charge + 0.02
    shift, spread = c.potential_offset((cell, pos, base.reshape(n, n, n)), (cell, pos, shifted.reshape(n, n, n)), [0, 0, 0], eps, q)
    assert shift == pytest.approx(0.02 * c.HA, abs=0.02) and spread < 0.02


def test_stability_range_of_a_compound_with_one_competitor():
    # AB3-like toy: host Ba1 Se1 at -4 eV against Ba1 Se2 at -5 eV; tin does not take part.
    v = c.stability_vertices(({"Ba": 1, "Se": 1}, -4.0), [("BaSe2", {"Ba": 1, "Se": 2}, -5.0)])
    se = {round(x["mu_ev"]["Se"], 6) for x in v}
    assert max(se) == pytest.approx(-1.0) and min(se) == pytest.approx(-4.0)


def test_undoped_material_with_equal_masses_has_its_fermi_level_at_midgap():
    r = c.neutral_fermi_level(lambda level: {}, {}, 1.0, 900.0, 0.5, 0.5)
    assert r["fermi_ev"] == pytest.approx(0.5, abs=1e-6) and r["holes"] == pytest.approx(r["electrons"])


def test_a_donor_raises_the_fermi_level():
    r = c.neutral_fermi_level(lambda level: {("D", 1): 0.2 + level}, {"D": 1e21}, 1.0, 900.0, 0.5, 0.5)
    assert r["fermi_ev"] > 0.5 and r["electrons"] == pytest.approx(r["holes"] + r["defects"][("D", 1)], rel=1e-6)


def test_module_writes_exactly_the_inputs_that_were_run(tmp_path):
    n = 0
    with zipfile.ZipFile(ZIP) as z:
        for name in z.namelist():
            case = name.split("/")[0]
            if not name.endswith(".inp") or case.endswith("_hse"):
                continue
            c.write_case(f"hyb:{case[:-4]}" if case.startswith("rx-") else case, tmp_path)
            for x in [case, case[:-4] + "_hse"] if case.startswith("rx-") else [case]:
                if f"{x}/{x}.inp" in z.namelist():
                    assert (tmp_path / f"{x}.inp").read_text() == z.read(f"{x}/{x}.inp").decode(), x
                    n += 1
    assert n >= 40


def _same(a, b, where=""):
    if isinstance(a, dict):
        assert isinstance(b, dict) and a.keys() == b.keys(), where
        for k in a:
            _same(a[k], b[k], f"{where}/{k}")
    elif isinstance(a, list):
        assert isinstance(b, list) and len(a) == len(b), where
        for i, (x, y) in enumerate(zip(a, b)):
            _same(x, y, f"{where}/{i}")
    elif isinstance(a, float) or isinstance(b, float):
        assert a == pytest.approx(b, rel=0.05 if "cm3" in where else 1e-6, abs=2e-3), where
    else:
        assert a == b, where


def test_committed_defect_table_follows_from_the_outputs():
    sys.path.insert(0, str(ROOT / "scripts"))
    import ba2snse4_defects as b

    _same(b.analyse(), json.loads(c.DEFECTS_JSON.read_text(encoding="utf-8")))


def test_charge_correction_makes_two_cell_sizes_agree():
    size = json.loads(c.DEFECTS_JSON.read_text(encoding="utf-8"))["cell_size_test"]
    assert len(size) >= 2
    for r in size.values():
        assert r["small_cell_ev"] == pytest.approx(r["large_cell_ev"], abs=0.1)


def test_committed_hybrid_gaps_follow_from_the_outputs():
    sys.path.insert(0, str(ROOT / "scripts"))
    import cp2k_hybrid_gaps as h

    _same(h.analyse(), json.loads(h.OUT.read_text(encoding="utf-8")))


@pytest.mark.parametrize("accepted, basis", [(False, "HEURISTIC"), (True, "COMPUTED_HERE")])
def test_hybrid_gaps_reach_the_screen_only_if_the_method_passed_its_test(tmp_path, monkeypatch, accepted, basis):
    from failsmart_matengine import gap_model

    path = tmp_path / "gaps.json"
    path.write_text(json.dumps({"test": {"accepted": accepted, "controls": 13, "rmse_ev": 0.3}, "gaps": {"mp-0": {"gap_ev": 1.5}}}), encoding="utf-8")
    monkeypatch.setattr(gap_model, "SUPERCELL_HYBRID_JSON", path)
    gap_model.clear_caches()
    try:
        r = gap_model.resolve_gap("mp-0", 0.9, {"Ba": 1, "Sn": 1, "S": 3})
        assert r["basis"] == basis
        assert not accepted or (r["gap_ev"], r["sigma_ev"]) == (1.5, 0.3)
    finally:
        gap_model.clear_caches()


def test_the_hybrid_method_is_judged_on_the_first_nine_controls_too():
    sys.path.insert(0, str(ROOT / "scripts"))
    import cp2k_hybrid_gaps as h

    r = json.loads(h.OUT.read_text(encoding="utf-8"))["test"]
    assert r["first_nine"]["controls"] == 9
    passed = r["controls"] == r["controls_planned"] and all(
        x["rmse_ev"] < min(h.LIMIT_EV, x["simple_estimate_rmse_ev"]) for x in (r, r["first_nine"]))
    assert r["accepted"] is passed
