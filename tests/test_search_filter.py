"""The query filter must drop oxo-anion salts and keep oxyhalides, oxychalcogenides and iron compounds."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from pymatgen.core import Lattice, Structure

from failsmart_matengine.mp_live_discovery import excluded_anion_chemistry, fetch_live_mp_semiconductors

CACHE = Path(__file__).resolve().parents[1] / "data" / "mp_live_candidates_cache.json"


def _bioi() -> Structure:
    # Matlockite-type BiOI, P4/nmm; approximate literature cell
    return Structure.from_spacegroup(
        "P4/nmm", Lattice.tetragonal(3.99, 9.15), ["Bi", "O", "I"],
        [[0.25, 0.25, 0.132], [0.75, 0.25, 0.0], [0.25, 0.25, 0.668]],
    )


def test_bismuth_oxyiodide_is_kept():
    # The old substring rule dropped it: Materials Project writes the formula BiIO, which contains "IO"
    assert excluded_anion_chemistry(_bioi()) is None


def test_iron_is_not_mistaken_for_fluorine():
    fe = Structure(Lattice.cubic(5.4), ["Fe", "S", "S"], [[0, 0, 0], [0.4, 0.4, 0.4], [0.6, 0.6, 0.6]])
    assert excluded_anion_chemistry(fe) is None
    assert "fluorine" in excluded_anion_chemistry(Structure(Lattice.cubic(4.6), ["Bi", "F"], [[0, 0, 0], [0.5, 0.5, 0.5]]))


@pytest.mark.parametrize("centre,bond", [("S", 1.48), ("Se", 1.70), ("I", 1.80), ("Cl", 1.45)])
def test_oxo_anions_are_dropped(centre, bond):
    s = Structure(Lattice.cubic(8.0), ["Bi", centre, "O"], [[0, 0, 0], [4, 4, 4], [4 + bond, 4, 4]], coords_are_cartesian=True)
    assert excluded_anion_chemistry(s).startswith("oxo-anion")


def test_every_cached_compound_passes_the_filter_and_is_screened():
    records = json.loads(CACHE.read_text(encoding="utf-8"))
    assert [r["mp_id"] for r in fetch_live_mp_semiconductors()] == [r["mp_id"] for r in records]
    for r in records:
        assert excluded_anion_chemistry(Structure.from_dict(r["structure_dict"])) is None, r["mp_id"]


def test_committed_ranking_test_matches_the_benchmark():
    """The README quotes this result, so it must belong to the current benchmark and gap model."""
    import runpy

    root = CACHE.parents[1]
    mod = runpy.run_path(str(root / "scripts" / "retrospective_ranking_test.py"))
    committed = json.loads(mod["OUT"].read_text(encoding="utf-8"))
    preds = mod["predictions"]()
    y = preds.pop("measured")
    assert committed["n_compounds"] == len(y)
    for name, pred in preds.items():
        got = mod["enrichment"](pred, y, 0.20)
        assert committed["enrichment"]["window 0.20 eV wide"][name]["value"] == pytest.approx(got, abs=0.006), name


@pytest.mark.parametrize("e_inf,e_tot,expected", [
    (8.0, 20.0, {"eps_inf": 8.0, "eps_static": 20.0}), (None, None, None), (204.0, 210.0, None), (9.0, 8.0, None),
])
def test_scalar_dielectric_values_are_read(e_inf, e_tot, expected):
    from types import SimpleNamespace

    from failsmart_matengine.mp_live_discovery import _dielectric_from_mp_doc

    assert _dielectric_from_mp_doc(SimpleNamespace(e_electronic=e_inf, e_total=e_tot)) == expected


def test_gap_is_taken_from_pbe_and_not_from_r2scan():
    """Materials Project served r2SCAN gaps for eight cached compounds until 2026-12-22 (Ba2SnSe4: 1.75, PBE 1.26 eV)."""
    from failsmart_matengine.mp_live_discovery import pick_semilocal_gap

    rows = [("a", "r2SCAN", "Structure Optimization", 1.755), ("b", "PBEsol", "Structure Optimization", 1.19),
            ("c", "GGA", "Structure Optimization", 1.260), ("d", "GGA", "Static", 1.263)]
    assert pick_semilocal_gap(rows) == (1.263, "GGA")
    assert pick_semilocal_gap(rows[:2]) == (1.19, "PBEsol")
    assert pick_semilocal_gap(rows[:1]) is None
    assert pick_semilocal_gap([("e", "GGA", "Static", None)]) is None


def test_cached_gaps_name_a_semilocal_functional():
    import json
    from pathlib import Path

    from failsmart_matengine.mp_live_discovery import SEMILOCAL_RUN_TYPES

    path = Path(__file__).resolve().parent.parent / "data" / "mp_live_candidates_cache.json"
    records = {r["mp_id"]: r for r in json.loads(path.read_text(encoding="utf-8"))}
    assert {r["dft_gap_functional"] for r in records.values()} <= set(SEMILOCAL_RUN_TYPES)
    assert records["mp-1192595"]["dft_pbe_band_gap_ev"] < 1.4
