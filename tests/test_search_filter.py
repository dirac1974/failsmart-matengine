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
