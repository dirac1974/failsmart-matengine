"""The repaired hull: right values, no double counting, no silent guess, and a refresh check that can fail."""

from __future__ import annotations

import copy
import json
from pathlib import Path
from types import SimpleNamespace

import pytest
from pymatgen.core import Composition, Lattice, Structure
from pymatgen.entries.computed_entries import ComputedEntry, ConstantEnergyAdjustment

from failsmart_matengine import hull_repair as hr
from failsmart_matengine import mp_live_discovery as live

ROOT = Path(__file__).resolve().parents[1]
RECORDS = hr.load_energy_records()
BY_FORMULA = {}
for _r in sorted(RECORDS, key=lambda r: -r["stored_hull_mev"]):
    BY_FORMULA[_r["formula"]] = _r  # the lowest entry of each formula stays


def subset(*systems):
    """Records of the given element sets and everything inside them."""
    return [copy.deepcopy(r) for r in RECORDS if any(set(r["composition"]) <= set(s) for s in systems)]


def candidate(formula, stored=None):
    r = BY_FORMULA[formula]
    return {"mp_id": r["id"], "formula_pretty": formula, "energy_above_hull_mev": r["stored_hull_mev"] if stored is None else stored}


@pytest.fixture(autouse=True)
def adopted(monkeypatch):
    """The tests in this file describe the repair with full use; test_hull_beside_database.py covers the default."""
    monkeypatch.setattr(hr, "ADOPT_REPAIRED_HULL", True)


@pytest.fixture(scope="module")
def full():
    return hr.RepairedHull(RECORDS)


def test_correction_values_are_the_published_ones():
    import pymatgen
    from monty.serialization import loadfn

    found = [p for base in pymatgen.__path__ for p in Path(base).rglob("MP2020Compatibility.yaml")]
    assert found, "pymatgen no longer ships the MP2020 table"
    anion = loadfn(found[0])["Corrections"]["CompositionCorrections"]
    assert {el: anion[el] for el in hr.RESTORABLE} == hr.RESTORABLE


def test_second_code_gives_the_same_hulls(full):
    """pymatgen's phase diagram on the same corrected energies, for the candidates and the refresh list."""
    from pymatgen.analysis.phase_diagram import PDEntry, PhaseDiagram

    ids = {r["mp_id"] for r in live.fetch_live_mp_semiconductors()}
    ids |= {c["mp_id"] for c in json.loads(hr.DEFAULT_REFRESH_LIST.read_text(encoding="utf-8"))["compounds"]}
    entries, diagrams, compared = {}, {}, 0
    for r in RECORDS:
        energy = r["energy"] + sum(v for _, v in r["adjustments"]) + sum(hr.restored_corrections(r).values())
        entries[r["id"]] = PDEntry(Composition(r["composition"]), energy)
    for i in sorted(ids & set(entries)):
        system = frozenset(full.records[i]["composition"])
        if system not in diagrams:
            diagrams[system] = PhaseDiagram([entries[r["id"]] for r in RECORDS if set(r["composition"]) <= system])
        got = full.evaluate(i)
        assert got["status"] == hr.VERIFIED, i
        assert got["repaired_hull_mev"] == pytest.approx(1000 * diagrams[system].get_e_above_hull(entries[i]), abs=0.1), i
        compared += 1
    assert compared == len(ids) - 2  # two candidates have no PBE record


def test_without_repair_the_stored_pbe_hull_comes_back():
    hull = hr.RepairedHull(subset(["Bi", "Br", "O"], ["Ba", "Sn", "Se"], ["Al", "Cl", "O"]), table={})
    for i, r in hull.records.items():
        assert hull.evaluate(i)["repaired_hull_mev"] == pytest.approx(r["stored_hull_mev"], abs=1.0), r["formula"]


def test_a_correction_already_present_is_not_added_again():
    records = subset(["Bi", "Br", "O"], ["Bi", "Se", "I"], ["Al", "Cl", "O"])
    before = hr.RepairedHull(records)
    fixed = copy.deepcopy(records)
    n_added = 0
    for r in fixed:
        add = hr.restored_corrections(r)
        n_added += len(add)
        r["adjustments"] += [[f"MP2020 anion correction ({el})", v] for el, v in add.items()]
        r["stored_hull_mev"] = before.evaluate(r["id"])["repaired_hull_mev"]
    assert n_added > 0 and not any(hr.restored_corrections(r) for r in fixed)
    after = hr.RepairedHull(fixed)
    for i in before.records:
        a, b = before.evaluate(i), after.evaluate(i)
        assert b["status"] == hr.VERIFIED and b["restored_mev_per_atom"] == {}
        assert b["repaired_hull_mev"] == pytest.approx(a["repaired_hull_mev"], abs=0.1)


@pytest.mark.parametrize("formula,stored", [("BiBrO", 55.7), ("AlClO", 196.8)])
def test_compounds_lost_to_the_missing_correction_are_admitted(full, formula, stored):
    cand = candidate(formula)
    assert cand["energy_above_hull_mev"] == pytest.approx(stored, abs=0.1)
    got = hr.split_intake([cand], full)
    assert [r["energy_above_hull_mev"] for r in got["admitted"]] == [0.0]
    assert got["admitted"][0]["database_hull_mev"] == cand["energy_above_hull_mev"]


def test_a_verified_compound_above_the_limit_is_rejected(full):
    got = hr.split_intake([candidate("CaFeSO")], full)
    assert len(got["rejected"]) == 1 and got["rejected"][0]["energy_above_hull_mev"] > 90


def _without_competitor(records):
    return [r for r in records if r["formula"] != "BiBr3"]


def _without_element(records):
    return [r for r in records if r["formula"] != "Br2" and set(r["composition"]) != {"Br"}]


def _without_entry(records):
    return [r for r in records if r["formula"] != "BiBrO"]


def _odd_correction(records):
    next(r for r in records if r["formula"] == "Bi2O3")["adjustments"].append(["MP2030 anion correction (oxide)", -1.0])
    return records


@pytest.mark.parametrize("damage,word", [
    (_without_competitor, "competitor"), (_without_element, "elemental"), (_without_entry, "no PBE"), (_odd_correction, "unknown"),
])
def test_missing_records_are_never_a_silent_decision(damage, word):
    hull = hr.RepairedHull(damage(subset(["Bi", "Br", "O"])))
    held = hr.split_intake([candidate("BiBrO")], hull)
    assert not held["admitted"] and not held["rejected"]
    check = held["held"][0]["hull_check"]
    assert check["status"] == hr.NOT_VERIFIED and check["repaired_hull_mev"] is None and word in check["cause"]
    # Below the limit the database value is kept, and marked
    low = hr.split_intake([candidate("BiBrO", stored=10.0)], hull)["admitted"][0]
    assert low["energy_above_hull_mev"] == 10.0 and low["hull_check"]["status"] == hr.NOT_VERIFIED


def test_the_wide_query_limit_loses_nothing(full):
    """A repair lowers a PBE distance by at most the entry's own added correction."""
    assert hr.QUERY_LIMIT_MEV >= hr.HULL_LIMIT_MEV + 1000 * max(-v for v in hr.RESTORABLE.values())
    for f in ("BiBrO", "AlClO", "BiSeI", "SbSeI", "CuBiSeO"):
        c = full.evaluate(BY_FORMULA[f]["id"])
        assert c["repaired_hull_mev"] >= c["pbe_hull_mev"] + sum(c["restored_mev_per_atom"].values()) - 1e-6


def test_refresh_check_passes_on_the_committed_records(full):
    assert hr.refresh_check(full) == []


def test_refresh_check_notices_a_removed_correction():
    no_br = {k: v for k, v in hr.RESTORABLE.items() if k != "Br"}
    assert "BiBrO" in {c["formula"] for c in hr.refresh_check(hr.RepairedHull(RECORDS, table=no_br))}
    damaged = copy.deepcopy(RECORDS)
    r = next(r for r in damaged if r["id"] == BY_FORMULA["BiBrO"]["id"])
    r["adjustments"] = [a for a in r["adjustments"] if "oxide" not in a[0]]
    assert "BiBrO" in {c["formula"] for c in hr.refresh_check(hr.RepairedHull(damaged))}


def test_refresh_check_notices_a_deleted_competitor():
    gone = BY_FORMULA["Bi2O3"]["id"]
    assert hr.refresh_check(hr.RepairedHull([r for r in RECORDS if r["id"] != gone]))


def test_a_vanished_record_is_noticed_even_if_no_stored_hull_used_it():
    """BaBiIO2 lies on the repaired hull only; without it Ba3Bi2I2O5 falls from 101 to 49 meV unnoticed."""
    system = ["Ba", "Bi", "I", "O"]
    lost, victim = BY_FORMULA["BaBiIO2"]["id"], BY_FORMULA["Ba3Bi2I2O5"]["id"]
    kept = [r for r in subset(system) if r["id"] != lost]
    assert hr.RepairedHull(subset(system)).evaluate(victim)["repaired_hull_mev"] > 100
    blind = hr.RepairedHull(kept).evaluate(victim)
    assert blind["status"] == hr.VERIFIED and blind["repaired_hull_mev"] < 50  # the entry check alone is not enough
    assert [v["mp_id"] for v in hr.vanished_records(kept, RECORDS, [system])] == [lost]
    assert hr.vanished_records(subset(system), RECORDS, [system]) == []


def test_committed_summary_states_the_hull_check():
    summary = json.loads((ROOT / "outputs" / "live_mp_discovery_summary.json").read_text(encoding="utf-8"))
    block = summary["hull_check"]
    assert block["verified"] + len(block["not_verified"]) == len(summary["all_mp_records"])
    by_id = {r["candidate"]["candidate_id"]: r for r in summary["all_mp_records"]}
    for row in block["changed"]:
        check = by_id[row["candidate_id"]]["hull_check"]
        assert check["repaired_hull_mev"] == row["repaired_hull_mev"] != row["database_hull_mev"] == check["database_hull_mev"]
    for row in block["not_verified"]:
        assert by_id[row["candidate_id"]]["hull_check"]["cause"].startswith("not verified")


# ---- the live refresh, against a stand-in client that serves recorded energies ----

def _matlockite(halogen: str) -> Structure:
    return Structure(Lattice.tetragonal(3.92, 8.11), ["Bi", "Bi", "O", "O", halogen, halogen],
                     [[0, 0.5, 0.154], [0.5, 0, 0.846], [0, 0, 0], [0.5, 0.5, 0], [0, 0.5, 0.657], [0.5, 0, 0.343]])


def _thermo_doc(r):
    entry = ComputedEntry(Composition(r["composition"]), r["energy"],
                          energy_adjustments=[ConstantEnergyAdjustment(v, name=n) for n, v in r["adjustments"]],
                          parameters={"run_type": r["run_type"]}, data={"oxidation_states": r["oxidation_states"]})
    return SimpleNamespace(material_id=r["id"], formula_pretty=r["formula"], entries={r["run_type"]: entry},
                           energy_above_hull=r["stored_hull_mev"] / 1000.0)


class _Client:
    """Serves BiBrO (55.7 meV above the stored hull) and BiClO; records what was asked."""

    records = RECORDS

    def __init__(self, key):
        self.asked = _Client.asked = {}
        docs = []
        for f, x in (("BiBrO", "Br"), ("BiClO", "Cl")):
            r = BY_FORMULA[f]
            docs.append(SimpleNamespace(
                material_id=r["id"], formula_pretty=f, elements=list(r["composition"]), symmetry=None, nsites=6,
                energy_above_hull=r["stored_hull_mev"] / 1000.0, band_gap=2.2, is_gap_direct=False, theoretical=False,
                possible_species=[], structure=_matlockite(x), density=8.0, volume=125.0, origins=[]))

        def summary(elements, energy_above_hull, **_):
            self.asked["hull"] = energy_above_hull
            lo, hi = energy_above_hull
            return [d for d in docs if set(elements) <= set(d.elements) and lo <= d.energy_above_hull <= hi]

        def thermo(chemsys, thermo_types, fields):
            assert thermo_types == ["GGA_GGA+U"]
            wanted = set(chemsys)
            return [_thermo_doc(r) for r in self.records if "-".join(sorted(r["composition"])) in wanted]

        empty = SimpleNamespace(search=lambda **_: [])
        self.materials = SimpleNamespace(summary=SimpleNamespace(search=summary), thermo=SimpleNamespace(search=thermo),
                                         dielectric=empty, elasticity=empty)

    def get_database_version(self):
        return "stand-in"

    def __enter__(self):
        return self

    def __exit__(self, *_):
        return False


@pytest.fixture
def refresh(monkeypatch, tmp_path):
    import mp_api.client

    monkeypatch.setattr(mp_api.client, "MPRester", _Client)
    monkeypatch.setattr(live, "_get_mp_api_key", lambda: "stand-in, never sent")
    monkeypatch.setattr(live, "_semilocal_gaps", lambda mpr, docs: {str(d.material_id): (2.2, "GGA") for d in docs})
    monkeypatch.setattr(_Client, "records", RECORDS)
    return lambda **kw: live.fetch_live_mp_semiconductors(cache_path=tmp_path / "cache.json", refresh=True, **kw)


def test_live_refresh_keeps_a_compound_the_stored_hull_would_drop(refresh, tmp_path):
    got = {r["formula_pretty"]: r for r in refresh()}
    assert _Client.asked["hull"] == (0.0, 0.7)
    assert got["BiBrO"]["energy_above_hull_mev"] == pytest.approx(55.7, abs=0.1)  # the cache keeps the database value
    records = hr.load_energy_records(tmp_path / hr.ENERGY_FILE)
    repaired = hr.apply_repaired_hull(list(got.values()), hr.RepairedHull(records))
    assert {r["formula_pretty"]: r["energy_above_hull_mev"] for r in repaired} == {"BiBrO": 0.0, "BiClO": 0.0}
    assert json.loads((tmp_path / "cache_intake.json").read_text(encoding="utf-8"))["held_hull_not_verified"] == []


def test_a_refresh_keeps_the_records_it_did_not_ask_for(refresh, tmp_path):
    """The enthalpy checks use systems outside the screen; the refresh of 2026-12-24 first dropped 3,007 records."""
    refresh()
    assert hr.load_energy_records(tmp_path / hr.ENERGY_FILE) == RECORDS
    systems = [["Bi", "Br", "O"]]
    fetched = subset(*systems)[1:]  # one asked record is gone: it must not come back from the old file
    lost = subset(*systems)[0]["id"]
    merged = {r["id"] for r in hr.carry_over(fetched, RECORDS, systems)}
    assert merged == {r["id"] for r in RECORDS} - {lost}


def test_live_refresh_stops_when_the_check_fails_and_holds_what_it_cannot_verify(refresh, monkeypatch, tmp_path):
    monkeypatch.setattr(_Client, "records", [r for r in RECORDS if r["formula"] != "BiBr3"])
    with pytest.raises(RuntimeError, match="refresh check failed"):
        refresh()
    assert list(tmp_path.iterdir()) == []
    names = {r["formula_pretty"] for r in refresh(accept_hull_changes=True)}
    report = json.loads((tmp_path / "cache_intake.json").read_text(encoding="utf-8"))
    assert "BiBrO" not in names and [h["formula"] for h in report["held_hull_not_verified"]] == ["BiBrO"]
    assert {"BiBrO", "BiBr3"} <= {c["formula"] for c in report["refresh_changes"]}
