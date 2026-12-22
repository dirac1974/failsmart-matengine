"""Physical facts the device and cost models must respect. No value here comes from a pipeline run."""

from __future__ import annotations

import json
import math
from pathlib import Path

import pytest
from pymatgen.analysis.ewald import EwaldSummation
from pymatgen.core import Lattice, Structure

from failsmart_matengine import device_model as dm
from failsmart_matengine.atomistic_and_tmm import makov_payne_first_order_ev
from failsmart_matengine.kinetics_and_optics import (
    compute_active_layer_cost_usd_m2,
    compute_antoine_vapor_pressure_pa,
)
from failsmart_matengine.physics_calculators import compute_anderson_debye_temperature
from failsmart_matengine.requirements_tea import (
    ROOFTOP_BOS_AREA_COST_USD_M2,
    TANDEM_DEFAULT_DEG_RATE,
    UTILITY_BOS_AREA_COST_USD_M2,
    compute_lcoe_breakeven_top_pce,
    compute_lcoe_cents_kwh,
    compute_optics_only_breakeven_top_pce,
)

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def summary():
    return json.loads((ROOT / "outputs" / "live_mp_discovery_summary.json").read_text(encoding="utf-8"))


# ---------------------------------------------------------------- cost model

def test_lcoe_equals_cost_over_discounted_energy_in_closed_form():
    power, module, area, noct, deg = 25.0, 40.0, 100.0, 0.92, 0.01
    annuity = (1 - 1.06**-25) / 0.06
    q = (1 - deg) / 1.06
    energy = 0.25 * 1800 * noct * (1 - q**25) / (1 - q) / 1.06
    cost = module + area + 0.22 * 250 + 2.5 * annuity
    assert compute_lcoe_cents_kwh(power, module, area, noct, deg) == pytest.approx(100 * cost / energy, rel=1e-12)


@pytest.mark.parametrize("case,area", [("utility", UTILITY_BOS_AREA_COST_USD_M2), ("rooftop", ROOFTOP_BOS_AREA_COST_USD_M2)])
def test_a_stack_at_break_even_costs_the_same_as_silicon(case, area):
    res = compute_lcoe_breakeven_top_pce(
        0.7, 20.0, case=case, filtered_si_equiv_power_mw_cm2=16.0, si_baseline_equiv_power_mw_cm2=26.0
    )
    stack = compute_lcoe_cents_kwh(res["breakeven_top_cell_pce_percent"] + 16.0, 62.0, area)
    assert stack == pytest.approx(res["baseline_si_lcoe_cents_kwh"], abs=2e-3)


def test_break_even_needs_both_silicon_powers_from_the_same_model():
    with pytest.raises(ValueError):
        compute_lcoe_breakeven_top_pce(0.8, filtered_si_equiv_power_mw_cm2=16.0)


def test_optics_only_break_even_is_the_silicon_power_lost():
    res = compute_optics_only_breakeven_top_pce(0.8, si_baseline_pce_percent=23.0, filtered_si_pce_percent=14.0)
    assert res["breakeven_top_cell_pce_percent"] == pytest.approx(9.0)
    assert res["provenance"]["filtered_si_bottom_pce_percent"] == "COMPUTED_HERE"
    assert compute_optics_only_breakeven_top_pce(0.8)["provenance"]["filtered_si_bottom_pce_percent"] == "ASSUMED"


def test_dossier_break_even_agrees_with_the_dossier_lcoe(summary):
    """The top cell beats silicon on cost exactly when it is above the reported break-even."""
    rows = summary["phase11b_realistic_commercialization_dossiers"]
    assert rows
    for r in rows:
        for case, area in (("utility", UTILITY_BOS_AREA_COST_USD_M2), ("rooftop", ROOFTOP_BOS_AREA_COST_USD_M2)):
            at_break_even = r[f"{case}_breakeven_top_pce_percent"] + r[
                "path2_filtered_si_bif20_equivalent_power_density_mw_cm2"
            ]
            lcoe = compute_lcoe_cents_kwh(at_break_even, r["path2_module_cost_usd_m2"], area)
            assert lcoe == pytest.approx(r[f"path0_{case}_lcoe_cents_kwh"], abs=4e-3), r["pair_id"]
        lost = r["path0_si_mono_pce_percent"] - r["filtered_si_mono_pce_percent"]
        assert r["optics_only_breakeven_top_pce_percent"] == pytest.approx(lost, abs=0.02)
        assert 0.0 < r["si_band_transmittance_fraction"] < 1.0


def test_lcoe_baseline_and_degradation_are_like_for_like(summary):
    rows = summary["real_world_lcoe_stress_test_stacks"]
    assert rows
    default = f"{TANDEM_DEFAULT_DEG_RATE * 100:.2f}"
    for r in rows:
        assert r["lcoe_comparison_basis"] == "RADIATIVE_CEILING_BOTH_SIDES"
        # Same diode model on both sides: silicon alone stays below its detailed-balance limit (about 33 %)
        assert 22.0 < r["si_alone_radiative_pce_percent"] < 33.5
        assert r["annual_degradation_rate_pct_yr"] == pytest.approx(TANDEM_DEFAULT_DEG_RATE * 100)
        for key, nominal in (
            ("lcoe_2layer_by_degradation_pct_yr", "lcoe_2layer_cents_kwh"),
            ("lcoe_3layer_4t_by_degradation_pct_yr", "lcoe_3layer_4t_cents_kwh"),
        ):
            sweep = r[key]
            assert sweep[default] == r[nominal]
            values = [sweep[k] for k in sorted(sweep, key=float)]
            assert len(values) == 3 and values == sorted(set(values)), "faster ageing must cost more"


def test_layer_cost_is_proportional_to_density():
    s = {"Bi": 2, "S": 3}
    assert compute_active_layer_cost_usd_m2(s, 1e5, 8.0) == pytest.approx(
        2 * compute_active_layer_cost_usd_m2(s, 1e5, 4.0), rel=1e-4
    )


def test_pipeline_cost_uses_each_structures_own_density(summary):
    records = summary["all_mp_records"]
    densities = set()
    for rec in records:
        if not rec.get("synthesis"):
            continue
        stoich = rec["candidate"]["stoichiometry"]
        density = Structure.from_str(rec["candidate"]["cif_content"], fmt="cif").density
        thickness = rec["optics"]["film_thickness_nm"]
        expected = compute_active_layer_cost_usd_m2(stoich, thickness, float(density))
        assert rec["synthesis"]["active_layer_cost_usd_m2"] == pytest.approx(expected, rel=2e-3, abs=2e-4)
        densities.add(round(float(density), 2))
    assert len(densities) > 10


# ---------------------------------------------------------------- cells and strings

def test_a_cell_whose_losses_exceed_its_voltage_is_dead():
    assert dm.thin_film_operating_point(10.0, 0.35, 0.75, 1e-9, 0.03, 3.2) == dm.DEAD_CELL


def test_operating_point_is_physical_and_monotonic_in_quality():
    last = 0.0
    for ere in (1e-9, 1e-7, 1e-4, 1e-2):
        jsc, voc, ff, vmp = dm.thin_film_operating_point(15.0, 1.5, 0.85, ere, 0.03, 2.0)
        assert 0.0 < vmp < voc < 1.5
        assert 0.0 < ff < 1.0
        assert jsc * voc * ff > last
        last = jsc * voc * ff


def test_dead_and_unbuildable_stacks_are_flagged_everywhere(summary):
    flags = {}
    for r in summary["phase10_bifacial_and_string_dossiers"]:
        flags[r["pair_id"]] = r["device_flags"]
        assert (dm.TOP_STRIP_INFEASIBLE in r["device_flags"]) == (
            r["n_cells_top_matched"] is not None and not r["strip_width_feasible"]
        )
        for cell, flag in (("top", dm.TOP_CELL_DEAD), ("bot", dm.BOTTOM_CELL_DEAD)):
            dead = r[f"{cell}_vmp_v"] == 0.0
            assert (flag in r["device_flags"]) == dead
            assert (r[f"n_cells_{cell}_matched"] is None) == dead
    for key in (
        "cross_layer_4t_tandem_pairs",
        "coherent_tmm_4t_stacks",
        "graded_arc_techno_economic_stacks",
        "real_world_lcoe_stress_test_stacks",
        "phase11b_realistic_commercialization_dossiers",
    ):
        assert summary[key]
        for r in summary[key]:
            assert set(flags[r["pair_id"]]) <= set(r["device_flags"]), (key, r["pair_id"])


def test_gap_sensitivity_uses_the_entrys_error_and_contains_the_nominal_result(summary):
    errors = {
        rec["candidate"]["candidate_id"]: rec["electronics"]["gap_error_bar_ev"]
        for rec in summary["all_mp_records"]
        if rec.get("electronics")
    }
    for r in summary["phase11b_realistic_commercialization_dossiers"]:
        assert r["gap_sens_top_shift_ev"] == pytest.approx(errors[r["top_mp_id"]], abs=1e-4)
        assert r["gap_sens_bottom_shift_ev"] == pytest.approx(errors[r["bottom_mp_id"]], abs=1e-4)
        assert r["gap_sens_2l_mono_low_percent"] <= r["ceiling_2l_mono_pce_percent"] <= r["gap_sens_2l_mono_high_percent"]


# ---------------------------------------------------------------- materials formulas

def test_image_charge_energy_matches_an_ewald_sum():
    length = 12.0
    cell = Structure(Lattice.cubic(length), ["Na+"], [[0, 0, 0]])
    ewald = EwaldSummation(cell).total_energy  # includes the neutralising background
    assert makov_payne_first_order_ev(1, 1.0, length) == pytest.approx(abs(ewald), rel=2e-3)
    assert makov_payne_first_order_ev(2, 10.0, length) == pytest.approx(0.4 * abs(ewald), rel=2e-3)


def test_indium_is_not_iodine():
    assert compute_antoine_vapor_pressure_pa({"In": 1, "Sb": 1, "S": 3}, 300.0) == compute_antoine_vapor_pressure_pa(
        {"Ga": 1, "Sb": 1, "S": 3}, 300.0
    )
    assert compute_antoine_vapor_pressure_pa({"Sb": 1, "S": 1, "I": 1}, 300.0) > compute_antoine_vapor_pressure_pa(
        {"Sb": 2, "S": 3}, 300.0
    )


def test_debye_temperature_does_not_depend_on_the_choice_of_cell():
    """The primitive and the conventional cell of one crystal are the same material."""
    fcc = Structure.from_spacegroup("Fm-3m", Lattice.cubic(5.64), ["Na", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.5]])
    values = []
    for s in (fcc, fcc.get_primitive_structure()):
        stoich = {el.symbol: int(n) for el, n in s.composition.items()}
        values.append(
            compute_anderson_debye_temperature(25.0, 15.0, s.lattice.abc, stoich, cell_volume_ang3=s.volume)
        )
    assert values[0] == pytest.approx(values[1], abs=0.11)
    assert math.isfinite(values[0])
