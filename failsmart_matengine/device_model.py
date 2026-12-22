"""Loss model of a real (non-radiative) cell, and the flags a stack can carry.

One copy of each formula. The primary code and `independent_verifier.py` both call these functions,
so agreement between the two says nothing about them; `tests/test_device_and_cost_physics.py` tests
their physical behaviour instead. All maturity parameters passed in are ASSUMED.
"""

from __future__ import annotations

import math
from typing import Optional, Tuple

V_TH_300K = 0.02585199

TOP_CELL_DEAD = "TOP_CELL_NO_VOLTAGE_AT_SELECTED_MATURITY"
BOTTOM_CELL_DEAD = "BOTTOM_CELL_NO_VOLTAGE_AT_SELECTED_MATURITY"
TOP_STRIP_INFEASIBLE = "TOP_STRIP_RESISTIVE_LOSS_INFEASIBLE"

DEAD_CELL = (0.0, 0.0, 0.0, 0.0)


def _derated_fill_factor(
    v_norm: float, jsc_ma_cm2: float, voc_v: float, rs_ohm_cm2: float, rsh_ohm_cm2: float, floor: float
) -> float:
    """Green's fill factor with series and shunt resistance."""
    ff0 = (v_norm - math.log(v_norm + 0.72)) / (v_norm + 1.0)
    rs_norm = rs_ohm_cm2 * (jsc_ma_cm2 / 1000.0) / voc_v
    rsh_norm = rsh_ohm_cm2 * (jsc_ma_cm2 / 1000.0) / voc_v
    return (
        ff0
        * max(floor, 1.0 - 1.1 * rs_norm)
        * max(floor, 1.0 - ((v_norm + 0.70) * ff0) / max(1e-9, v_norm * rsh_norm))
    )


def thin_film_operating_point(
    jsc_rad: float,
    voc_rad: float,
    collection: float,
    ere: float,
    voltage_penalty_v: float,
    rs_ohm_cm2: float,
    ff_cap: Optional[float] = None,
) -> Tuple[float, float, float, float]:
    """(Jsc mA/cm2, Voc V, FF, Vmp V) from the radiative Jsc and Voc.

    Voc falls by kT/q * ln(1/ERE) plus the fixed penalty. When the losses use up the whole voltage
    the cell delivers no power and every value is zero. There is no minimum voltage.
    """
    if jsc_rad <= 1e-9:
        return DEAD_CELL
    jsc = jsc_rad * collection
    voc = voc_rad + V_TH_300K * math.log(max(1e-9, collection)) + V_TH_300K * math.log(ere) - voltage_penalty_v
    if voc <= 0.0:
        return DEAD_CELL
    v_norm = voc / V_TH_300K
    vmp = voc - V_TH_300K * math.log(v_norm + 0.72) - rs_ohm_cm2 * (jsc / 1000.0)
    if vmp <= 0.0:
        return DEAD_CELL
    ff = _derated_fill_factor(v_norm, jsc, voc, rs_ohm_cm2, 1200.0, 0.35)
    if ff_cap is not None:
        ff = min(ff, float(ff_cap))
    return jsc, voc, ff, vmp


def silicon_operating_point(jsc_rad: float, voc_rad: float) -> Tuple[float, float, float]:
    """(Jsc, Voc, FF) of a commodity silicon cell: 95.5 % collection and resistive losses (ASSUMED)."""
    if jsc_rad <= 1e-9:
        return 0.0, 0.0, 0.0
    jsc = 0.955 * jsc_rad
    voc = voc_rad + V_TH_300K * math.log(0.955)
    return jsc, voc, _derated_fill_factor(voc / V_TH_300K, jsc, voc, 0.55, 3500.0, 0.50)
