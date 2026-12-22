"""The coherent top-cell optics must neither create nor lose photons.

Three formulations are compared: the admittance method (primary code), travelling-wave
amplitudes (verifier), and a direct depth integral of the local absorption (this file only).
"""

from __future__ import annotations

import numpy as np
import pytest

from failsmart_matengine import atomistic_and_tmm as att
from failsmart_matengine import independent_verifier as iv
from failsmart_matengine.coherent_optics import layer_absorptance, normal_incidence_layer_absorptance
from failsmart_matengine.kinetics_and_optics import _AM15G_E_EV as E_EV
from failsmart_matengine.kinetics_and_optics import _AM15G_WL_NM as WL


def _stack(k: float = 0.35):
    wl = np.array([400.0, 550.0, 700.0])
    one = np.ones_like(wl, dtype=complex)
    n = [one, 1.38 * one, (1.9 + 0.01j) * one, (2.9 + 1j * k) * one, (1.72 + 0.002j) * one, 1.52 * one]
    return wl, n, [0.0, 98.0, 105.0, 260.0, 85.0, 0.0]


def _depth_integral(wl, n, d, layer):
    """Integral over depth of (4 pi n k / wavelength) |E|^2 / n_incident, by fine Simpson quadrature."""
    from scipy.integrate import simpson

    fwd, bwd = np.ones_like(n[-1]), np.zeros_like(n[-1])
    out = None
    for m in range(len(n) - 2, -1, -1):
        r, t = (n[m] - n[m + 1]) / (n[m] + n[m + 1]), 2 * n[m] / (n[m] + n[m + 1])
        fwd, bwd = (fwd + r * bwd) / t, (r * fwd + bwd) / t
        if m == 0:
            break
        q = 2j * np.pi * n[m] / wl
        if m == layer:
            z = np.linspace(0.0, d[m], 4001)[:, None]  # distance back from the rear face
            field = fwd * np.exp(-q * z) + bwd * np.exp(q * z)
            out = simpson(4 * np.pi * n[m].real * n[m].imag / wl * np.abs(field) ** 2, x=z[:, 0], axis=0)
        fwd, bwd = fwd * np.exp(-q * d[m]), bwd * np.exp(q * d[m])
    return out / (n[0].real * np.abs(fwd) ** 2)


def test_three_formulations_of_layer_absorption_agree():
    wl, n, d = _stack()
    a = normal_incidence_layer_absorptance(n, d, wl, 3)
    assert a == pytest.approx(_depth_integral(wl, n, d, 3), abs=1e-7)
    assert a == pytest.approx(iv._absorbed_share_normal(n, d, wl, 3), abs=1e-10)
    assert np.all(a > 0.3)


def test_reflection_transmission_and_all_layer_absorption_sum_to_one():
    wl, n, d = _stack()
    r, t = att.compute_general_abeles_tmm_reflectance_transmittance(n, d, wl)
    total = r + t + sum(normal_incidence_layer_absorptance(n, d, wl, m) for m in range(1, 5))
    assert total == pytest.approx(np.ones(3), abs=1e-10)


def test_oblique_incidence_conserves_energy_for_both_polarisations():
    wl, n, d = _stack()
    cos = [np.sqrt(1 - (np.sin(np.radians(60.0)) / x) ** 2) for x in n]
    phase = [2 * np.pi * x * t * c / wl for x, t, c in zip(n, d, cos)]
    for eta in ([x * c for x, c in zip(n, cos)], [x / c for x, c in zip(n, cos)]):
        fwd, bwd = np.ones(3, complex), np.zeros(3, complex)
        for m in range(4, -1, -1):
            r, t = (eta[m] - eta[m + 1]) / (eta[m] + eta[m + 1]), 2 * eta[m] / (eta[m] + eta[m + 1])
            fwd, bwd = (fwd + r * bwd) / t, (r * fwd + bwd) / t
            if m:
                fwd, bwd = fwd * np.exp(-1j * phase[m]), bwd * np.exp(1j * phase[m])
        refl, trans = np.abs(bwd / fwd) ** 2, eta[-1].real / eta[0].real / np.abs(fwd) ** 2
        layers = sum(layer_absorptance(eta, phase, m) for m in range(1, 5))
        assert refl + trans + layers == pytest.approx(np.ones(3), abs=1e-10)


def test_a_transparent_layer_absorbs_exactly_nothing():
    wl, n, d = _stack(k=0.0)
    assert np.all(normal_incidence_layer_absorptance(n, d, wl, 3) == 0.0)


@pytest.mark.parametrize("gap", [1.65, 1.85, 2.10])
def test_pipeline_stacks_never_create_photons(gap):
    r, t, a, _ = att.compute_abeles_2x2_tmm_reflectance_transmittance(WL, E_EV, gap, gap + 0.01, 8.5, 260.0)
    assert np.max(r + t + a) <= 1.0 + 1e-9
    r, t, a, _ = att.compute_abeles_7medium_custom_tmm(WL, E_EV, gap, gap + 0.01, 8.5, 94.0, 48.0, 299.0)
    assert np.max(r + t + a) <= 1.0 + 1e-9
    # Well above the gap a 299 nm film absorbs most light, so the sum must also be close to 1.
    strong = (E_EV > gap + 0.3) & (E_EV < 3.0)
    assert np.min((r + t + a)[strong]) > 0.95
    r, t, a, _ = att.compute_abeles_7medium_oblique_sp_tmm(WL, E_EV, gap, gap + 0.01, 8.5, 260.0, 60.0)
    assert np.max(r + t + a) <= 1.0 + 1e-9
