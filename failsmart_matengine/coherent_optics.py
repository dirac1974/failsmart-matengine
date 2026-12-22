"""Share of the incident light absorbed in one layer of a coherent multilayer stack.

The top-cell absorptance and the light transmitted to silicon must come from the same field
solution. Earlier code took the transmission from the transfer matrix and the absorption from a
separate double-pass Beer-Lambert factor; correcting one without the other either loses photons
or creates them (reflected + absorbed + transmitted reached about 1.2).

Admittance method: with tangential fields (E, H) at the rear interface set to (1, eta_substrate),
each layer maps the fields at its rear face to its front face. The net power crossing a plane is
Re(E * conj(H)); the drop across a layer is what the layer absorbs. For s-polarised light the
admittance is n*cos(theta), for p-polarised light n/cos(theta).
"""

from __future__ import annotations

from typing import List, Sequence

import numpy as np


def layer_absorptance(
    eta: Sequence[np.ndarray],
    phase: Sequence[np.ndarray],
    layer: int,
) -> np.ndarray:
    """Fraction of incident power absorbed in medium `layer`.

    eta: admittance of every medium, incident medium first, substrate last.
    phase: 2*pi*n*d*cos(theta)/wavelength of every medium (first and last entries unused).
    Exactly zero where the layer does not absorb (real phase), so rounding noise cannot leak
    into the thermal-emission integral, which weights low photon energies very strongly.
    """
    last = len(eta) - 1
    if not 0 < layer < last:
        raise ValueError("layer must be an interior layer of the stack")
    e = np.ones_like(eta[last], dtype=np.complex128)
    h = np.asarray(eta[last], dtype=np.complex128)
    drop = None
    for m in range(last - 1, 0, -1):
        cos_d, sin_d = np.cos(phase[m]), np.sin(phase[m])
        rear = np.real(e * np.conj(h))
        e, h = cos_d * e - 1j * sin_d / eta[m] * h, cos_d * h - 1j * sin_d * eta[m] * e
        if m == layer:
            drop = np.real(e * np.conj(h)) - rear
    incident = np.real(eta[0]) * np.abs(0.5 * (e + h / eta[0])) ** 2
    absorbing = np.imag(phase[layer]) > 0.0
    return np.where(absorbing, np.maximum(0.0, drop / incident), 0.0)


def normal_incidence_layer_absorptance(
    n_list: List[np.ndarray], d_list_nm: Sequence[float], wl_nm: np.ndarray, layer: int
) -> np.ndarray:
    """`layer_absorptance` for a stack at normal incidence."""
    phase = [2.0 * np.pi * n * d / wl_nm for n, d in zip(n_list, d_list_nm)]
    return layer_absorptance(n_list, phase, layer)
