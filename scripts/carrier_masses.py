"""Band edges and carrier masses of Ba2SnSe4 (mp-1192595) from the pw.x runs in data/ba2snse4_band_runs.zip.

Scalar-relativistic PBEsol, Materials Project geometry, no spin-orbit coupling. The inputs come from
.github/qe/masses.py on branch wip/dft (GitHub run 51108410654). Prints JSON; writes nothing.
"""
import json
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np

ZIP = Path(__file__).resolve().parent.parent / "data" / "ba2snse4_band_runs.zip"
HARTREE_EV, BOHR_ANG = 27.211386, 0.529177
HBAR2_OVER_M = 7.6199682  # eV angstrom^2
PARTS = ("edges_gamma", "edges_mesh0", "edges_mesh1", "edges_mesh2")


def read(archive, name):
    """k-points (1/angstrom), bands (eV) and the number of filled bands."""
    out = ET.fromstring(archive.read(name + ".xml")).find("output")
    bands = out.find("band_structure")
    alat = float(out.find("atomic_structure").get("alat")) * BOHR_ANG
    ks = bands.findall("ks_energies")
    k = np.array([[float(x) for x in e.find("k_point").text.split()] for e in ks]) * 2 * np.pi / alat
    ev = np.array([[float(x) for x in e.find("eigenvalues").text.split()] for e in ks]) * HARTREE_EV
    return k, ev, int(round(float(bands.find("nelec").text) / 2))


def masses(k, band, sign):
    """Principal masses from six finite differences around gamma, where E(k) = E(-k)."""
    rows = np.array([[x * x, y * y, z * z, 2 * x * y, 2 * x * z, 2 * y * z] for x, y, z in k[1:]]) / 2
    rise = (band[1:] - band[0]) * sign / HBAR2_OVER_M
    a = np.linalg.solve(rows[:6], rise[:6])
    inverse = np.linalg.eigvalsh([[a[0], a[3], a[4]], [a[3], a[1], a[5]], [a[4], a[5], a[2]]])
    return {"principal": [round(float(1 / w), 2) for w in inverse], "conductivity": round(float(3 / inverse.sum()), 2)}


def main():
    with zipfile.ZipFile(ZIP) as archive:
        parts = [read(archive, n) for n in PARTS]
    n = parts[0][2]
    k = np.vstack([p[0] for p in parts])
    vb, cb = (np.concatenate([p[1][:, b] for p in parts]) for b in (n - 1, n))
    gk, gb, _ = parts[0]
    result = {
        "gap_pbesol_no_soc_ev": round(float(cb.min() - vb.max()), 3),
        "k_points": len(k),
        "valence_maximum_at_gamma": bool(np.allclose(k[vb.argmax()], 0)),
        "conduction_minimum_at_gamma": bool(np.allclose(k[cb.argmin()], 0)),
    }
    for step, rows in ((0.04, range(1, 10)), (0.08, range(10, 19))):
        pick = [0, *rows]
        result[f"step_{step}_per_angstrom"] = {
            "hole": masses(gk[pick], gb[pick, n - 1], -1), "electron": masses(gk[pick], gb[pick, n], 1)}
    return result


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
