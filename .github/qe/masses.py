"""Inputs for the carrier-mass run of one compound (scalar-relativistic PBEsol), and nothing else.

python .github/qe/masses.py ID OUT   writes scf.in, edges_mesh{0,1,2}.in and edges_gamma.in
Mesh jobs locate the band edges on the 4x4x4 mesh; the gamma job is a finite-difference stencil.
"""
import re
import sys
from pathlib import Path

import numpy as np
import spglib

from failsmart_matengine import dft_slice as d

entry, out = sys.argv[1], Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
s = d.standard_primitive(d.load_structure(entry))
base = d.pw_input(s, "pbesol_nosoc", "scf", (2, 2, 2))
nocc = d._electrons(s["sites"], "pbesol_sr") // 2
base = re.sub(r"nbnd = \d+", f"nbnd = {nocc + 4}", base)
(out / "scf.in").write_text(base)
lat = np.array(s["lattice"])
species = sorted({x[0] for x in s["sites"]})
cell = (lat, [x[1:] for x in s["sites"]], [species.index(x[0]) + 1 for x in s["sites"]])
mapping, grid = spglib.get_ir_reciprocal_mesh((4, 4, 4), cell, is_shift=(0, 0, 0))
mesh = [grid[i] / 4.0 for i in np.unique(mapping)]
# Stencil in Cartesian steps (1/angstrom, 2 pi included); E(k) = E(-k), so one sign is enough at gamma.
axes = [np.array(v, float) for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, -1, 0), (1, 0, -1), (0, 1, -1))]
gamma = [np.zeros(3)] + [lat @ (h * v) / (2 * np.pi) for h in (0.04, 0.08) for v in axes]


def nscf(name, kpts):
    t = base.replace("calculation = 'scf'", "calculation = 'nscf'")
    t = t.replace("&SYSTEM\n", "&SYSTEM\n  nosym = .true., noinv = .true.\n")
    t = t[: t.index("K_POINTS")] + f"K_POINTS crystal\n{len(kpts)}\n"
    t += "".join("  " + " ".join(f"{x:.12f}" for x in k) + " 1.0\n" for k in kpts)
    (out / f"{name}.in").write_text(t)


for j in range(3):
    nscf(f"edges_mesh{j}", mesh[j::3])
nscf("edges_gamma", gamma)
print(entry, s["formula"], len(s["sites"]), "atoms", nocc, "occupied bands", len(mesh), "mesh points", len(gamma), "stencil points")
