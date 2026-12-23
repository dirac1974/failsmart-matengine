# Ba2SnSe4 (mp-1192595): what is known, 2026-12-22

The best lead of the screen. Nothing here shows that it works in a solar cell.

| Property | Value | Basis |
|---|---|---|
| Optical gap | 1.90 eV, diffuse reflectance | LITERATURE: abstract (doi 10.1039/c5dt03215f) and a gap database. The full paper is paywalled and was not read |
| Conflicting value | 1.79 eV | An abstract (doi 10.1021/acs.cgd.3c00575) that does not say whether it is measured, calculated or quoted |
| Our gap estimate | 1.98 +/- 0.42 eV | HEURISTIC, from the PBE gap of 1.26 eV; this compound is also in the fit |
| Published hybrid gap, no spin-orbit | 2.01 eV | `data/published_hybrid_gaps.json` |
| Gap type | Direct, at gamma, on a 4 x 4 x 4 mesh | COMPUTED_HERE, PBEsol |
| Electron mass | 0.26 to 0.28 | COMPUTED_HERE, PBEsol |
| Hole mass | 0.63 to 0.82, strongly direction-dependent (0.3 to 2.1) | COMPUTED_HERE, PBEsol |
| Stability | On the hull; 15.5 meV per atom better than its competitors | MP_DFT, Ba-Sn-Se entries of database version 2026.09.28 |
| Defects, mobility, lifetime, films, air stability | Unknown | Nothing found in the literature; not calculated |

## Carrier masses

Masses are in units of the free-electron mass, averaged over directions as for conductivity. The two numbers use steps of 0.04 and 0.08 per angstrom from gamma; the difference shows that the bands are not parabolic, above all the valence band. Run `python scripts/carrier_masses.py` to reproduce them from `data/ba2snse4_band_runs.zip`.

Limits: no spin-orbit coupling, which matters most for the holes of a selenide; the PBEsol gap (1.30 eV) is too small, which usually makes the electron mass too small; the geometry was not relaxed here. A low mass is necessary for good transport, not proof of it.

## Growth window

From the same database entries at 0 K, relative to the pure elements:

- The selenium chemical potential must lie between -0.66 and -0.90 eV. With more selenium, Ba2SnSe5 forms; with less, Ba6Sn6Se13.
- So selenium-rich growth, the usual way to avoid selenium vacancies, leads to a different compound. That could make selenium vacancies hard to avoid. It is a reason to calculate them first, not a finding.

## Why the defects were not calculated

A 28-atom cell needs about 11 seconds per k-point and iteration on a free GitHub machine (18 minutes for the charge density). A 112-atom defect cell scales by about 64. With some 300 iterations to relax one defect in one charge state, that is about 60 hours, more memory than the 16 GB available, and jobs there stop after 6 hours at most. A useful set is about 10 defects in 2 or 3 charge states. It needs a workstation with a GPU, or a cluster.

## Next

1. Get the full papers (both DOIs above).
2. Selenium vacancy, tin-on-barium and barium-on-tin first, on suitable hardware.
3. A hybrid gap with spin-orbit coupling, which also corrects the masses.
