# Ba2SnSe4 (mp-1192595): what is known, 2026-12-23

The best lead of the screen. Nothing here shows that it works in a solar cell.

| Property | Value | Basis |
|---|---|---|
| Optical gap | 1.90 eV, diffuse reflectance at room temperature | LITERATURE: doi 10.1039/c5dt03215f, full text read on 2026-12-24. See "What the original paper shows" |
| Conflicting value | 1.79 eV | An abstract (doi 10.1021/acs.cgd.3c00575) that does not say whether it is measured, calculated or quoted |
| Our gap estimate | 1.98 +/- 0.42 eV | HEURISTIC, from the PBE gap of 1.26 eV; this compound is also in the fit |
| Published hybrid gap, no spin-orbit | 2.01 eV | `data/published_hybrid_gaps.json` |
| Gap type | Direct, at gamma, on a 4 x 4 x 4 mesh | COMPUTED_HERE, PBEsol |
| Electron mass | 0.26 to 0.28 | COMPUTED_HERE, PBEsol |
| Hole mass | 0.63 to 0.82, strongly direction-dependent (0.3 to 2.1) | COMPUTED_HERE, PBEsol |
| Stability | On the hull; 15.5 meV per atom better than its competitors | MP_DFT, Ba-Sn-Se entries of database version 2026.09.28 |
| Hybrid gap, no spin-orbit | 1.98 eV on the database geometry, 1.85 eV after relaxing the atoms | COMPUTED_HERE, `CP2K_RUN_KIT.md`. That method failed its general accuracy test (0.39 eV error); for this compound it agrees with the measurement |
| Dielectric constants | 5.2 to 5.8 electronic, 13.5 to 15.6 static | COMPUTED_HERE, PBE, finite field |
| Native defects | See below | COMPUTED_HERE, PBE, levels partly with the hybrid |
| Air stability | Crystals "stable in air for several weeks" | LITERATURE, same paper; no test in damp heat or light |
| Mobility, lifetime, films | Unknown | Nothing found in the literature; not calculated |

## What the original paper shows

Source: doi 10.1039/c5dt03215f, the first report of the compound. Curve values were read from its figure 5 by eye and pixel, so allow about 0.02 eV.

- **The gap.** The authors draw a tangent to the absorption edge and read 1.90 eV where it meets the baseline. Our reading of the curve gives 1.90 the same way. For a direct gap the usual fit, (absorption x energy) squared, gives **1.98 eV**. The compound is calculated to be direct, so the true gap may lie 0.08 eV higher, just above the top window (1.75 to 1.95 eV). The screen keeps 1.90 +/- 0.10 eV.
- **A warning sign.** The curve does not drop to zero below the edge. Absorption starts near 1.5 eV; at 1.80 eV it is 14% and at 1.90 eV 20% of its value at 2.45 eV. Mg2GeSe4, measured the same way in the same figure, has 3% and 5%. The paper does not comment on this. Defects or a second phase could cause it, and both would cost voltage in a solar cell. A check of the possible causes is below ("What could absorb below the gap").
- **Synthesis is not simple.** Heating BaSe, Sn and Se in the 2:1:2 ratio at 900 C gave Ba7Sn3Se13 instead. A bismuth flux failed too. Crystals came only from a zinc flux (yield about 60%) or a cadmium flux (about 20%). No zinc or cadmium was detected in the crystals by EDS, which does not see traces.
- The paper has no transport, lifetime, film or device data.

## What could absorb below the gap

Checked on 2026-12-24 from stored calculations and published values. **Result: no single cause we could test explains it.** Selenium vacancies may contribute to the upper part. Nothing tested explains why absorption starts as low as 1.5 eV, 0.4 to 0.5 eV below the gap.

**Shape.** Between 1.55 and 1.75 eV the absorption grows by a factor of e every 0.12 eV, and more slowly above that. The thermal edge of a good crystal is several times steeper. This points to defects, disorder or a second phase, not to the normal edge.

**Native defects.** How far below the gap of the perfect cell the first absorption of a neutral defect lies (COMPUTED_HERE, stored hybrid runs, `python scripts/ba2snse4_tail.py`):

| Defect | Below the gap (eV) | How common |
|---|---|---|
| Sn_Ba2 | -0.01 (none) | among the two most common |
| V_Se4 | 0.08 | among the two most common, of the order of 10^18 per cm3 |
| V_Se3 | 0.08 | rare |
| V_Se1, V_Se2 | 0.21, 0.23 | about 100 times rarer than V_Se4 |
| Se_Sn1, Se_i2, Sn_i1 | 0.26, 0.28, 0.33 | rarer still |

So tin on barium sites is not the cause, and the common vacancy starts only 0.1 eV below the gap. Broadening by lattice vibrations, which was not calculated, would extend this, but 0.4 eV is a lot. The numbers are orbital energy differences with fixed atoms in one cell size. They say where absorption can start, not how strong it is. Zinc from the flux was not calculated.

**Second phases.** Database gaps come from different methods and must not be compared directly: the database lists 1.75 eV for Ba2SnSe4 (a newer functional) and 1.41 eV for Ba7Sn3Se13 (PBE). With PBE for both the order is reversed:

| Phase | PBE gap (eV) | Against Ba2SnSe4 | Could it cause the tail? |
|---|---|---|---|
| Ba2SnSe4 | 1.26 | - | - |
| Ba7Sn3Se13, from the failed syntheses | 1.41 to 1.75 | larger | No, not by its gap |
| Ba2SnSe5 (P2_12_12_1) | 1.08 to 1.21 | 0.05 to 0.18 smaller | Only the upper part |
| Ba6Sn6Se13 | 1.11 to 1.16 | 0.10 to 0.15 smaller | Only the upper part |
| SnSe, SnSe2 | 0.61, 0.69 | much smaller | Unlikely: the curve is flat from 1.03 to 1.35 eV |
| BaZnSnSe4, possible with the zinc flux | - | 1.88 eV in a published table | No |

The ranges are different PBE runs of the same entry. The difference between PBE and real gaps varies from compound to compound, so these comparisons are good to a few tenths of an eV at best. The paper's sample was ground from hand-picked crystals whose X-ray pattern matched Ba2SnSe4; that does not exclude a few percent of another phase.

**What would settle it:** light transmission or photoluminescence of one crystal, or the same reflectance measurement on crystals grown without zinc. Until then the tail counts as a warning: whatever causes it could cost voltage.

## Carrier masses

Masses are in units of the free-electron mass, averaged over directions as for conductivity. The two numbers use steps of 0.04 and 0.08 per angstrom from gamma; the difference shows that the bands are not parabolic, above all the valence band. Run `python scripts/carrier_masses.py` to reproduce them from `data/ba2snse4_band_runs.zip`.

Limits: no spin-orbit coupling, which matters most for the holes of a selenide; the PBEsol gap (1.30 eV) is too small, which usually makes the electron mass too small; the geometry was not relaxed here. A low mass is necessary for good transport, not proof of it.

## Growth window

The range of selenium chemical potential in which the compound is stable, at 0 K, relative to solid selenium:

| Source | From (Ba6Sn6Se13 forms below) | To (Ba2SnSe5 forms above) |
|---|---|---|
| Our PBE energies | -0.28 eV | -0.20 eV |
| Database energies | -0.90 eV | -0.66 eV |

The two differ mainly because the database adds an empirical correction to selenides. Both say the same thing: the window is narrow, and selenium-rich growth, the usual way to avoid selenium vacancies, leads to Ba2SnSe5 instead.

## Native defects

Method: 112-atom cell, atoms relaxed with PBE, charge corrections with the calculated dielectric tensor (`CP2K_RUN_KIT.md`). Formation energies are the range over the corners of the growth window, at the Fermi level of the pure material at 900 K (an assumed growth temperature). `V` is a vacancy, `i` an interstitial, `Sn_Ba` tin on a barium site; the number tells inequivalent sites apart.

| Defect | Formation energy (eV) | Main charge | Levels above the valence band, PBE (eV) | Same, hybrid (eV) |
|---|---|---|---|---|
| Sn_Ba2 | 0.48 to 0.67 | 0 | 0/+2: -0.03 | 0/+2: -0.05 |
| V_Se4 | 0.58 to 0.66 | 0 | 0/+1: 0.01, 0/+2: 0.10, +1/+2: 0.18 | 0/+2: 0.50 |
| Sn_Ba1 | 0.61 to 0.81 | 0 | 0/+2: -0.09 | no result |
| V_Se1 | 0.93 to 1.01 | 0 | 0/+1: 0.16, 0/+2: 0.10, +1/+2: 0.04 | 0/+2: 0.41 |
| V_Se2 | 0.97 to 1.05 | 0 | 0/+1: 0.13 | no result |
| Se_Sn1 | 1.06 to 1.29 | 0 | -2/0: 1.12 | -2/0: 1.96 |
| V_Se3 | 1.18 to 1.26 | 0 | 0/+1: 0.05, 0/+2: 0.03, +1/+2: -0.00 | 0/+2: 0.38 |
| V_Ba2 | 1.21 to 1.24 | -2 | - | no result |
| Se_i2 | 1.23 to 1.31 | 0 | -2/0: 1.20 | no result |
| V_Ba1 | 1.30 to 1.33 | -2 | -2/-1: 0.26, -2/0: 0.19, -1/0: 0.12 | no result |
| Sn_i1 | 1.81 to 1.97 | 0 | 0/+2: 0.37, 0/+4: 0.07, +2/+4: -0.23 | 0/+2: 0.64 |
| Sn_i2 | 1.99 to 2.16 | +2 | +2/+4: -0.24 | no result |
| Ba_Sn1 | 2.30 to 2.49 | 0 | -2/0: 0.68 | no result |
| V_Sn1 | 2.31 to 2.48 | -2 | -4/-2: 1.05 | no result |
| Ba_i2 | 2.61 to 2.63 | +2 | - | no result |
| Ba_i1 | 3.22 to 3.24 | +2 | - | no result |

Some runs were cut off by the time limit: the neutral tin vacancy, the selenium interstitial Se_i1, V_Se2 (+2), V_Ba2 (0 and -1) and a few others. They are not in the table. Upper bounds for them are listed in `data/ba2snse4_defects.json`.

What this suggests:

- **Selenium vacancies form easily**, at 0.6 eV on the easiest of four sites. That is of the order of 10^18 per cm3 at 900 K. No growth condition inside the window raises it much.
- **They are electrically neutral in pure material.** Their charge level is 0.4 to 0.5 eV above the valence band in a gap of 1.85 eV with the hybrid, and about 0.1 eV with PBE. That is not the middle of the gap, where a defect does most harm, but with the hybrid it is not harmless either: the vacancy could trap holes.
- **Tin on barium sites is just as common** and probably also neutral. On the easier of the two sites (Sn_Ba2) its 0/+2 level lies just below the valence band edge, by 0.03 eV with PBE and 0.05 eV with the hybrid. On these numbers it does not charge to +2 at any Fermi level in the gap. That is not certain: both values are smaller than the error of the method. In a published benchmark of 23 other compounds, PBE levels this close to the valence band usually rose with a hybrid. Applied here, that spread gives about -0.12 to 0.40 eV for the two sites, so tin could also become positive when the Fermi level is near the valence band. The +1 state was cut off, and the other site (Sn_Ba1) has only the PBE result.
- **The pure material should be nearly insulating.** The charged defects (barium vacancies) cost 1.2 eV or more, so few carriers come from defects.
- **Strong p-type doping looks hard**, because selenium vacancies turn positive near the valence band and cancel added holes.

This is a reason to continue with the compound, not evidence that it works. Capture rates, which decide how harmful a level is, were not calculated.

### How far to trust it

- PBE makes the gap too small (1.07 eV after relaxation, measured 1.90 eV). Formation energies of neutral defects are typically good to a few tenths of an eV, which is a factor of 10 to 100 in concentration.
- Hybrid levels use PBE geometries and PBE alignment. They were calculated only for the defects shown.
- A 56-atom cell gives 1.13 eV (neutral) and 1.01 eV (+2) for V_Se1, against 1.21 and 1.01 eV in the 112-atom cell. So the cell size matters by less than 0.1 eV there.
- Potential alignment scatters by 0.02 to 0.15 eV for charged defects, and by 0.21 eV for the tin vacancy. This error counts once per unit of charge.
- One starting geometry per defect was tried. A lower-energy arrangement may have been missed.
- No spin-orbit coupling, no vibrations, no defect pairs.

Run `python scripts/ba2snse4_defects.py` to recompute everything from `data/ba2snse4_defect_runs.zip`.

An earlier version of this file said that one charge state needs about 60 hours. That was for a plane-wave code. CP2K needs 1 to 3 hours on the same free machines (decision D42).

## Next

1. Get the full text of doi 10.1021/acs.cgd.3c00575 (the 1.79 eV value).
2. Carrier capture rates of the selenium vacancy: they decide whether it limits the voltage.
3. The runs that were cut off.
4. A hybrid gap with spin-orbit coupling, which also corrects the masses.
