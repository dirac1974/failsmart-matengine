# Known limitations of the device and cost models

Found in the physics review of 2026-12-22 and left in place. The numbers were measured on commit `3a50129` by
separate review scripts, except where a line says otherwise. The device models select nothing: they run on a few
example pairs after the screen.

| Area | Limitation | Size of the effect |
|---|---|---|
| Silicon cell | Absorption near the band edge is about four times too low: 203 per cm at 800 nm, against 850 per cm in Green 2008 (doi 10.1016/j.solmat.2008.06.009). There is no Auger recombination, so the open-circuit voltage is 0.805 V. An opened paper (par.nsf.gov/servlets/purl/10281907) describes measured values just over 0.760 V | The two errors partly cancel. Correcting both, with coherent top-cell absorption, moved the best three-layer stack from 43.05 % to 42.69 % and its bottom cell from 5.19 % to 4.41 % |
| Absorption of new compounds | Every compound gets the same absorption constants, so the modelled efficiency (SLME) depends only on the gap. The offset between direct and indirect gap is a placeholder of 0.01 or 0.04 eV | At 1.8 eV that choice alone gives 26.00 % or 24.82 % |
| Ion migration | The second migration heuristic never fails anything | Its minimum over 100 compounds is 0.871 eV against a limit of 0.65 eV. That includes four compounds the first heuristic puts at 0.49 to 0.52 eV |
| Water stability | The field called "Pourbaix" is a lookup by composition. It contains no pH and no potential | Four distinct values occur. Treat `AQUEOUS_LEACHING_HEURISTIC` as a reminder, not a result |
| Cost effectiveness ratio (CER) and capital intensity (MCIW) | CER is multiplied by the number of layers. MCIW divides by a power gain clamped to one millionth of a watt when the stack does not beat 22 % silicon | Plain silicon at zero added cost scores 2.0 and 3.0 instead of 1. MCIW returns 6.8 million USD per W at 20 % efficiency |
| Reflection over the day | The "hemispheric" average uses arbitrary weights and stops at 60 degrees | Reported 3.33 %. An isotropic average from 0 to 90 degrees gives 7.52 % |

## How to read the device results

- **LCOE in `real_world_lcoe_stress_test_stacks` and the Phase 10 dossiers is a radiative ceiling.** In the first,
  silicon alone uses the same optics and diode model. Neither is a forecast for a product.
- **Degradation is an assumption**, 0.50 % per year by default, with 1 % and 2 % reported beside it. Nothing in this
  project can predict it.
- **`device_flags` lists reasons a stack cannot be built as modelled.** The efficiencies and costs next to it do not
  include those losses. In the run committed with this file all 16 example stacks carry the strip flag.
- **A bottom cell with a few tens of millivolts still gets a string count** in the hundreds. Contact and interconnect
  losses between its cells are not modelled, and the fill-factor formula is not reliable at such low voltage.
- **The second code path (`independent_verifier.py`) tests optics and integration only.** The loss chain, LCOE,
  string matching and image-charge energy have one copy each, tested in `tests/test_device_and_cost_physics.py`.
  Material constants are the same on both sides, so agreement says nothing about them.

## Duplicates and doubtful entries in the queue

Found by the literature check of 2026-12-22 (`data/literature_checks.json`); not corrected in the ranking.

- mp-16988 and mp-17322 are mirror images of one Cu2SrSnS4 structure and are counted twice.
- mp-1208730 (Sr3Sn2S7) is a predicted structure; a 2026 synthesis found another one.
- The Cu3SbS3 entry is the form stable below -9 C. The measured 1.7 eV belongs to the room-temperature form.
- BiSI is used at 1.67 eV, from a film that was 87% BiSI. A phase-pure film gave 1.57 eV.

## Absorption strength is not evaluated

Every compound gets the same absorption constants, so the modelled efficiency only repeats the gap. The flag `LOW_MODELLED_ABSORPTION` was removed: it fired on 10 of 11 proven absorbers, and on 9 of 11 even for a perfect absorber.

## Carrier masses and defect levels flag, they never reject

This also holds for values computed here or published. The limits, 0.80 m0 and 0.15 eV, are finer than the errors of the methods (semi-local defect levels are off by 0.27 to 0.58 eV against hybrid ones), and working absorbers exceed them. The composition-rule flags carry no information about the real mass or level. What would justify a rejection is a loss calculated from a defect's level, concentration and capture rate, against a limit the owner sets.

## The phonon check is weak evidence and is not part of the ranking

A machine-learned potential flags 6 of 58 known phases and 8 of 47 theoretical ones as dynamically unstable (Fisher p = 0.39), so it does not tell them apart. It caught the known distortion of BaTiS3 and missed the ferroelectric one of SbSI. It fails for AgBiS2, a known compound. Results are in `data/phonon_candidates.json`. Of the entries that have no literature check, treat a flag as a reason to look, not to drop.

## Missing dielectric data

Materials Project has usable dielectric constants for only 54 of the 228 compounds; the rest use an uncalibrated estimate. The gap estimate is not affected: its dielectric term is fitted to zero.

## The database query rejects on a raw PBE gap

The cache, refreshed on 2026-12-22, holds only compounds with a PBE gap between 0.02 and 2.50 eV and a database hull distance up to 50 meV per atom. That hull column is too high for many compounds with two anions, so the cache lacks compounds such as BiBrO; the repaired rule (`HULL_RULE.md`) reaches them only at the next refresh. PBE gaps are far too small, so entries that PBE calls metallic are lost before the screen sees them, mostly for the bottom cell: Cu2ZnSnSe4 (PBE 0.00 eV, measured 1.00 eV) is one. This conflicts with rule R10.

The record builder also drops 18 entries that pass the query because it finds no simple oxidation states for them, among them Ba2SnSe5, BaBiSe3 and Ba3Sb2Se7 (selenium-selenium bonds).

The new iron compounds are magnetic. The gap benchmark contains only two iron compounds, so the error of their estimated gaps is poorly known.

## Benchmark values that differ slightly from their quote

Cu2ZnSnS4, CdTe, Sn2SbS2I3, AgInS2, CdSe and ZnTe hold values within 0.05 eV of the quoted value or inside a quoted range, not the exact quoted number.

## The queue favours cheap calculations

See the ranking test in the README. The first ten entries are no likelier than average to be in the window.

## Blind test of the gap estimate, 2026-12-22

The estimates were made with the model as it stood before the refresh; the measurements were looked up afterwards.

| Compound | PBE (eV) | Estimate (eV) | Measured (eV) | Error (eV) |
|---|---|---|---|---|
| Bi4O5I2 | 2.24 | 2.36 | 2.39 | -0.03 |
| Bi3O4Cl (form likely, not stated) | 2.31 | 2.63 | 2.67 | -0.04 |
| Bi3O4Br (form likely, not stated) | 2.32 | 2.56 | 2.38 | +0.18 |
| Ba3FeS4Br | 0.50 | 1.56 | 1.71 | -0.15 |
| Ba2FeBiS5 | 0.63 | 1.52 | 1.28 | +0.24 |
| Ba2FeSbS5 (1.34 eV also reported) | 0.53 | 1.60 | 0.95 | +0.65 |
| BaZnOS | 2.24 | 3.37 | 3.9 | -0.53 |
| Ba3Sn2S7 | 2.19 | 3.22 | 2.3 | +0.92 |
| Ca2SnS4 (form inferred) | 2.30 | 3.35 | 2.32 | +1.03 |

RMSE 0.55 eV, against 0.43 eV quoted at the time. The estimate is good for bismuth oxyhalides and far too high for two tin(IV) sulfides, whose measured gaps lie close to the PBE value. Ba2SnSe4 does not share this (estimate 1.98, measured 1.90 eV). The estimates for other tin(IV) sulfides, such as SrSnS3 (1.86 eV) and BaSnS3 (1.88 eV), may therefore be too high. A faster hybrid calculation on 2026-12-23 gave 1.60 and 1.59 eV for these two, but that method missed its accuracy limit and is not used (decision D45, `CP2K_RUN_KIT.md`). It also gave 3.18 eV for Ba3Sn2S7, so the measured 2.3 eV needs a check in the full paper.

Five of the nine then joined the fit, and a gap-source error was fixed (decision D39), so the error bar quoted since (0.42 eV, then 0.43 eV) is not a blind result.

## Second comparison, 2026-12-28: the ranking is no longer shown to work

Published gaps of six more compounds were matched to their crystal phase. The estimates below were made before these compounds joined the fit. Their literature values were partly known to the project, so this is a held-out test, not a blind one.

| Compound | PBE (eV) | Estimate (eV) | Measured (eV) | Error (eV) |
|---|---|---|---|---|
| Bi3O4Cl | 2.31 | 2.63 | 2.85 | -0.22 |
| BaCu2SnSe4 | 0.45 | 1.22 | 1.72 | -0.50 |
| Cu2SrSnS4 | 0.40 | 1.47 | 2.01 | -0.54 |
| BaCu2SnS4 | 0.38 | 1.45 | 1.96 | -0.51 |
| BiSCl | 1.96 | 2.38 | 1.81 | +0.57 |
| Ba2FeSbS5 | 0.53 | 1.61 | 0.95 | +0.66 |

RMSE 0.52 eV, close to the 0.55 eV of the first test and above the quoted error bar. All three copper tin compounds come out about 0.5 eV too low.

With these compounds in the ranking test (60 instead of 54), the calibrated ranking is not shown to beat random order (README). **Do not read the order of estimated gaps as evidence.** A measured gap decides; the estimate only helps to see what is plainly out of range.
