# Where the measured gaps of the controls come from

Written 2026-12-24. Of the 24 controls of the run in the database's cell, 14 had a measured gap that we knew only second-hand. This is the result of tracing them. **In force since 2026-12-28 (decision D61): 3.72 eV for ZnS and 1.90 eV for SbSI in `data/gap_benchmark.csv`.** "In use" below means before that date. The control list and its rule were published before the runs and are scored as published.

Verdicts, fixed before the search: CONFIRMED means an opened original source is within 0.10 eV; WRONG means opened originals agree on a value more than 0.10 eV away; CONFLICTING means originals differ by more than 0.2 eV.

| Compound | In use (eV) | Original measurements found, room temperature unless stated | Verdict |
|---|---|---|---|
| ZnS | 3.60 | 3.723, luminescence of films (10.1063/1.363937, abstract); 3.69 absorption edge and 3.77 band edge, cubic crystal (10.1021/acsomega.8b00260) | **WRONG, 3.72** |
| SbSI | 2.05 | 1.9, reflectance, crystals (PMC12658473); 1.86, reflectance, nanowires (10.3390/nano9040580); 1.91, luminescence, film (arXiv 2505.14208) | **WRONG, about 1.9** |
| Cu2ZnSnS4 | 1.50 | 1.48, transmission, crystals (10.1134/S106378261505005X); 1.61 to 1.71, crystals (10.1039/C6TA09817G) | CONFLICTING |
| BiSBr | 1.71 | 1.71, reflectance, powder (10.1038/srep32664); 1.91, films (10.1039/D3TA04491B, abstract); 1.99, luminescence, film (arXiv 2505.14208) | CONFLICTING |
| ZnSe | 2.70 | 2.637, transmission, crystal (NASA 20240016488) | CONFIRMED |
| AgInS2 | 1.87 | 1.868, photocurrent, film (Hong 2002, abstract) | CONFIRMED |
| PbS | 0.41 | 0.42, reflectance and transmission, films (10.1103/PhysRev.137.A667, abstract) | CONFIRMED |
| GeS | 1.60 | 1.54 and 1.55 along two axes, absorption, crystal (10.1088/0022-3719/21/13/021, abstract) | CONFIRMED |
| Sb2OS2 | 2.04 | 2.04, one measurement on a suspension (10.1088/2053-1583/adeabd) | CONFIRMED, weak |
| AgGaS2 | 2.65 | 2.61, film (Hong 1998, abstract) | CONFIRMED, films only |
| AgGaSe2 | 1.80 | about 1.8, absorption, crystal (10.1063/1.4803892, abstract) | CONFIRMED |
| CuBiSCl2 | 1.44 | about 1.44, absorption, temperature not given (10.1002/adfm.202112682, abstract) | CONFIRMED |
| OsSbS | 1.20 | none found | still second-hand |
| Rb2NbCuS4 | 2.64 | probable original: Rumpf 1997, Eur. J. Solid State Inorg. Chem. 34, 1187; not seen | still second-hand |

The ZnS and SbSI values were checked in the source text a second time. The other values were read once, most of the abstracts through the OpenAlex index.

- **ZnS is a close call.** One of the originals, the absorption edge at 3.69, is only 0.09 eV from the value in use. An absorption edge lies slightly below the gap, so 3.72 is the better number.
- **SbSI** changes its crystal structure near room temperature (about 291 K), and 2.05 comes from a film series that we could not open.
- **Cu2ZnSnS4** samples have copper and zinc partly mixed up; the calculation assumes perfect order. Order probably raises the gap, so 1.50 may be low for the calculated crystal.

## Effect

On the error bar in use (12 controls in the experimental cell): from 0.199 to **0.214 eV** with 3.72 for ZnS and 1.9 for SbSI. The error of ZnS grows from -0.29 to -0.41 eV and that of SbSI shrinks from -0.11 to +0.04.

## How this will be used

Fixed on 2026-12-24, while 18 of the 24 controls had no result yet (known: ZnS, ZnSe, PbS, SbSI and CuSbS2; Rb2NbCuS4 had failed):

1. The control set is scored with the published values. That result counts for the rule.
2. The same score with 3.72 for ZnS and 1.9 for SbSI is reported beside it. If the two lead to different error bars, the larger one is proposed.
3. Changing the two values in `data/gap_benchmark.csv` also changes the gap estimates of the whole screen. That is a separate decision for the owner.

**Result of 2026-12-25:** typical error 0.290 eV and bar 0.384 eV with the published values, 0.297 and 0.393 eV with the corrected ones (`DFT_RUN_KIT.md`, decision D60).

**2026-12-28:** the owner approved both corrections and the larger bar. `data/database_cell_controls.json` keeps the published values and lists the corrected ones apart; `data/database_cell_results.json` holds both scores (decision D61).
