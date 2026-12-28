# CP2K run kit

For cells too large for the plane-wave kit (`DFT_RUN_KIT.md`): native defects, competing phases, dielectric response, and hybrid gaps of compounds with 16 to 60 atoms per cell. The module is `failsmart_matengine/cp2k_slice.py`. It writes inputs and reads outputs. It never starts a calculation.

## Why a second code

| | Quantum ESPRESSO (plane waves) | CP2K (local basis) |
|---|---|---|
| 112-atom cell, one step | about 12 minutes per k-point (estimated from the 28-atom cell) | 5 to 10 seconds |
| Perfect Ba2SnSe4, gap on the database geometry | 1.30 eV (PBEsol) | 1.29 eV (PBE); the database has 1.26 eV |
| Spin-orbit coupling | yes | not used here |
| k-points | any mesh | gamma point of a supercell |

Use the plane-wave kit for small cells and for heavy elements (bismuth, iodine, lead).

## Run on Windows, without administrator rights

The MSYS2 project publishes CP2K for Windows as plain archives. On 2026-12-23 version 2026.2 was unpacked into a folder, with checksums compared, and nothing was installed.

- Ordinary (PBE) runs work.
- **Hybrid runs crash in this build**, even for 16 atoms. Use Linux for them.
- The build looks for the Linux file `/proc/self/statm` at the root of the current drive and stops without it. Map a folder to a free drive letter (`subst Q: C:\path\to\runs`) and put a file `proc\self\statm` with seven numbers in it. CP2K uses it only to report memory.
- Set `CP2K_DATA_DIR` to the `share/cp2k/data` folder and `OMP_NUM_THREADS` to the number of cores to use.
- The graphics card is not used: this build has no GPU support.

## Run on GitHub's free machines

Branch `wip/defects` has two workflows. List the cases in `.github/cp2k/cases.json` (defects) or `.github/cp2k/hybrid_cases.json` (hybrid gaps) and push. Each job may take up to 200 minutes, and about 40 ran at the same time.

| Job | Time on 4 cores |
|---|---|
| Relax a defect with an even number of electrons | 1 to 2 hours |
| Relax a defect with an odd number of electrons | 2 to 3 hours |
| PBE and hybrid run of one 60 to 120-atom cell | 20 to 60 minutes |

## Settings

- PBE, triple-zeta MOLOPT basis, GTH pseudopotentials with 14 valence electrons for tin, 400 Ry grid. With 4 electrons for tin and the double-zeta basis, the gap of Ba2SnSe4 is 0.11 eV larger.
- Hybrid: the screened hybrid functional with 25% exact exchange, the auxiliary density matrix method and 4 valence electrons for tin, started from the PBE orbitals. Integral screening must use the starting density (`SCREEN_ON_INITIAL_P`); without it one step took 80 minutes instead of a few.
- Defects: 112-atom cell at the database lattice constants, all atoms relaxed, small random shift around the defect.
- Charged cells: point-charge correction with the calculated static dielectric tensor, plus potential alignment at the atoms farthest from the defect.

## Use

```
python -m failsmart_matengine.cp2k_slice V_Se1_q+2 runs/V_Se1_q+2      # one defect
python -m failsmart_matengine.cp2k_slice hyb:mp-1205419 runs/mp-1205419  # PBE and hybrid input of one compound
python scripts/ba2snse4_defects.py                                       # recompute the defect table from the stored outputs
python scripts/cp2k_hybrid_gaps.py                                       # recompute the hybrid gaps and their test
```

## Test of the fast hybrid gaps: failed

Rule, fixed before the runs (decision D43): gap = database PBE gap + (hybrid minus PBE) from one supercell. It may replace the simple estimate only if its error on nine named controls is below 0.36 eV and below that of the estimate.

| Control | Fast hybrid gap (eV) | Measured (eV) | Error (eV) | Error of the simple estimate (eV) |
|---|---|---|---|---|
| BaSnS2 | 2.26 | 2.40 | -0.14 | +0.24 |
| BaSn2S5 | 2.40 | 2.35 | +0.05 | +0.21 |
| Ba3Sn2S7 | 3.18 | 2.30 | +0.88 | +0.98 |
| Ba2SnSe4 | 1.98 | 1.90 | +0.08 | +0.09 |
| ZnS | 2.97 | 3.72 | -0.75 | -0.56 |
| CuSbS2 | 1.44 | 1.41 | +0.03 | +0.33 |
| Sb2OS2 | 1.90 | 2.04 | -0.14 | +0.12 |
| SnS | 1.41 | 1.28 | +0.13 | +0.49 |
| GeS | 1.93 | 1.60 | +0.33 | +0.83 |
| ZnSe (added, D44) | 1.97 | 2.70 | -0.73 | -0.69 |
| Sb2S3 (added, D44) | 1.84 | 1.70 | +0.14 | +0.52 |

Error on the nine: **0.41 eV**, against 0.52 eV for the simple estimate. Error on all 11 finished controls: 0.43 eV. The limit of 0.36 eV was missed, so the method is not used (decision D45). Decision D45 quotes 0.39 and 0.50 eV, from before the measured gap of ZnS was corrected (decision D61).

The gaps of candidates below are for information only. They are not used in the screen. Three have a measured gap since 2026-12-28, and the method is far too low for them: BaCu2SnSe4 1.72 eV and Cu2SrSnS4 (both mirror images) 2.01 eV.

| Candidate | Fast hybrid gap (eV) | Simple estimate (eV) |
|---|---|---|
| BaSnS3 `mp-1183370` | 1.59 | 1.90 |
| Mg2SnSe4 `mp-1194265` | 2.23 | 2.07 |
| SrSnS3 `mp-1205419` | 1.60 | 1.88 |
| Sr3Sn2S7 `mp-1208730` | 1.23 | 1.46 |
| BaCu2SnSe4 `mp-12364` | 1.23 | 1.23 |
| SrCu2SnS4 `mp-16988` | 1.25 | 1.49 |
| SrCu2SnS4 `mp-17322` | 1.25 | 1.49 |
| ZrSnS3 `mp-17324` | 1.59 | 2.04 |
| BaCu2SnS4 `mp-17954` | 1.23 | 1.47 |
| BaSn2S3 `mp-27802` | 1.90 | 2.26 |
| Sr2SnS4 `mp-30294` | 3.53 | 3.55 |
| Ba2SnS4 `mp-541832` | 2.87 | 3.03 |
| Ca2SnS4 `mp-866503` | 3.27 | 3.38 |
| Ca2SnS4 `mp-866818` | 1.93 | 2.16 |

For the copper-tin compounds the method looks far too low: values of 1.98 eV (SrCu2SnS4) and 1.72 eV (BaCu2SnSe4) are on file from the literature, without a statement of the crystal form.
