# DFT run kit

This kit calculates band gaps from first principles with Quantum ESPRESSO (`pw.x`) and feeds them back to the pipeline.
It writes the inputs, you run them, it reads the outputs. It never starts a calculation unless you ask it to.

Ask before any run longer than an hour, and before every run on someone else's computer.

## What has been run

All runs were made between 2026-12-22 and 2026-12-24 on free GitHub machines (4 virtual cores, pw.x 7.6). The last nine compounds were chosen before their gaps were calculated (decision D41). CuSbS2 and SbSI were run again on 2026-12-24 in the experimental cell (decision D51). Gaps in eV:

| Control | PBEsol, no SOC | PBEsol with SOC | Hybrid, no SOC | Best gap | Measured | Error |
|---|---|---|---|---|---|---|
| Silicon | 0.57 | 0.44 | 1.27 | 1.15 | 1.12 | +0.03 |
| ZnS | 1.95 | 1.94 | 3.32 | 3.31 | 3.72 | -0.41 |
| CdTe | 0.65 | refused | 1.74 | none | 1.50 |  |
| BiOBr | 2.19 | 1.76 | 2.98 | 2.55 | 2.70 | -0.15 |
| BiOI | 1.50 | 1.09 | 2.06 | 1.66 | 1.80 | -0.14 |
| AgGaS2 | 1.27 | 1.26 | 2.54 | 2.53 | 2.65 | -0.12 |
| Sb2S3 | 1.23 | not run | not run | none | 1.70 |  |
| SnS | 0.97 | 0.77 | 1.39 | 1.19 | 1.28 | -0.09 |
| ZnSe | 1.16 | 1.04 | 2.46 | 2.35 | 2.70 | -0.35 |
| GeS | 1.02 | 1.02 | 1.61 | 1.62 | 1.60 | +0.02 |
| PbS | 0.25 | 0.19 | 0.70 | 0.64 | 0.41 | +0.23 |
| CuSbS2 | 0.76 | 0.71 | 1.63 | 1.59 | 1.41 | +0.18 |
| AgGaSe2 | 0.41 | 0.38 | 1.55 | 1.51 | 1.80 | -0.29 |
| SbSI | 1.59 | 1.33 | 2.21 | 1.94 | 1.90 | +0.04 |
| BiSeI | 1.48 | 0.86 | 2.06 | 1.45 | 1.29 | +0.16 |
| CuGaSe2 | not run | 0.11 | not finished | none | 1.66 |  |
| Cu2ZnSnS4 | 0.22 | 0.21 | not finished | none | 1.50 |  |

- The error bar from 12 benchmark controls is **0.21 eV** (95% range of the RMSE for independent normal errors: 0.15 to 0.35 eV), against 0.42 eV for the calibrated estimate. It was 0.20 eV until the measured gaps of ZnS and SbSI were corrected on 2026-12-28 (decision D61). With at least ten controls the screen uses it in place of the published 0.36 eV.
- **The cell matters.** The first runs of CuSbS2 and SbSI used the Materials Project relaxed cell (1.1% and 7.8% larger in volume) and gave 1.47 and 2.05 eV. In the experimental cell they give 1.59 and 1.94 eV: 0.11 eV up and 0.11 eV down. For CuSbS2 that is further from the measurement, for SbSI closer to it (1.90 eV since decision D61). The first runs are kept in `data/dft_runs_not_counted.zip`.
- **Candidates run in the database's cell,** where the error is larger: 23 controls there give an error bar of 0.39 eV. That one is used for candidates, not 0.21 eV. See "Error bar for candidates: result" below.
- The 12 contain one copper compound and two antimony compounds. Decision D29 asked for both kinds; one copper compound is thin evidence, and the copper compound with zinc and tin has no result.
- The mean error is -0.08 eV and the largest is -0.41 eV (ZnS). The kit does not correct for either.
- For SbSI the spin-orbit gap comes from the coarser mesh, because six band energies on the dense mesh did not converge. The dense mesh would give 1.96 eV instead of 1.94.
- The column with SOC uses a denser mesh than the other two, so its difference from the first column is not only spin-orbit coupling. For SnS the mesh matters: 0.90 eV on 4 x 8 x 6 and 0.77 eV on 4 x 12 x 10, so its gap may not be converged.

What failed or is incomplete:

- **CdTe** has no best gap. The PseudoDojo fully relativistic tellurium file gives wrong bands, so the kit refuses it (test in run 51038945862). Cadmium compounds need a check by hand for a milder reason: see `MAX_SOC_ENERGY_SHIFT_RY` in `dft_slice.py`.
- **Sb2S3** (20 atoms) was run only at PBEsol without SOC, in 23 minutes. Its hybrid run needs a bigger computer.
- **AgBiSCl2** (10 atoms): the PBEsol runs finished; the hybrid run stopped with an error about symmetry and grids. The run was not repeated because it would exceed the time limit.
- **CuGaSe2 and Cu2ZnSnS4**: the hybrid runs were cut off after 3 hours. A second attempt for Cu2ZnSnS4 with a looser threshold was cut off after 5.6 hours. Both attempts end at 1.44 eV without spin-orbit coupling, but neither reported convergence, so the kit refuses them and the compound is not counted. The second attempt is in `data/dft_runs_not_counted.zip`.
- **AgGaS2** stopped with the same error at first and finished in the crystal's standard cell with equal meshes.
- **The symmetry error in general** (`scale_sym_ops ... incompatible FFT grid`): pw.x picks a grid for the exchange step that sometimes clashes with the crystal's symmetry. The standard cell avoids this in many crystals, not in all; Rb2NbCuS4 still failed on 2026-12-24. Cell lengths do not predict it: a rule based on them was tried and got both test cells wrong. `run.sh` now recognises the error and repeats the step once without symmetry. Tested with pw.x on strained silicon: 1.035 eV without symmetry against 1.036 eV for the same crystal in a cell without the clash. That run took about seven times as long (260 k-points instead of 59).

Two candidates from the queue were also run. Both are in `data/dft_results.json` and feed the screen:

| Candidate | PBEsol, no SOC | PBEsol with SOC | Hybrid, no SOC | Best gap |
|---|---|---|---|---|
| SnSSe `mp-1218912` (predicted ordered structure) | 0.91 | 0.77 | 1.64 | 1.50 |
| AgBiS2 `mp-29678` (ordered R-3m model, not the cubic phase of the films) | 0.41 | 0.17 | 1.03 | 0.80 |

For AgBiS2 the spin-orbit gap comes from an 8 x 8 x 8 mesh. The default 14 x 14 x 14 mesh did not finish in 49 minutes.

The inputs and outputs of the runs in both tables are in `data/dft_control_runs.zip`, the collected control numbers in `data/dft_results.json`. A test checks that the second follows from the first.

Time on those machines:

| Cell | Atoms | PBEsol with SOC, both steps | Hybrid |
|---|---|---|---|
| ZnS | 2 | 3 min | 2 min |
| SnSSe | 3 | 9 min | 2 min |
| BiOBr | 6 | 12 min | 11 min |
| AgGaS2 | 8 | 46 min | 29 min |
| AgBiS2 | 4 | over 49 min | 39 min |

The `benchmark` command was also run there: silicon took 2 seconds, and Sb2S3 did not finish in its 5-minute limit.

## How a gap is made

One number needs three calculations per material:

| Folder (level) | What it calculates | Why |
|---|---|---|
| `pbesol_soc` | PBEsol gap with spin-orbit coupling, on a dense k-mesh | Finds the band edges and the effect of heavy atoms |
| `hse_nosoc` | Screened hybrid (HSE) gap without spin-orbit, and the PBEsol gap on the same mesh | Corrects the PBEsol gap, which is too small |

`best gap = hybrid(no SOC) - (PBEsol(no SOC) - PBEsol(SOC))`

The hybrid run and the PBEsol run without spin-orbit must use the same k-points. The kit checks this.
If any of the three gaps is zero or negative, the rule does not apply and the kit gives no number.

**A PBEsol gap alone is not a prediction.** The kit stores it, but the pipeline cannot use it:

- For a candidate, `best_gap_ev` stays empty until all three parts exist.
- For a control (a compound with a measured gap), `best_gap_ev` holds the best value available, labelled `SEMILOCAL_ONLY` and `usable_as_candidate_gap: false`. `gap_model.dft_gap_table` drops every entry with that label.

The error bar of the computed gaps is the typical error (RMSE) of the controls against their measured gaps.
It needs at least three benchmark controls. Silicon is reported but not counted, because it is an easy case.
With fewer than ten, the pipeline uses the published error of 0.36 eV if that is larger.

## The exchange mesh matters most

A hybrid calculation sums over a second mesh (`nqx1`, `nqx2`, `nqx3`). Too coarse, and the gap is far too large.
Silicon, hybrid without spin-orbit, on a 6 x 6 x 6 k-mesh:

| Exchange mesh | Hybrid gap (eV) | Hybrid minus PBEsol, same mesh (eV) |
|---|---|---|
| 1 x 1 x 1 | 2.576 | 1.986 |
| 2 x 2 x 2 | 1.727 | 1.136 |
| 3 x 3 x 3 | 1.357 | 0.767 |
| 6 x 6 x 6 | 1.282 | 0.691 |

What the best-gap rule uses is the last column, and it hardly depends on the k-mesh once the exchange mesh is fine enough:

| Material | Mesh for k and exchange | Hybrid minus PBEsol (eV) |
|---|---|---|
| Silicon | 4 x 4 x 4 | 0.704 |
| Silicon | 6 x 6 x 6 | 0.691 |
| ZnS | 4 x 4 x 4 | 1.368 |
| ZnS | 6 x 6 x 6 | 1.372 |

So the kit uses one mesh for both, with a spacing of at most 0.52 per angstrom (4 x 4 x 4 for silicon and ZnS). That costs about 0.01 eV in these two tests.
Lowering the exchange cutoff `ecutfock` from twice `ecutwfc` to `ecutwfc` changed both gaps by less than 0.001 eV and halved the time for ZnS.

The older decks in `outputs/mp_live_qe_decks/` were removed on 2026-12-22. They named pseudopotential files that do not exist, asked for no empty bands, and used an exchange mesh of 1 or 2 in every direction. Use `dft_slice prepare`.

## Set up

### Windows

1. In an administrator PowerShell: `wsl --install -d Ubuntu-24.04`, then restart.
2. Create `C:\Users\<you>\.wslconfig` with about 80% of your memory and your core count, then run `wsl --shutdown`:

   ```
   [wsl2]
   memory=51GB
   processors=16
   ```
3. For a GPU, install only the normal NVIDIA driver for Windows. Do not install a Linux driver inside WSL.

### Quantum ESPRESSO on the CPU

Inside Ubuntu, with conda or miniforge:

```
conda create -n qe --override-channels -c conda-forge "qe=7.6=mpi_openmpi_*" python=3.12 numpy spglib
conda activate qe
```

This is the build used for the runs above. If `pw.x` stops with `UCX ERROR ... Address not valid`, run
`export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,sm` first. Some of the cloud machines needed it.

### Quantum ESPRESSO on an NVIDIA GPU (not tried here)

Install the NVIDIA HPC SDK and build with CMake. Version 7.6 removed the old options `QE_ENABLE_CUDA` and
`QE_ENABLE_OPENACC`; the replacement is `-DQE_GPU="openacc;cuda"`. Follow the
[CMake page of the Quantum ESPRESSO wiki](https://gitlab.com/QEF/q-e/-/wikis/Developers/CMake-build-system).

## Use

Run these from the repository folder.

```
python -m failsmart_matengine.dft_slice pseudos --out runs/pseudos       # download and check pseudopotentials
python -m failsmart_matengine.dft_slice benchmark --ranks 4 8            # time silicon, then Sb2S3 (30 min limit per run)
python -m failsmart_matengine.dft_slice queue                            # what the pipeline wants calculated
python -m failsmart_matengine.dft_slice prepare mp-1218912 --level pbesol_soc
python -m failsmart_matengine.dft_slice prepare mp-1218912 --level hse_nosoc
PSEUDO_ROOT=runs/pseudos NP=8 NK=4 bash runs/mp-1218912_hse_nosoc/run.sh --start
python -m failsmart_matengine.dft_slice collect mp-1218912=runs/mp-1218912_pbesol_soc mp-1218912=runs/mp-1218912_hse_nosoc
```

- `run.sh` without `--start` only prints its plan.
- `NP` is the number of MPI ranks, `NK` the number of k-point pools; `NP` must be a multiple of `NK`. More pools are faster and use more memory.
- If `mpirun` says there are not enough slots, set `MPIRUN="mpirun --oversubscribe"`.
- On Intel chips with two kinds of cores, compare 6, 8 and 16 ranks with `benchmark` before a long run.
- `collect` writes `data/dft_results.json` from scratch, so list every folder you want in it, controls included.
- After `collect`, rerun the pipeline. Candidates with a usable gap then show `COMPUTED_HERE`.

**On another PC:** copy the run folders and `runs/pseudos`, install `pw.x` as above, start `run.sh`, and copy the folders back.

**On GitHub, free:** list cases in `.github/qe/cases.json` and push to `wip/dft`. The workflow `qe-controls` runs each one for up to 5 h 55 min on 4 cores and keeps the outputs for 30 days. A case is a script name in `.github/qe/`, or `<id>_<level>`.

## Error bar for candidates: rule fixed before the runs (2026-12-24)

Candidates are calculated in the cell stored by Materials Project. The error bar of 0.20 eV comes from controls in the experimental cell, so it does not describe them. 24 controls in the database's cell were chosen to do that. They, their measured gaps and sources are in `data/database_cell_controls.json`; `candidate_error_bar.py` applies the rule.

- **The 24:** 12 new compounds, 10 controls already calculated in the experimental cell, and CuSbS2 and SbSI, whose runs in this cell were already on file. Their errors (+0.06 and 0.00 eV) were known when this was written. Six contain copper, six antimony.
- **Drawn at random earlier,** then the sources were checked. Pd3(PS4)2 and ZrSe2 were removed because opened papers contradict their listed gaps. The next reserves in the drawn order with a confirmed gap are BaHgS2 and HgGa2Se4 (MoSe2, K2Se, ZnGa2Se4 and Na2Se failed the same check). No computed value of ours was looked at.
- **Weak spots:** about half of the measured gaps are second-hand. For Rb2NbCuS4 and OsSbS only a database record was found.

R is the RMSE of the counted controls, U its one-sided 95 % upper limit for normal errors.

1. A run counts if it finishes with a gap, whatever its error.
2. Not enough evidence if fewer than 21 count, fewer than 3 with copper or 2 with antimony, or more than a quarter of the 24 give no number. The bar is then the larger of 0.36 eV and U.
3. R up to 0.25 eV: the bar is U. R above 0.25 eV: the larger of 0.36 eV and U.
4. Runs that fail are listed and not replaced. A run that reaches the time limit or runs out of memory may be continued once. Only `max_seconds`, `restart_mode` and the number of k-point pools may change.
5. No dense spin-orbit mesh for CuSbSe2, Rb2NbCuS4 and Sb2OS2 (estimated above 6 h), or where it is cut off. The self-consistent mesh is used instead.
6. Cu2ZnSnS4 keeps `conv_thr` 1.0d-6 for its hybrid run, as in its earlier unfinished run; the others use 1.0d-8.
7. No limit moves after a result is seen. Whatever the bar, a computed gap only flags (D53).

If the true errors have heavy tails, the rule is only moderately safe: in simulations with a true error of 0.30 eV the bar came out below it in 16 % of cases, against 5 % for normal errors.

**Amendment of 2026-12-24, 22:20 UTC, before any value of the runs concerned was known.** The spin-orbit run of CuSbSe2 ran out of memory after three minutes. The 19 compounds without a finished pair of runs were stopped and started again, with two technical changes:

- `disk_io = 'medium'` in the spin-orbit runs, which only moves the wavefunctions from memory to disk.
- Work in chunks of about 90 minutes with the state saved after each, so that an interruption costs one chunk. On silicon, stopping and continuing changed no gap by more than 0.0001 eV and added about 5 % to the time. Only the highest empty pair of bands, which no gap uses, differed more (up to 0.2 eV at one k-point; the uninterrupted run was the less converged one there).

ZnS, ZnSe and PbS had finished and stay as they are. A run still has two jobs of up to six hours. An interruption from outside, such as a lost computer, does not use one up.

## Error bar for candidates: result (2026-12-25)

23 of the 24 controls gave a gap. **The typical error in the database's cell is 0.29 eV, above the limit of 0.25 eV, so by rule 3 the error bar for candidates is 0.38 eV.** It was 0.20 eV before. The mean error is -0.11 eV; nothing is corrected for it.

| Control | Id | Calculated, database's cell | Calculated, experimental cell | Measured | Source of the measured gap | Error |
|---|---|---|---|---|---|---|
| Sn2SbS2I3 | mp-561134 | 0.96 |  | 1.50 | CONFIRMED | -0.54 |
| SbOsS | mp-1102833 | 1.71 |  | 1.20 | SECOND_HAND | +0.51 |
| GaAgSe2 | mp-5518 | 1.32 | 1.51 | 1.80 | SECOND_HAND | -0.48 |
| GaAgS2 | mp-5342 | 2.18 | 2.53 | 2.65 | SECOND_HAND | -0.47 |
| AgInS2 | mp-19833 | 1.42 |  | 1.87 | SECOND_HAND | -0.45 |
| MgCu2GeS4 | mp-1189056 | 1.91 |  | 2.36 | CONFIRMED | -0.45 |
| BiSBr | mp-23324 | 2.11 |  | 1.71 | SECOND_HAND | +0.40 |
| ZnSe | mp-1190 | 2.36 | 2.35 | 2.70 | SECOND_HAND | -0.34 |
| HgGa2Se4 | mp-4730 | 1.71 |  | 1.95 | CONFIRMED | -0.24 |
| ZnS | mp-10695 | 3.37 | 3.31 | 3.60 | SECOND_HAND | -0.23 |
| ZnCu2SnS4 | mp-1079541 | 1.27 |  | 1.50 | SECOND_HAND | -0.23 |
| CuBiSCl2 | mp-554238 | 1.30 |  | 1.44 | SECOND_HAND | -0.14 |
| BiIO | mp-22987 | 1.67 | 1.66 | 1.80 | CONFIRMED | -0.13 |
| Sb2S2O | mp-28711 | 1.93 |  | 2.04 | SECOND_HAND | -0.11 |
| GeS | mp-2242 | 1.70 | 1.62 | 1.60 | SECOND_HAND | +0.10 |
| SnS | mp-2231 | 1.38 | 1.19 | 1.28 | CONFIRMED | +0.10 |
| BiBrO | mp-23072 | 2.61 | 2.55 | 2.70 | CONFIRMED | -0.09 |
| CuSbS2 | mp-4468 | 1.47 | 1.59 | 1.41 | CONFIRMED | +0.06 |
| PbS | mp-21276 | 0.47 | 0.64 | 0.41 | SECOND_HAND | +0.06 |
| BaHgS2 | mp-28007 | 1.97 |  | 1.93 | CONFIRMED | +0.04 |
| CuSbSe2 | mp-20331 | 1.11 |  | 1.10 | CONFIRMED | +0.01 |
| BiSI | mp-23514 | 1.66 |  | 1.67 | CONFIRMED | -0.01 |
| SbSI | mp-23041 | 2.05 | 1.94 | 2.05 | SECOND_HAND | +0.00 |
| Rb2NbCuS4 | mp-15221 | failed |  | 2.64 | SECOND_HAND |  |

- **A calculated gap cannot place a compound in a window** that is 0.20 eV wide (top) or 0.15 eV wide (bottom). It helps to rank; a measurement decides.
- **It is still better than the calibrated estimate.** On the 19 controls that are also in the benchmark the calculation is wrong by 0.27 eV and the estimate, fitted without the compound, by 0.43 eV. The calculation is closer in 15 of 19.
- **The cell is part of the error.** For the 11 compounds calculated in both cells the typical error is 0.25 eV in the database's cell and 0.20 eV in the experimental one. AgGaS2 falls from 2.53 to 2.18 eV (measured: 2.65).
- **Largest errors:** too low for the three silver compounds (-0.45 to -0.48 eV), Sn2SbS2I3 and MgCu2GeS4; too high for OsSbS and BiSBr. The measured gaps of the last two are weak: one database record without a method for OsSbS, and originals between 1.71 and 1.99 eV for BiSBr. All count, as fixed beforehand.
- **Failed:** Rb2NbCuS4, with the symmetry error, also when the workflow tried it a second time. The repair of `run.sh` came later and was not applied to it (decision D57).
- **Fallback:** for GeS, PbS, AgGaS2, CuBiSCl2, MgCu2GeS4 and SbSI some band energies on the dense spin-orbit mesh did not converge, and for CuSbS2 that step was cut off. The self-consistent mesh is used there instead. Rule 5 says so for a step that is cut off; for the other six it is how the kit treats any unconverged step. It hardly matters: with the unconverged dense values those six would shift by at most 0.02 eV, and the bar would still be 0.38 eV.
- **With better values for two measured gaps** (ZnS 3.72, SbSI 1.9; see `CONTROL_GAP_SOURCES.md`) the typical error is 0.30 eV and the bar 0.39 eV. The published values count for the rule. As promised beforehand, the larger bar was proposed; the owner approved it, and **0.39 eV is in force since 2026-12-28** (decision D61). The table above keeps the published values.
- **Effect on the screen:** only AgBiS2 and SnSSe use a gap calculated here. Their error bar goes from 0.20 to 0.38 eV. The chance of being in the window falls from 0.29 to 0.15 for AgBiS2 and rises from 0.09 to 0.14 for SnSSe, which also loses its flag `LOW_WINDOW_PROBABILITY`. The rise is not good news about SnSSe: we only know less well how far it is from the window.

The numbers are in `data/database_cell_results.json`, the inputs and outputs in `data/database_cell_runs.zip` (CuSbS2 and SbSI: `data/dft_runs_not_counted.zip`). A test checks that the first follows from the others.

## Limits

- Structures are not relaxed. The controls use experimental structures from the Crystallography Open Database, the candidates use Materials Project geometries. The error bar for candidates (0.39 eV) comes from controls in the same kind of cell and so includes that difference.
- Meshes and cutoffs are defaults. Converge them for a material before trusting differences below about 0.1 eV.
- Optical gaps are measured at room temperature and include exciton effects; the calculation has neither.
- Pseudopotentials are the PseudoDojo v0.4 standard sets. Source, SHA-256 and MD5 are in `data/dft_pseudopotentials.json`. The files are downloaded, not redistributed: the pages opened on 2026-12-22 state no licence for them.
