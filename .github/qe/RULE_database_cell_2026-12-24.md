## Error bar for candidates: rule fixed before the runs (2026-12-24)

Candidates are calculated in the cell stored by Materials Project. The present error bar (0.20 eV) comes from controls in the experimental cell, so it does not describe them. 24 controls in the database's cell will. They, their measured gaps and sources are in `data/database_cell_controls.json`; `candidate_error_bar.py` applies the rule.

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

The list with sources is `data/database_cell_controls.json` on branch `database-cell-controls`, commit f59d447, pushed before these runs.

**Amendment of 2026-12-24, 22:20 UTC, before any value of the runs concerned was known.** The spin-orbit run of CuSbSe2 ran out of memory after three minutes. The 19 compounds without a finished pair of runs were stopped and started again, with two technical changes:

- `disk_io = 'medium'` in the spin-orbit runs, which only moves the wavefunctions from memory to disk.
- Work in chunks of about 90 minutes with the state saved after each, so that an interruption costs one chunk. On silicon, stopping and continuing changed no gap by more than 0.0001 eV and added about 5 % to the time. Only the highest empty pair of bands, which no gap uses, differed more (up to 0.2 eV at one k-point; the uninterrupted run was the less converged one there).

ZnS, ZnSe and PbS had finished and stay as they are. A run still has two jobs of up to six hours. An interruption from outside, such as a lost computer, does not use one up.
