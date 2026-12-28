# Top-window decision brief (task V4)

**Answered: option A, the window stays at 1.75 to 1.95 eV** (owner, 2026-12-24; recorded 2026-12-28 in `data/window_decision.json`, decision D62). The text below is the brief as it was put to the owner.

**Two questions for the owner:** which top window, and does the bottom layer stay? Nothing changes until you answer; the code keeps option A.

| Option | Top window (eV) | Meaning | Shortlisted compounds inside (with a measured gap) | Best possible chance of being inside, for an estimate / a hybrid calculation / a measurement | Benchmark compounds with a measured gap inside |
|---|---|---|---|---|---|
| A | 1.75 to 1.95 | Keep as is | 11 (1) | 0.18 / 0.22 / 0.68 | 5: BaZrS3 (1.78), BiOI (1.80), AgGaSe2 (1.80), AgInS2 (1.87), Ba2SnSe4 (1.90) |
| B | 1.49 to 1.95 | Within 1 point of the best for an ideal top cell | 23 (3) | 0.41 / 0.48 / 0.98 | 16: Cu2ZnSnS4 (1.50), CdTe (1.50), Sn2SbS2I3 (1.50), CuInS2 (1.55), GeS (1.60), CuGaSe2 (1.66), BiSI (1.67), Sb2S3 (1.70), BiSBr (1.71), CdSe (1.73), SbSeI (1.74), BaZrS3 (1.78), BiOI (1.80), AgGaSe2 (1.80), AgInS2 (1.87), Ba2SnSe4 (1.90) |
| C | 1.61 to 2.24 | Within 1 point of the best for a top cell at 75% of its limit | 40 (5) | 0.54 / 0.62 / 1.00 | 13: CuGaSe2 (1.66), BiSI (1.67), Sb2S3 (1.70), BiSBr (1.71), CdSe (1.73), SbSeI (1.74), BaZrS3 (1.78), BiOI (1.80), AgGaSe2 (1.80), AgInS2 (1.87), Ba2SnSe4 (1.90), Sb2S2O (2.04), SbSI (2.05) |

The best gap depends on how good the top cell is, in an idealised two-layer model (the shape is informative, the values are not):

| Top cell, fraction of its limit | Best top gap (eV) | Within 1 point of the best (eV) |
|---|---|---|
| 1.00 | 1.73 | 1.49 to 1.95 |
| 0.75 | 1.90 | 1.61 to 2.24 |
| 0.60 | 2.06 | 1.73 to 2.53 |
| 0.50 | 2.28 | 1.86 to above 2.60 |

**For keeping A.** It lies in the range that stays good whether the top cell reaches 60% or 100% of its limit. It makes no bet on cell quality.

**For widening it.** No calculation can confirm a gap inside a window this narrow, so A mostly tells you what to drop. A wider window lets a calculation separate candidates, at the price of betting on a cell quality.

**Bottom layer.** Its window (0.70 to 0.85 eV) is narrower still. An earlier audit recommended dropping it because the light left below silicon is little and the added cells cost money.

To record an answer, write `data/window_decision.json` as described in task V4 of [`METHODOLOGY_TASKS_V.md`](METHODOLOGY_TASKS_V.md) with your name in `decided_by`, and set the window in `gap_model.py`.

Generated from `python -m failsmart_matengine.methodology_checks window` and the pipeline summary on 2026-12-22.
