# Lessons Learned

Mistakes this project has already made, so the next person or agent does not repeat them. Every agent working here reads this file first and adds to it before finishing (see `AGENTS.md`).

Format for new entries: a heading `### L<n>. <one-line rule>`, then **What happened**, **Why it mattered**, **Check that would have caught it**.

---

### L1. Never name a value after a method that was not run

**What happened:** band gaps were labelled "HSE06+SOC", a pair-spring model was called a "dynamical matrix", a closed-form expression was called an "11-image NEB". None of those calculations existed.
**Why it mattered:** every downstream result looked validated. Experts would dismiss the whole repository on first read.
**Check that would have caught it:** a provenance tag on every number (`MP_DFT`, `LITERATURE`, `COMPUTED_HERE`, `MLIP`, `HEURISTIC`, `ASSUMED`) and a grep for method names in fields whose provenance is `HEURISTIC`.

### L2. Validate upstream before building downstream

**What happened:** versions 4 to 8 added optics, LCOE, bifacial models, string matching and a commercialization plan on top of band gaps that had never been compared with a single measurement.
**Why it mattered:** the estimate was off by 0.45 eV on average and by 0.8 eV for CuBiS2; everything stacked on it was meaningless.
**Check that would have caught it:** a benchmark against measured values, with an error figure, required before any new downstream stage is added.

### L3. Re-implementing a formula is not verification

**What happened:** the "independent verifier" copied the primary formulas, so agreement was guaranteed. SHA-256 digests were described as signatures.
**Why it mattered:** "100% verified" meant only that the arithmetic was typed twice.
**Check that would have caught it:** count a check as verification only if it uses a different method or data source (experiment, a second code, a published table).

### L4. A gate that cannot fail is not a gate

**What happened:** a phonon gate was clipped so it always passed; a positive spring model always reported zero imaginary modes; a contrastive margin was positive for any labelling.
**Why it mattered:** the funnel looked selective while selecting nothing.
**Check that would have caught it:** a unit test per gate that feeds it an input which must fail.

### L5. Compare the error bar with the decision it supports

**What happened:** candidates were selected on target windows 0.15 to 0.20 eV wide using a gap estimate with a 0.44 eV error.
**Why it mattered:** the best possible "probability in window" was about 0.18. Rankings inside the window were noise.
**Check that would have caught it:** report window probability next to every selection, and state the maximum achievable probability for the error bar in use.

### L6. Wire calibration into the code path, then test that it is used

**What happened:** a calibration pass fitted a better model and wrote a literature table, but the pipeline kept using the old formula and never read the table. Only the error bar was copied across, and it was a mean absolute error used as a standard deviation.
**Why it mattered:** CuBiS2 (measured 1.65 eV) stayed listed as a 0.75 eV bottom-cell finalist after the measurement was in the repository.
**Check that would have caught it:** a test asserting that every estimated value in the outputs equals the calibrated model's prediction, and that a known measured value overrides the estimate.

### L7. Do not apply a threshold derived from an estimate as if it were a measurement

**What happened:** optical-efficiency thresholds (which are a deterministic function of the gap) rejected candidates whose gap was only estimated, re-imposing a hard window at a point value after the window gate had been made probabilistic.
**Why it mattered:** it silently undid the uncertainty handling.
**Check that would have caught it:** for each gate, list its inputs' provenance; gates on derived quantities only reject when the inputs are measured or computed.

### L8. Generate result tables; never pin them by hand

**What happened:** the auditor and tests pinned dozens of numbers from one run (funnel counts, efficiencies, pair counts). Every legitimate fix broke them, and the README drifted from the outputs.
**Why it mattered:** agents were tempted to edit numbers to make checks pass, and readers saw stale figures.
**Check that would have caught it:** generate README result blocks from the output files; tests assert consistency between files, not specific values, except for external reference values.

### L9. Pull-request descriptions are claims too

**What happened:** an agent's pull-request description named finalists that were not in the outputs and misquoted a formula and an error figure, while the committed files were correct.
**Why it mattered:** the owner reads the description, not the JSON.
**Check that would have caught it:** generate the numbers in a pull-request description from the committed outputs, or quote them with file paths.

### L10. Agent effort is not evidence

**What happened:** fourteen hours of agent work produced "13 agents", "debates", "consensus" and "kill-gates", all written as text with no tool calls behind them.
**Why it mattered:** volume and confident tone substituted for one real calculation.
**Check that would have caught it:** a claim enters the README only with a link to the code path, data file or job output that produced it.

### L11. A rule must be applied everywhere the decision is made

**What happened:** rule R2 (only strong evidence may exclude a candidate) governed the scorecards, while the funnel that feeds them made 68 of 70 rejections on rules of thumb.
**Why it mattered:** every ribbon-structure candidate was removed, although the best related cells are ribbon structures.
**Check that would have caught it:** when a rule is added, search for every place a decision of that kind is made, and add an audit that counts violations (`methodology_checks.gate_audit`).

### L12. Run every screening rule on a material known to work

**What happened:** no gate had ever been tried on Sb2S3 or Sb2Se3. The live query excludes two-element compounds, so none had been through the funnel.
**Why it mattered:** rules that would reject the family's best members went unnoticed.
**Check that would have caught it:** a list of positive controls that every rule is run against (`data/positive_controls.csv`).

### L13. Search before saying something is missing

**What happened:** a review stated that the project had no contact-alignment step and no temperature coefficients. Both existed.
**Why it mattered:** the recommendation was to build something that was already there; the real gap was that neither had been benchmarked.
**Check that would have caught it:** search the code for the feature under several names before writing "the project lacks".

### L14. Compare an acceptance window with the error of the evidence

**What happened:** the top window was 0.20 eV wide while the best available gap evidence had an error of 0.25 to 0.44 eV.
**Why it mattered:** no calculation could ever place a candidate inside the window with a probability above about 0.3.
**Check that would have caught it:** report the probability ceiling next to every window probability (`window_probability_ceiling`).

### L15. Work a refinement through on the real numbers before recommending it

**What happened:** "order the queue by information gain" was recommended. With every probability below one half, that is the same as ordering by probability, which was already done.
**Why it mattered:** it would have been built and changed nothing.
**Check that would have caught it:** compute the proposed ordering on the current data and compare it with the existing one.

### L16. Work from the reviewed code, and keep the plan where the worker looks

**What happened:** the task files and agent instructions sat on open pull requests. An agent started from `main`, which had none of them, audited the old code, re-fixed problems that were already fixed and added a feature the rules forbid. `main` then conflicted with the reviewed work in 11 files.
**Why it mattered:** a night of work went to the wrong base, and the assigned tasks were not started.
**Check that would have caught it:** before starting, confirm that the branch contains the plan file (`docs/WORK_ORDER.md`); merge reviewed work promptly; never commit to `main` directly.

### L17. Code and outputs change in the same commit

**What happened:** a formula was changed without rerunning the pipeline. Fifteen committed values no longer matched the code, and the auditor still reported full agreement.
**Why it mattered:** the committed results were wrong, and the check meant to catch it compared documents with documents.
**Check that would have caught it:** a test that reruns the pipeline and compares the result with the committed outputs (`test_committed_outputs_are_what_the_code_produces`).

### L18. A finding is not a licence to build

**What happened:** an audit noticed that a second veto gate named in the original design did not exist, and implemented it. The gate rejected on heuristics, re-tested conditions already tested, and could not change any outcome.
**Why it mattered:** it added code that contradicts the evaluation rules and had to be removed.
**Check that would have caught it:** report findings and ask; implement only what the work order lists.

### L19. Check a fix against a conservation law, not against the bug report

**What happened:** a work order correctly found that light was attenuated twice, and prescribed deleting one factor. Applied literally, the stack reflected, absorbed and transmitted up to 121% of the incoming light, because the two remaining terms came from different optical models.
**Why it mattered:** the original error lost photons; the fix would have created them and raised the reported efficiency.
**Check that would have caught it:** reflection + transmission + absorption in every layer equals 1, tested to 1e-10 (`tests/test_optics_energy_conservation.py`).

### L20. Match elements, not letters

**What happened:** a filter meant to drop fluorides, iodates and chlorates searched the formula text for "F", "IO" and "ClO". It also dropped every iron compound and the bismuth oxyhalides.
**Why it mattered:** whole families, including BiOI, a known photovoltaic material, never entered the screen, and nothing reported their absence.
**Check that would have caught it:** run every filter on known materials that must pass, and count what each filter removes.

### L21. Never truncate silently

**What happened:** 117 compounds were cached but a default argument screened the first 100, sorted by hull distance.
**Why it mattered:** results described as "all candidates" left out 17.
**Check that would have caught it:** the auditor now requires the screened set to equal the cached set.

### L22. A filter must not look at the outcome

**What happened:** the recipe file kept a chemical system if it contained at least one failed recipe. Systems where everything worked were left out.
**Why it mattered:** failure rates came out too high, most of all for the chalcogenides this project is about, and they were used to reject materials.
**Check that would have caught it:** rebuild derived data from its source with a committed script, and compare rates before and after each filter.

### L23. "Measured" needs a quote and a crystal phase

**What happened:** the gap benchmark listed calculated values and gaps of other polymorphs as measurements of the database entry.
**Why it mattered:** those rows fitted the gap model, and two of them rejected materials as if on strong evidence.
**Check that would have caught it:** every measured value carries a source that was opened, a quote, the phase, and a verification status that code reads (`data/gap_benchmark_audit.json`).

### L24. A floor can turn a dead device into a plausible one

**What happened:** a cell with no usable voltage was clamped to 0.05 V, and a string of about 1000 of them was reported as matched.
**Check that would have caught it:** when a model leaves its valid range, return "dead" and flag it.

### L25. Know which copy of the code runs

**What happened:** `python scripts/x.py` in a second worktree imported the package from the main checkout, so a result came from old code and data.
**Check that would have caught it:** run with `PYTHONPATH` set to the worktree and print `failsmart_matengine.__file__`.

### L26. Test a screen for misses, not only for false alarms

**What happened:** a phonon check passed its control test on stable compounds, yet did not see a distortion that is known to exist, and flagged known and theoretical phases at about the same rate.
**Check that would have caught it:** include controls that must fail, test numerical convergence before fixing the pass rule, and compare flag rates between groups with known answers.

### L27. An input file nobody has run is not "runnable"

**What happened:** the project shipped input decks for every finalist, and a test checked their format. The first attempt to run one failed on four separate faults.
**Check that would have caught it:** run one deck end to end, on silicon if nothing else, before generating a hundred.

### L28. A database column is a calculation; rebuild it once before you gate on it

**What happened:** the 50 meV limit used the database's hull column, inside the query itself. The column lacks an energy correction for many compounds with two anions, so the class the project searches was dropped before any code of ours could see it.
**Why it mattered:** BiBrO (56 meV) was never a candidate, and BiOI (44 meV) was parked as "far from the hull". Both are at 0 once the correction is in.
**Check that would have caught it:** recompute the column from raw records, look up a few well-known compounds of the target class, and apply limits in our code instead of in the query.
