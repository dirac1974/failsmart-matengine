# Decision log

Decisions taken while working, newest section last. Each entry: what was decided, why, and what would change it.

## 2026-12-22, overnight work on `overnight/2026-12-22`

The owner asked for the open work to be finished autonomously and for every decision to be recorded.

| # | Decision | Why | What would change it |
|---|---|---|---|
| D1 | Work on one branch from `integrate-main` and open a pull request; do not touch `main` | The repository rule says the owner merges | - |
| D2 | **Task M4 not done as written.** The top cell's absorbed share now comes from the same coherent field solution as reflection and transmission | The work order removed one of two factors. That pairs a double-pass absorption with a coherent transmission and creates photons: reflected + absorbed + transmitted reached 1.21. Confirmed separately by a second reviewer with other code | Nothing; energy conservation is now a test |
| D3 | All 117 cached compounds are screened, not the first 100 | The list was sorted by hull distance and silently cut, so 17 compounds were never looked at | - |
| D4 | The query filter works on elements and bond lengths, not on substrings of the formula | `"F"` matched every iron compound and `"IO"`, `"BrO"`, `"ClO"` matched bismuth oxyhalides. The cache was fetched with the old filter, so those compounds are still missing from it | A refresh with a Materials Project key adds them |
| D5 | Tests that pinned results of the old rejection rules were rewritten (`test_24`, `c4`, `c6` and counts) | Tasks G4, F2, V2 and V6 change those rules on purpose. Acceptance tests of open tasks were not edited | - |
| D6 | Carrier masses and defect depths can reject only when computed here or measured, under separate names (`..._COMPUTED`) | Task G4 asks for this, and the gate registry must tell weak from strong evidence | - |
| D7 | The ledger's similarity score compares only with the three literature seeds | The ledger now persists. Scoring against the pipeline's own earlier rejections would make every run depend on the last and return its own guesses as evidence. No gate uses the score | A tested, graded use of the project's own results |
| D8 | Device models run first on compounds with cached reaction energies | Without those the contact and cost models cannot be evaluated at all. The device models select nothing, so this changes no ranking | Reaction energies for more compounds |
| D9 | Old result tables moved out of the README to `docs/HISTORICAL_RESULTS.md` | They predate the calibrated gaps, and readers quoted them as current | - |
| D10 | The synthetic pilot writes to `tests/fixtures/v2_pilot/`, not to `outputs/` | Invented crystals next to real results were mistaken for results | - |
| D11 | Assertions that the tandem must be cheaper than silicon, and the third layer cheaper than the second, were removed | They fixed the conclusion in advance. With different example compounds the third layer raises the cost | - |
| D12 | The top window stays at 1.75 to 1.95 eV and task V4 stays open | The acceptance test requires a person's decision. Recording one in the owner's name would be false | The owner's answer to `WINDOW_DECISION_BRIEF.md` |
| D13 | The contact-alignment estimate stays visible but every evaluated case reads `UNRESOLVED` | Tested on 12 measured compounds its error is 0.59 eV, worse than always guessing the average (0.50 eV). It selects nothing | A better estimate, or measured band edges |
| D14 | The ranking was tested against simple alternatives and the unflattering result is printed in the README | The project claims an efficient search, and nobody had measured it. On 50 compounds the calibrated ranking finds about 1.5 times as many in-window materials in the first 10 as chance, with an interval that includes 1.0, and it does not beat PBE plus a constant | More measured gaps, or a better gap method |
| D15 | Published hybrid-functional gaps are stored but not used | On 42 overlapping measured compounds their error is 0.47 eV against 0.44 eV for the estimate; the adoption rule fixed beforehand was not met. They run 0.57 eV high for bismuth compounds, which that database computed without spin-orbit coupling | A new test, stated in advance, on bismuth-free compounds, where they looked better (0.34 against 0.46 eV) |
| D16 | The synthesis-recipe file was rebuilt from the published source | The old one kept clean chemical systems only when they had an impure recipe, or were made of a short list of elements. 5,732 systems were dropped because every recipe was clean, which raised the chalcogenide impurity rate from 23% to 34-36%, depending on how chalcogenide is defined | - |
| D17 | Cost comparison uses a silicon module from the same optical model, not a fixed 22% module | The tandem was at its radiative limit and silicon was not, so most of the claimed saving was the difference between an ideal and a real cell. The best saving falls from 34.8% to about 20%, and both sides are ceilings, not forecasts | Measured device data |
| D18 | Tandem degradation is an assumption of 0.50 %/yr with a sweep to 1 and 2 %/yr | It was derived from a migration heuristic that could only return 0.35 to 0.45 %/yr, which looked like a finding | Reliability data for any of these absorbers |
| D19 | The second code path no longer copies the cost and diode formulas | A copy of a formula agrees with itself. The verifier now covers only optics and integration, where its method differs | - |
| D20 | Phonon controls failed their pre-stated rule (2 of 13 known phases unstable at 10 angstrom), and that result stands | A 15 angstrom cell is better converged, but the same 13 compounds had already been seen, so a fresh control list decides whether the method may be used | Result of the second control set |
| D21 | Task F4 reopened | It passed for the old queue of 30. The wider queue has families without any fabricated device on record, and simulated cells do not count | Sourced device records for those families |
