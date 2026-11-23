# GRN-013: Composition-Matched Cell-Count Control — Methodology (written before running)

Date: 2026-11-22. Separates two previously-confounded effects in GRN-011's dominant-dataset-exclusion test: (1) excluding a specific sample changes *which* cells are in the data (composition), and (2) excluding it also removed 622 of 2,141 cells (−29%), changing *how many* cells are in the data (sample size). GRN-011 varied both at once; this test varies only sample size, holding composition approximately representative.

## What this does NOT do

**This does not and cannot change REG-005's clause 5 result for HES6 or any other candidate.** Clause 5 is defined, in writing (`reg005_decision_rule_definition.md`), as rank stability under *the dominant-dataset-excluded refit specifically* — a test already run, already evaluated, already recorded (HES6: Δ=6, fails). This control is a different manipulation (random subsampling, not targeted exclusion) and does not retroactively reinterpret that already-applied clause. It also does not change REG-007's composite score, which uses the dominant-exclusion delta by the same logic. Any claim that this control "passes" HES6 on anything would be a misuse of this result — stated here before the result exists, specifically so it can't be reframed that way afterward.

## What this DOES do

Provides interpretive context for the already-disclosed limitation ("the composition effect is confounded with a 29% cell-count reduction; not run this cycle") by actually running the missing control. Procedure, fixed before computing:

1. Take the identical 2,141-cell GRN scope (same seed, same gene panel) used by every other GRN analysis in this project.
2. Draw a **simple random subsample, without replacement, of exactly 1,519 cells** (the same size as GRN-011's dominant-exclusion scope), using a fixed, pre-declared seed (`numpy.random.default_rng(0)`) — not tuned, not redrawn if the first draw looks unfavorable.
3. Refit the identical tree-ensemble GRN (same `ExtraTreesRegressor` config: seed=0, n_jobs=1, n_estimators=250) on this random subsample.
4. Compare the resulting pruned top-30 ranking to the original full 2,141-cell ranking, using the same metrics GRN-011 used (Spearman ρ on the common universe, top-30 overlap, per-candidate rank including HES6), so the two are directly comparable.

## How the result will be reported, decided now, both ways

- **If HES6's rank shift under this random-size-matched control is small (within the ≤5-position threshold already used everywhere in this project)**: this suggests the original composition-exclusion instability is genuinely about *which* sample was removed, not just how many cells were lost — strengthening, not weakening, the original composition-sensitivity finding. Written up as such.
- **If HES6's rank shift under this control is similarly large**: this suggests cell-count reduction alone drives a meaningful share of the apparent instability — a real, important nuance for the limitations section, reducing confidence that composition *specifically* (as opposed to sample size generally) is the mechanism. Also written up as such, in full, even though this is the less flattering outcome for HES6's case.

Both outcomes get reported in full, in the actual results file, before any interpretation is finalized.
