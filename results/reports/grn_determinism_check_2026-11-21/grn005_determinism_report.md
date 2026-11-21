# GRN-005 — Same-Seed Determinism Confirmation

Date: 2026-11-21. Distinct from GRN-008 (which deliberately changes the model-fitting seed to test robustness to fitting noise). This check asks a narrower, prerequisite question: given the **identical** configuration (same cell-scope seed, same `ExtraTreesRegressor` `random_state=0`, same gene panel), does the pipeline reproduce the **same** result twice? This had previously only been confirmed at smoke-test scale (20-gene/100-cell), not at the actual 2,141-cell/192-target-gene Gate D scale (DEF-007).

## Method

`scripts/run_grn_determinism_check.py`, copied from GRN-008's already-proven `n_jobs=1` serial pattern, with `network.random_state=0` (identical to the original run) instead of `1`. Two memory readings taken before launch (948MB, then 1.59GB, ~20s apart) to confirm the job was in a workable range given this project's documented memory volatility; launched only after that check, not blindly.

**Runtime**: 3,770.0s (62.8 min) total, of which 3,725.0s was the actual Gate D tree-fitting step — longer than GRN-008's refit (1,901.7s/31.7 min), attributable to this run executing concurrently with other lightweight work this session rather than any change to the computation itself (confirmed via rising process CPU-time readings throughout, not a stall).

## Result: perfect determinism

| Comparison | Result |
|---|---:|
| Edges produced | 221,831 (baseline) vs. 221,831 (rerun) — identical count |
| Edge-level importance, Pearson r | **1.000000** |
| Fraction of edges with bit-for-bit identical importance value | **100.000%** |
| Max absolute difference in importance across all 221,831 edges | **0.0 (exactly)** |
| Full regulator ranking, top-30 Spearman ρ | **1.0** |
| Top-30 overlap | **30/30**, zero dropped, zero newly entered |
| HES6 rank (dense network) | 13 (baseline) → 13 (rerun), identical |

This exceeds GRN-005's acceptance criterion (edge-set/importance correlation >0.9) — the result is not merely "highly correlated" but **exactly reproducible**, with zero detectable floating-point or execution-order non-determinism at this scale under `n_jobs=1`.

## What this does and does not establish

**Establishes**: the GRN fitting process itself, given fixed inputs and a fixed seed, is fully deterministic at the actual Gate D scale (not just the smoke-test scale previously confirmed) — closing DEF-007 as originally scoped.

**Does not establish**: anything about robustness to a *different* seed (GRN-008, already done, ρ=0.895 pruned/0.9994 dense — the correct, harder test for that question) or to *different* sample composition (GRN-011, already done, ρ=0.566 — the most consequential sensitivity finding in the project). Pure determinism and model-fit robustness are different questions, answered by different tests, and are not merged here.

## Status

**COMPLETE_VERIFIED.** No further action needed; this was a confirmation test, not a source of new candidate-ranking evidence, and does not change REG-005's 0/30 result or any other reported number.
