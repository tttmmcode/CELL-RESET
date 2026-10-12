# GRN-008 Decision Record

Date: 2026-10-11. Stage 2 of the Phase 4 closeout task.

## Correction to the prior record (important — read first)

Both of Phase 3's `MemoryError` failures, and the prompt's own framing of this stage ("prior attempts encountered memory failures... at approximately 3.1 GB"), described the refit as using the same 2,141-cell pilot scope as the original Gate D run. **This was independently rechecked this session and found incorrect**: `scripts/run_grn_refit_stability_check.py` never overrode `cell_scope.target_n_cells`, so all three prior construction attempts (including the first one launched in this very session, before the bug was caught) actually requested `CellScopeConfig`'s default of 25,000 cells — a ~12x larger, never-before-attempted scope, not the comparable 2,141-cell pilot. This is now corrected in the script (`config.cell_scope.target_n_cells = 2000`, with the bug documented in its own module docstring) and in `defect_register.md`'s DEF-028 entry and `phase3_grn_pruning_report_2026-10-11.md`'s §4a. The free-memory measurements themselves (1.2GB, 3.1GB, and this session's 525MB-3.5GB range) are accurate; what job they describe failing was reported wrong until now.

## Root-cause investigation (before deciding)

Inspected `cellreset/grn/network.py::_run_genie3` directly: it called `Parallel(n_jobs=-1)` (hardcoded), spawning one joblib `loky`-backend OS **process** per CPU core (8 on this machine) to fit 192 independent per-target `ExtraTreesRegressor`s. Each process pays its own Python/numpy/scikit-learn import overhead (roughly 100-300MB per process) before any tree is grown — a plausible, though not yet independently profiled, explanation for why both prior `MemoryError`s occurred inside `ExtraTreesRegressor`'s tree-builder (`Tree._resize_c`) rather than during data loading (which the logs show completing successfully in both cases).

**Fix implemented and tested** (not merely proposed): added a configurable `n_jobs` field to `NetworkConfig` (`cellreset/grn/types.py`), defaulting to `-1` (unchanged behavior for every prior/other caller), threaded through `_run_genie3`. Verified on synthetic data that `n_jobs=1` (serial) produces **identical fitted importances** to `n_jobs=-1` (`tests/grn/test_network.py::test_run_smoke_test_with_serial_n_jobs_matches_parallel_result`) — this is a pure execution-strategy change (process count), not a change to `n_estimators`, `random_state`, `max_features`, or any statistical parameter, exactly as the task's resource rules require ("do not change the scientific method merely to obtain a successful run").

## Resampling-unit validity (checked, not assumed)

Before accepting the proposed dataset-level resampling design, the actual cell-scope data was inspected directly (via a cheap, backed-mode `anndata` read of `annotated.h5ad`'s `obs` only — no expression matrix loaded, ~14s, negligible memory): the real 2,141-cell Gate B scope draws from **24 distinct `dataset_name` values**, confirmed to reproduce the exact historical scope (`n_selected=2141`, `cluster_7=78`, `cluster_9=601`, `cluster_5=171` — matches `grn_pipeline_summary.json` exactly). Within cluster 7 specifically, the largest single dataset contributes only 10/78 cells (12.8%) and no dataset dominates — **the proposed dataset-level resampling unit is real, independent, and not degenerately dominated by one sample.** A caveat for a future session: most datasets contribute only 1-3 cells to cluster 7, so a full bootstrap-with-replacement (as opposed to leave-one-out) could occasionally produce a resample with very few cluster-7 cells — leave-one-dataset-out is the numerically safer design of the two for this specific rare stratum.

## Multi-point resource measurement (not a single reading)

| Time | Free memory | Context |
|---|---:|---|
| Phase 4 start | 525MB | |
| Mid-Phase-4A | 1.78GB | |
| Stage 0 of this task | 1.05GB | |
| Before the (bugged) first attempt | 2.91GB, 2.82GB, 2.49GB (3 readings over ~15 min) | Reasonably stable in the 2.5-2.9GB band |
| Immediately before the corrected relaunch | 3.47GB | Best reading this session |
| ~3 min into the corrected run | 2.70GB | |
| ~8 min in | 1.93GB | |
| ~10 min in | 668MB | Declining, but **no crash** — the process is still alive at this writing |

The readings are genuinely volatile (not a single misleading snapshot) but the corrected, serial attempt has survived past the point (667MB, lower than either prior failure's trigger point) where the two previous (differently-scoped) attempts failed. This is itself informative: either (a) the real 2,141-cell job's peak memory need is lower than the mis-scoped 25,000-cell job's was, (b) `n_jobs=1` materially reduced peak demand, or (c) both. The outcome below will not disambiguate (a) from (b) precisely, but it does answer the practical question: can THIS job complete on THIS machine right now.

## Decision

**Option A attempted** (resource-feasible full analysis), using the corrected scope and the `n_jobs=1` fix. **Outcome recorded in the addendum below once the run finishes or fails.**

---

## Addendum: outcome — SUCCESS. GRN-008 is now `COMPLETE_VERIFIED`.

The corrected, serial (`n_jobs=1`), correctly-scoped (2,141 cells) refit completed without error: **221,831 edges in 1,901.7s** (31.7 min fitting; ~51.6 min total wall-clock including data load), exit code 0, written to `results/reports/grn_refit_seed1_2026-10-11/grn_network_edges_seed1.csv` and `grn_refit_pipeline_summary.json`. (For calibration: the original parallel, `n_jobs=-1` run took 650.9s fitting — serial was ~2.9x slower, not the naive 8x, consistent with real-world parallel overhead; this is execution-time information only and changes nothing about the fitted result.)

**This is the first genuine independent model-fit stability evidence this project has.** Full numbers: `grn008_stability_results.json`.

| Comparison | Result |
|---|---|
| Edge-level importance, seed=0 vs. seed=1 (221,831 common TF-target pairs) | **Pearson r = 0.981** |
| Full regulator ranking (1,378 regulators, dense network), Spearman ρ | **0.9994** |
| Top-30 overlap (dense network) | **30/30** |
| Top-10 overlap (dense network) | **10/10** |
| Full regulator ranking, **pruned K=20 network** (648 vs. 628 regulators), Spearman ρ | **0.895** |
| Top-30 overlap (pruned K=20) | **27/30** (dropped: MEF2C, NR4A1, ZEB2; entered: HES1, NKX2-1, XBP1 — all already-seen, boundary-sensitive names from Phase 3's own K-sensitivity sweep, not new instability) |
| HES6 rank, dense network | 13 (seed=0) → 12 (seed=1) |
| HES6 rank, **pruned K=20 network** | **12 → 12, identical** |
| FOS/JUNB/JUN/YBX1/SOX4 ranks, dense network | **Identical ranks 1-5 in both seeds**, importance values vary only in the 2nd-3rd decimal |

**Conclusion**: the GRN fit is highly stable under a different random seed, at both the raw and pruned network level. This substantially strengthens, not just maintains, the project's evidentiary basis — HES6 and the top-5 regulators are not artifacts of one particular tree-ensemble draw. The pruned-network comparison (ρ=0.895, vs. 0.9994 unpruned) shows pruning's hard top-K cutoff is somewhat more sensitive to small importance differences near the boundary than the underlying fit itself is — a nuance worth carrying forward, not a contradiction of the stability finding.

**Decision: Option A (resource-feasible full analysis) succeeded.** No formal-limitation fallback needed. GRN-008 required no scientific-method change to complete — only an execution-strategy fix (`n_jobs=1`) and a scope-bug correction, both already landed in the codebase (`cellreset/grn/types.py`, `scripts/run_grn_refit_stability_check.py`) and covered by tests.
