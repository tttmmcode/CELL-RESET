# Phase 4B — GRN Network Stability Report (GRN-008)

Date: 2026-10-11. Plan fixed in advance: `phase4_analysis_plan.md` §4B.

## SUPERSEDED (2026-10-11, same-day closeout session) — GRN-008 is now COMPLETE_VERIFIED

Everything below this notice describes this report's original (correct, honest) status at the time Phase 4 itself closed: blocked, with two failed attempts and no third retry. **In the immediately following closeout session, a real bug was found** (the refit script never overrode `cell_scope.target_n_cells`, so both "failed" attempts below were actually against a ~12x-larger, unintended ~25,000-cell scope, not the comparable 2,141-cell pilot scope this report describes) **and a resource-conscious fix was implemented** (a tested, backward-compatible `n_jobs` config option, defaulting to unchanged `-1` behavior everywhere else). The corrected, serial, correctly-scoped refit then **succeeded**: edge-level importance Pearson r=0.981, full-ranking Spearman ρ=0.9994 (dense) / 0.895 (pruned K=20), HES6 rank 12→12 identical at the pruned level. Full detail: `grn008_decision.md`'s addendum and `grn008_stability_results.json`.

**This report is retained unedited below for historical accuracy** (it was true when written) rather than silently rewritten — the original BLOCKED finding, the resource-contention diagnosis, and the dataset-level-resampling design work below all remain valid and useful background even though GRN-008's final status is now COMPLETE_VERIFIED, not BLOCKED.

---

## Original report (2026-10-11, Phase 4, now superseded above)

### Status at the time: BLOCKED (resource-constrained), not attempted a third time

GRN-008 asks whether regulator rankings and inferred edges are stable under reasonable perturbations of the data or model fit — distinct from, and not established by, Phase 3's K-sensitivity sweep or cross-method (top-K vs. percentile) pruning comparison, both of which test sensitivity to the **post-hoc edge-selection rule**, not to the **model fit itself**.

### Resource evidence (current session, measured, not assumed)

| Measurement | Value |
|---|---|
| Free system memory at this phase's start | 525 MB |
| Free system memory, re-checked mid-phase | 1.78 GB |
| Free disk space | 14 GB / 237 GB |
| Prior session's two full-refit attempts (same job class) | Failed at 1.2 GB free (concurrent-job contention) and again at 3.1 GB free (isolated) — both `MemoryError` inside `ExtraTreesRegressor` tree-building |

Both of this session's own memory readings (525MB, 1.78GB) are **below** the 3.1GB that already failed in isolation last session. A third attempt was not launched. This is a measured, current-session decision, not a stale carry-over from the prior session's failures alone — though those failures are also part of the evidentiary basis.

### Why no substitute analysis was run in its place

The task's own governing rule: *"If independent model fitting is necessary but cannot be performed within available resources, do not substitute a different procedure and describe it as equivalent."* A cheaper alternative was considered and explicitly rejected: bootstrap-resampling the ROWS of the already-fitted, saved edge table (`grn_network_edges.csv`) and recomputing rankings per resample. This was rejected because it does not correspond to any real statistical model of uncertainty in this context — the 221,831 `(TF, target, importance)` rows are not i.i.d. draws from a distribution; they are the deterministic output of 161 fixed per-target regressions. Resampling them would add arithmetic noise without testing whether a *different fit* (different cells, different trees) would produce a different network. Reporting such a procedure's output as a "stability score" would overstate what it measures. No such procedure was implemented.

### What this phase establishes instead, and does not conflate with GRN-008

Phase 4A's confounder comparisons (§ see `phase4_grn_confounder_report.md`) are themselves a form of **pruning/ranking-input sensitivity** (a third post-hoc edge-table variant, after Phase 3's K-sweep and cross-method check) — they are explicitly NOT presented here as evidence of model-fit reproducibility. The three categories of evidence this project now has, kept separate per the task's instructions:

1. **Pruning-parameter sensitivity** (Phase 3): K ∈ {10,15,20,30}, percentile-vs-top-K. Completed.
2. **Ranking-input sensitivity** (Phase 4A): stress-gene regulator/target exclusion on the same fitted edges. Completed.
3. **Independent model-fit reproducibility** (GRN-008, this report): requires an actual refit (different seed, different cell/gene sample, or genuine resampling). **Not completed. Blocked.**

No single "robustness score" combines these three; they answer different questions and are reported separately, as instructed.

## Prespecified design for a future attempt (recorded now, not executed)

- **Resampling unit**: `dataset_name` (24 distinct GEO/PDX samples within the 2,141-cell Gate B scope), not individual cells — see `phase4_analysis_plan.md` for the pseudoreplication rationale (the same category of concern DEF-001 already corrected at the per-cluster-statistic level).
- **Design**: leave-one-dataset-out, or a small bootstrap over the 24 datasets (e.g. 5-10 resamples, each dropping or reweighting whole datasets, not individual cells), refitting the Gate D network per resample.
- **Trigger condition for attempting it**: free system memory confirmed at several GB, re-verified after a short wait (to rule out a momentary spike) and with nothing else running on the machine. Given this project's own ~51-minute historical runtime for one full pilot-scale fit, a 5-10-resample design would cost several hours of wall-clock time — plan accordingly, and do not run concurrently with any other job (the Phase 3 session's first failure was caused by exactly that).
- **Metrics to compute once feasible**: per-regulator rank distribution and variance across resamples; top-10/top-30 appearance frequency; edge recurrence (what fraction of baseline's top-K edges reappear in each resample's top-K); rank correlation between each resample and baseline; explicit count of attempted/completed/failed replicates.

## Acceptance-criteria status for this sub-phase

- "GRN-008 stability analysis completed to a defensible extent, or formally marked blocked with resource evidence and an alternative plan" — **satisfied via the BLOCKED path**, not the completed path. The resource evidence above is current-session-measured, not merely cited from memory, and the alternative plan is concrete and actionable for a future session.
