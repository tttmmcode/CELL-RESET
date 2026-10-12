# GRN-011 Analysis Plan — Confounders Beyond Dissociation-Stress

Written 2026-10-12, before inspecting any outcome. Scope: GRN-011 (cell-cycle, sequencing-depth, batch, and PDX-source/cohort-composition confounder testing for the pruned-network candidate-regulator ranking). This plan follows the same discipline already used for GRN-007 (`phase4_analysis_plan.md`): comparisons, metrics, and thresholds are fixed here, before any result is computed.

## Starting-state facts (verified before this plan was written)

- Branch `main`, HEAD `f859d88`. Working tree: the 18-modified/11-untracked Phase 4 closeout diff, not yet committed (reviewed separately in this session's Stage 1/commit step).
- Disk: 14GB free of 237GB (unchanged).
- Free system memory, three readings taken minutes apart ahead of this plan: 423MB, then 2.23GB. Volatile, as previously documented (359MB-3.5GB range across prior sessions) — treated as a trend to re-check immediately before any refit decision, not a single snapshot.
- The GRN pilot cell scope (2,141 cells, `target_n_cells=2000`, `random_state=0`) was reproduced directly from `adata.obs` in backed mode (no expression load) and matches `grn_pipeline_summary.json`'s recorded stats exactly: 2,141 cells, 24 distinct `dataset_name` values, identical per-cluster counts. This confirms the scope is exactly reproducible from metadata alone.
- The TF (regulator) panel has 1,378 members; the curated target panel has 161 genes (both unchanged from Phase 3/4).

## 1 — Cell-cycle-associated expression

### Gene set

Reusing `cellreset.validation.cluster_comparison.CELL_CYCLE_MARKERS` (MKI67, PCNA, TOP2A, CCNB1, MCM2) as-is — the project's existing, already-cited minimal proliferation marker set (deliberately not the full ~97-gene Tirosh et al. 2016 S/G2M list, per that module's own documented scope decision). Reused, not redefined, to avoid introducing a second, inconsistent cell-cycle definition into the project.

### Fact fixed in advance, checked before choosing a mechanism

All 5 markers were checked for TF-panel and target-panel membership: **0/5 are in the 1,378-TF regulator panel; 5/5 are in the 161-gene target panel.** This is a structural fact about the existing gene panels, not a result of this analysis. Consequence: **regulator-exclusion is not applicable** (there is nothing to remove from the competitor-TF pool) — unlike GRN-007's stress-gene set, which had members in both pools. Only **target-exclusion** is a meaningful mechanism here. This is reported as "not applicable," not "not attempted" or "resource-blocked" — a different status, stated explicitly in the results report.

### Mechanism and comparison

Post-hoc target-exclusion on the already-fitted dense network (`cellreset/grn/confounder_analysis.py::exclude_targets`, reused unchanged from GRN-007), re-pruned at the same K=20, compared against the Phase 3 baseline pruned network via `cellreset/grn/ranking_comparison.py::compare_rankings`.

### Metrics and thresholds (identical to GRN-007, for comparability across confounders)

- Spearman rank correlation over the common regulator universe.
- Top-10 / top-30 overlap, denominator fixed at 10/30.
- Per-candidate detail for HES6, FOS, JUN, JUNB, YBX1, KLF6, ASCL1.
- **Material-change threshold**: rank change >5 positions, or top-30 Spearman ρ < 0.7, = "sensitive." Same threshold as GRN-007, fixed before this result is seen.

### What this can and cannot show

Can show: whether candidate ranks depend on cell-cycle genes being counted as predictable targets. Cannot show: whether the underlying fitted importances of OTHER regulators would differ had the tree ensemble never seen these genes as targets, nor anything about regulator-side cell-cycle effects (none exist in this panel to test).

## 2 — Sequencing depth / library complexity

### Features and their state before this analysis

`total_counts` (per-cell library size; 302-85,086 in the 2,141-cell scope) and `complexity` (n_genes/total_counts proxy; 0.80-0.96 in-scope, a much narrower range). **Already partially adjusted upstream**: `cellreset/grn/gene_panel.py::_fresh_log1p_normalize` already library-size-normalizes every gene in the GRN input matrix (median-size-factor scaling + log1p) directly from raw counts before any model fitting — this is a pre-existing, disclosed step, not new work introduced by GRN-011. Consequence: `total_counts`'s crude multiplicative effect on expression magnitude is already controlled for; what this analysis can test is only a **residual** association, not an unadjusted raw one.

### Mechanism (characterization, not a new adjustment)

For each of the top-30 regulators by summed importance (same list `candidate_scoring.py` already ranks), Spearman correlation between that regulator's own normalized expression (from a freshly-rebuilt GRN input matrix for the same 2,141 cells — Gate A/B only, no Gate D tree-fitting, therefore cheap) and (a) `total_counts`, (b) `complexity`, across the 2,141 cells.

### Threshold, fixed in advance

|ρ| ≥ 0.3 against either covariate = "residually depth-associated" (a conventional weak-to-moderate correlation cutoff, a judgment call stated here, not tuned after seeing results). This test does not touch network rank at all — it is a technical-artifact screen on individual genes' own expression, categorically different from the ranking-sensitivity tests in sections 1, 3, and 4, and is reported as such, never merged into one score.

### What this can and cannot show

Can show: which top candidates' own expression still correlates with depth even after the existing normalization. Cannot show: whether the network's FITTED regulatory structure (not just raw expression) is depth-confounded — that would require regressing out depth and refitting, not attempted this session (listed as a limitation, a possible future extension, not performed here).

## 3 — Batch (`dataset_name`) effects

### Resampling unit

Confirmed identical to Phase 4B's established unit: `dataset_name`, 24 distinct values in the 2,141-cell scope. Individual cells sharing one `dataset_name` are not independent replicates of each other (same standing DEF-001 logic).

### Step 1 — composition characterization (no refit; always performed)

Per-dataset cell counts within the 2,141-cell scope. **Dominance threshold, fixed in advance**: a single `dataset_name` contributing >25% of scope cells is flagged "composition-dominant" (a round-number judgment call stated before computing the actual share).

### Step 2 — bounded genuine refit, contingent and explicitly scoped

An exhaustive 24-way leave-one-dataset-out refit is not attempted: at ≈32 minutes per refit (GRN-008's single successful timing), 24 refits would cost ≈17 hours of serial compute, and would require 24 repeated memory-intensive launches against a machine with documented volatile memory — directly contrary to the standing instruction not to repeatedly launch memory-intensive jobs. **Decision rule, fixed in advance**: if Step 1 finds a composition-dominant dataset, run exactly ONE bounded refit — the same Gate A-D pipeline, same seed (`network.random_state=0`, `n_jobs=1`), on the 2,141-cell scope with only that single dominant dataset's cells removed — immediately preceded by a fresh memory check. This is a **partial dominance check** (does the ranking change if the single biggest contributor is removed), explicitly not a full batch-stability analysis, and is labeled as such in the results report regardless of outcome. Go/no-go for this one refit depends on a memory re-check taken at the time of the decision, not on this plan's earlier readings.

### Metrics (if the refit runs)

Same Spearman/top-N/material-change-threshold framework as section 1, comparing the dominant-dataset-excluded refit's ranking against the Phase 3 baseline.

## 4 — PDX-source / cohort-composition

### Features

`cell_line` (10 distinct values in-scope) and `source_hint` (2 distinct GEO studies: GSE138267, GSE164404). Both are coarser groupings than `dataset_name` and are not independently refit-tested beyond section 3's single bounded check (the dominant dataset, `GSM4104147_SC39...`, is itself the dominant `cell_line`, SC39 — the two axes are not independent here).

### Mechanism (characterization only)

Chi-square goodness-of-fit (same method as REG-003) comparing the in-scope (2,141-cell) `cell_line` and `source_hint` distributions against the full 113,382-cell malignant-eligible pool they were drawn from.

### Threshold, fixed in advance

p < 0.01 = a statistically detectable composition difference between the GRN's sampled scope and the pool. **Stated explicitly in advance**: because `build_grn_cell_scope` stratifies by (leiden cluster × `dataset_name` × `treatment_class`), not by `cell_line` or `source_hint` directly, some divergence between scope and pool proportions on these two axes is an expected, disclosed property of the existing sampling design (documented in `cell_scope.py`'s own docstring) — not a defect to "fix," and not evidence the GRN-004/Phase-3 network is invalid. This analysis quantifies the divergence; it does not pass/fail the sampling design.

## Missingness and exclusions

All four confounder axes use columns (`cell_line`, `source_hint`, `dataset_name`, `total_counts`, `complexity`) already present and fully populated (no NaNs) in `annotated.h5ad` for the malignant cell population — confirmed by `.obs` inspection before this plan was finalized. No imputation or invented metadata is used anywhere in this analysis.

## Positive/negative result interpretation, stated in advance

- Section 1 (cell-cycle target-exclusion) stable (no candidate crosses the material-change threshold): existing target panel's cell-cycle genes are not driving the ranking. Sensitive: the affected candidate's apparent importance depends partly on predicting proliferation-marker expression — reported per-candidate, not as a network-wide verdict.
- Section 2 (depth residual correlation) low for a candidate: that candidate's expression is not a depth artifact, strengthening confidence in it as a biological signal (not proof of biological validity, only an absence of one specific technical-confound explanation). High: flagged, carried into the candidate evidence table as a caveat, not an automatic disqualification.
- Section 3 (dominant-dataset refit, if run) stable: the ranking is not solely an artifact of the single largest sample. Sensitive: the finding is reported exactly as that — a composition-driven sensitivity — without inferring which of the two (full scope vs. dominant-excluded) ranking is "more correct."
- Section 4 (composition chi-square) significant: documents the sampling design's known divergence from the pool on this axis; does not by itself invalidate any prior finding, consistent with REG-003's precedent of "qualify, do not discard."

## Explicit non-claims

This plan does not and will not conclude that any candidate "survives" or "fails" GRN-011 as a validation test — GRN-011 characterizes sensitivity and composition, consistent with every prior phase's refusal to treat ranking stability as biological or causal validation.
