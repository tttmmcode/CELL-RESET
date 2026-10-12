# Phase 4 Analysis Plan — GRN Confounder & Stability Assessment

Written before interpreting any sensitivity-comparison outcome. Scope: GRN-007 (dissociation-stress confounder analysis) and GRN-008 (network stability assessment). Decisions below were fixed before `scripts/run_grn_confounder_analysis.py` was run.

## Starting-state verification (done first, see `phase4_completion_report.md` for exact evidence)

- Branch `main`, HEAD `f859d88` confirmed, working tree clean except the pre-existing, out-of-scope untracked `notebooks/results/` (inspected, preserved, not modified).
- Disk: 14GB free of 237GB. Free system memory: 525MB at phase start, later observed fluctuating up to ~1.78GB during the phase — both readings are well below the ~3.1GB that already failed a full GRN refit in the prior Phase 3 session. This is the single fact that shapes this plan's scope (see Resource gate below).

## 4A — GRN-007: dissociation-stress confounder analysis

### Stress-associated gene set: source and construction

**Set A (broad, primary)** — `cellreset.validation.cluster_comparison.DISSOCIATION_STRESS_MARKERS`, 19 genes, already defined and cited in the existing codebase (van den Brink et al. 2017, *Nat Methods*): FOS, JUN, JUNB, FOSB, EGR1, ATF3, HSPA1A, HSPA1B, DNAJB1, DUSP1, NFKBIA, KLF4, KLF6, GADD45B, BTG2, IER2, RHOB, PPP1R15A, ARC. Reused as-is, not redefined for this phase — this is this project's existing, standing confound definition.

**Set B (narrow, alternative)** — FOS, JUN, JUNB, FOSB, EGR1, ATF3, HSPA1A, HSPA1B (8 genes): the core AP-1/immediate-early-gene + heat-shock genes named explicitly in this phase's own task specification. A literal subset of Set A. Used only for the required cross-definition sensitivity check (Step C.4), not as a replacement for Set A.

Both sets are fixed in `cellreset/grn/confounder_analysis.py` and were not adjusted after seeing any result.

### Mechanism distinction

Three distinct confounding mechanisms are named in the task spec; only two are attempted this phase, for a stated, resource-driven reason:

| Mechanism | Attempted? | Why |
|---|---|---|
| **Regulator exclusion** (remove stress genes from the candidate-TF pool, then re-rank) | Yes — post-hoc, on the already-fitted edge table | Cheap: filters a 221,831-row CSV already on disk, then re-applies the existing, already-tested `prune_top_k_per_target`. No model refit. |
| **Target exclusion** (remove stress genes from the 161-gene target panel, then re-rank) | Yes — post-hoc, same mechanism | Same low cost. |
| **Expression-feature exclusion** (refit `ExtraTreesRegressor` with stress genes removed from the candidate-TF *feature matrix itself*, so the OTHER TFs' fitted importances are recomputed without stress genes competing for split credit) | **No — resource-blocked** | Requires reloading `annotated.h5ad` (4.1GB) and re-running Gate D's tree-ensemble fitting, the same operation that failed twice in the Phase 3 session with `MemoryError` (at 1.2GB and 3.1GB free). This session measured 525MB–1.78GB free, strictly worse. Not attempted a third time. |
| **Cell-level/expression-level stress adjustment** (residualize expression against a per-cell stress score before fitting) | **No — resource-blocked, same reason** | Also requires the full h5ad and a refit. |

**What the two attempted (post-hoc) analyses can and cannot show, stated in advance:**
- *Can* show: whether a candidate's rank, among the already-computed importances, depends on stress genes being counted as competitors (regulator exclusion) or as predictable outcomes (target exclusion).
- *Cannot* show: whether the OTHER regulators' underlying importance values would themselves be different had the tree ensemble never seen the excluded genes as candidate features during fitting. That is a strictly stronger claim this plan does not make.

### Comparisons, fixed in advance

1. Baseline: Phase 3's pruned (K=20) network, reloaded directly from `grn_network_edges_pruned_top20.csv` (a reproduction check, not a recomputation from scratch).
2. Variant 1: exclude Set A from the regulator (TF) pool of the original dense network, then re-prune with the same K=20.
3. Variant 2: exclude Set B from the regulator pool, same re-pruning.
4. Variant 3: exclude Set A from the target pool, same re-pruning.

One principal factor changes per variant; K, the pruning method, and the input edge table are held fixed across all of them.

### Metrics and thresholds, fixed in advance

- Spearman rank correlation over the **common regulator universe** between baseline and each variant (not over mismatched universes).
- Top-10 and top-30 overlap, with the denominator explicitly fixed at 10 or 30 (not the size of either ranking) — implemented in `cellreset/grn/ranking_comparison.py::compare_rankings`.
- Per-candidate rank/score/n_targets detail for HES6 plus the known top-ranked and stress-associated regulators (FOS, JUN, JUNB, FOSB, EGR1, ATF3, KLF4, KLF6) and two non-stress top-5 regulators (YBX1, SOX4) as comparators.
- **Material-change threshold, fixed in advance**: a candidate's rank changing by more than 5 positions, or a top-30 Spearman ρ below 0.7, is treated as "sensitive"; smaller changes are treated as "stable" under the tested perturbation. This threshold is a judgment call, stated here before results were inspected, not tuned afterward.
- Any top-N list member that dropped out solely because it was one of the excluded genes itself is reported separately from genes that dropped out for any other (indirect/reshuffling) reason — conflating the two would overstate how much the *rest* of the ranking moved.

### Limitations stated in advance

- Both attempted analyses hold the underlying fitted importances fixed; they test the ranking/aggregation step's sensitivity to which genes are counted, not the model-fitting step's sensitivity to which genes were available as features.
- The regulator and target universes differ between baseline and target-exclusion variants (161 vs. 142 targets) — this changes the estimand (centrality over a smaller target set), not just the numeric answer to the same question. This is stated explicitly wherever that variant is reported, not left implicit.
- Neither stress-gene set was independently re-derived from this project's own expression data (e.g., via a data-driven dissociation-stress score threshold) — both are literature/specification-sourced lists. A data-driven third definition was considered and rejected for this phase: deriving one from this project's own cluster-5 stress-score results would risk circularity (using the outcome of one analysis to define the input of another testing a related question).

## 4B — GRN-008: network stability assessment

### Resampling unit (decided before any resampling attempt)

The Phase 5 GRN cell scope (`gate_b_cell_scope` in `grn_pipeline_summary.json`) draws from **24 distinct `dataset_name` values** (GEO/PDX samples) across the 2,141 scoped cells, stratified by (leiden cluster, dataset_name, treatment_class). Individual cells within one `dataset_name` are not independent biological replicates of each other — they share one sample's technical and biological context. **The valid resampling unit for a between-sample reproducibility claim is `dataset_name` (e.g., leave-one-dataset-out or a dataset-level bootstrap), not individual cells.** A naive cell-level bootstrap would risk the same pseudoreplication logic already corrected under DEF-001 (treating non-independent units as independent), just at the network-fitting stage instead of the per-cluster-statistic stage. This is recorded now so a future session does not default to the cheaper-seeming but invalid cell-level design.

### Staged design (as specified; execution status recorded per stage)

1. **Minimal pilot to estimate runtime/memory/output size**: not newly run this phase. The Phase 3 session's two failed attempts at the actual pilot scale (2,141 cells × 1,512 genes) already supply direct, current-session-adjacent runtime/memory evidence: both failed with `MemoryError`, at 1.2GB and 3.1GB free respectively. This phase's own memory measurements (525MB, later 1.78GB) are below both failure points. Re-running the same failing job a third time to "confirm" the pilot would not produce new information and risks further destabilizing the machine — the decision not to retry is itself based on this evidence, not an assumption.
2. **Small set of test resamples to validate the implementation**: not attempted — blocked by (1).
3. **Larger run**: not attempted.
4. **Final analysis with predeclared settings**: not attempted.

### Decision

GRN-008 is **formally marked BLOCKED** for this session, with the resource evidence above. The alternative plan for a future session: re-check free memory immediately before attempting (threshold: several GB confirmed free, re-verified after a short wait to rule out a momentary spike, with nothing else active on the machine), and resample at the `dataset_name` level (e.g., leave-one-dataset-out across the 24 available datasets, or a bootstrap over datasets) rather than at the cell level. No substitute metric (e.g., bootstrapping the already-fitted edge table's rows) is used as a stand-in — that would not test model-fit reproducibility and presenting it as if it did would violate this project's standing instruction against substituting a different procedure and calling it equivalent.
