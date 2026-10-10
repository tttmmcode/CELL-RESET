# Validation Report — Phase 3 Rigor Layer + Cluster 5 vs 7 Resolution

**CELL-RESET v8.0.** Synthesizes `rigor_report.json`, `trajectory_report.json`, and
`cluster5_vs_cluster7.json` — all from real runs this session and the prior session.

## Statistical rigor status

Pseudoreplication (cell-level DE treating ~121K non-independent cells as independent
replicates) — **identified and fixed**. `cellreset.validation.pseudobulk` aggregates raw
counts per real sample (`dataset_name`) and runs pydeseq2 (DESeq2-equivalent) with the sample
as the unit of replication. Verified on synthetic data with a planted, sample-correlated
effect (recovers it; does not falsely flag unaffected genes). On real data: 3/3 designed
comparisons ran with adequate replicate counts (≥3/side) and produced 107–786 significant
genes per comparison — real signal at the correct unit of replication, though still to be
treated as hypothesis-generating (7–24 replicates per group is not enough to claim
population-level generalizability without an independent cohort).

## Biological rigor status — the Cluster 5 vs 7 question (Part C/D/E)

Full evidence table: `results/reports/cluster_comparison/cluster5_vs_cluster7.json`.

### Cluster 5 (10,322 cells, 94% malignant)
- Malignant-only resistance score: 0.056 SD (near cohort baseline).
- **Dissociation-stress score (malignant-only): 0.702** — the highest of the values compared
  here — and its top-20 marker genes are almost entirely canonical dissociation-induced
  immediate-early/stress genes (FOS, JUN, JUNB, FOSB, EGR1, ATF3, HSPA1A/B, DUSP1, DNAJB1,
  GADD45B, BTG2, NFKBIA, KLF4/6, IER2, RHOB, PPP1R15A, ARC) — flagged **True** on the
  ≥8/20-top-markers dissociation-artifact check (van den Brink et al. 2017 *Nat Methods*).
- Drug-exposed/resistant-derivative fraction (malignant): **8.9%** — *below* the cohort
  baseline (~19%), i.e. not enriched for drug exposure.
- myc_activity component: −0.39 (the most negative of any component checked).
- Dominant subtype call: `ambiguous_non_NE`.
- Leave-one-sample-out: **not** single-sample-driven (max Δ = 0.027 across 24 datasets,
  extremely stable — consistent with a broadly-recurring technical phenomenon rather than a
  sample-specific biological signal).

### Cluster 7 (1,801 cells, 34% malignant)
- Malignant-only resistance score: **0.315 SD** — the highest of any cluster (confirmed
  circularity- and threshold-robust in the prior audit).
- Dissociation-stress score (malignant-only): 0.297 — clearly lower than cluster 5's;
  flagged **False** on the artifact check.
- Drug-exposed/resistant-derivative fraction (malignant): **27.3%** — *above* the cohort
  baseline, consistent with prior enrichment findings.
- emt_plasticity component: 0.232 (clearly elevated, the main driver of its resistance score).
- Dominant subtype call: `SCLC-Y`.
- Leave-one-sample-out: **not** single-sample-driven (max Δ = 0.121 across 23 datasets, i.e.
  38% of its own baseline value — more movement than cluster 5, reflecting its smaller n, but
  still under the 50%-of-baseline threshold used to flag single-sample dependence).

### Relationship between the two clusters
- **Zero shared genes** in their top-30 marker lists (Jaccard = 0.0) — transcriptionally
  distinct, not the same population sampled twice.
- PAGA connectivity between them: 0.103 (rank 20/45, not a strong edge) — weakly connected
  topologically.
- Whole-pseudobulk-transcriptome Spearman correlation: 0.902 — high, but expected for any two
  malignant SCLC populations sharing a dominant tumor identity; not diagnostic on its own.
- Pseudobulk DE between them: 786/9,306 genes significant (24 vs 11 replicates, well-powered)
  — real, substantial, sample-replicated difference.

### Verdict on Cluster 5 vs Cluster 7

**Classification: distinct populations, best fit is category (G) "something else"** — not a
continuum, not one population plus incidental contamination of the same type. Specifically:
**Cluster 5's #1 ranking under the corrected `priority_score` composite is best explained as
substantially driven by a dissociation/handling technical artifact**, not by genuine
NE-plasticity biology — its NE-indeterminate/hybrid signal, low drug-exposure enrichment, and
extremely IEG/stress-dominated marker profile together are more consistent with a
tissue-processing confound than a resistance-relevant cell state. **Cluster 7 remains the more
defensible candidate resistance-associated population**: it is not artifact-flagged, it
carries real experimental drug-exposure enrichment, and its resistance signal survived every
falsification test run against it (VIM removal, threshold perturbation, malignant-only
restriction, leave-one-sample-out). This does **not** mean cluster 7 is "the" resistant
population in any final sense — it remains small, mostly non-malignant in raw composition
(34%), and has never been validated outside this cohort.

**Recommendation, not yet executed**: the `priority_score` composite formula should be revised
to penalize or exclude a dissociation-stress-flagged cluster before ranking, rather than
silently re-tuning it now to move cluster 7 back to #1 — that would itself be an unprincipled
after-the-fact adjustment. This is flagged as an open item for the next round of Phase 3
discovery-module work.

## Reproducibility

Deterministic seeds throughout (random_state=0 everywhere tested). Phase 4's root-sensitivity
finding (ρ=−0.26 between two roots) is a genuine scientific-robustness result, not a
reproducibility failure — the same root always produces the same pseudotime.

## Tests

202/202 passing. 174 tests existed before this rigor/trajectory work began; 28 were added
across two sessions (15 validation, 7 trajectory, 4 cluster-comparison, 1 discovery.py
regression, 1 report-summary regression) — 174 + 28 = 202.
