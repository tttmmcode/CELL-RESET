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

---

## CORRECTION — 2026-10-10 (DEF-001 resistance-score averaging bug)

**This report's "VIM removal" robustness claim above is partially superseded.** An audit on
2026-10-10 found that `circularity.py`, `sensitivity.py`, and `validation/pipeline.py` each
selected the "focal cluster" by averaging `resistance_score` over **all cells** in a cluster,
not malignant cells only — the same bug `cellreset/annotation/discovery.py` had already fixed
for its own `mean_resistance_score` statistic (commit `961b247`), but which was never
propagated to these three sibling modules. The fix was applied to all three sites (new shared
helper: `cellreset/validation/cluster_selection.py::select_focal_cluster_by_malignant_resistance`),
with 10 new regression tests (227/227 total passing), and the full rigor/validation suite was
re-run against real data; new output preserved separately at
`results/reports/validation_postfix_2026-10-10/rigor_report.json` (this file,
`rigor_report.json`, and `cluster5_vs_cluster7.json` are left unchanged as the historical
pre-fix record).

**What changed:**
- **Cluster 7 remains the focal/top-ranked cluster in every module** (circularity, threshold
  sensitivity, pseudobulk DE) — the fix did not change *which* cluster is identified as the
  resistance-associated population. All pseudobulk DE gene counts are byte-identical
  (635/731/107 significant genes), since the compared cell groups were unaffected. The
  threshold-sensitivity enrichment-ratio range is also unchanged.
- **The circularity (VIM-removal) verdict changed from `True` to `False`.** Under the
  corrected malignant-only calculation, cluster 7's resistance-score rank is 1st under variants
  A and B (VIM present in emt_plasticity) but drops to **3rd** under variants C and D (VIM
  removed from emt_plasticity) — outside the top-2 cutoff this analysis uses to define
  "survives." The all-cells (buggy) calculation had it ranking 2nd under C/D, which incorrectly
  looked like a pass.

**Corrected conclusion**: the claim above that cluster 7's resistance signal "survived every
falsification test run against it (VIM removal, threshold perturbation, malignant-only
restriction, leave-one-sample-out)" is **no longer accurate for the VIM-removal test
specifically**. Malignant-only-filtered, VIM's contribution to the shared SCLC-Y/emt_plasticity
panel overlap **does materially affect cluster 7's resistance-score ranking** once VIM is
removed from the emt_plasticity component — this is the same underlying circularity concern the
test was designed to catch, now correctly detected rather than masked by the averaging bug. This
is consistent with, and reinforces, the already-known VIM-dependence of cluster 7's *subtype*
ranking (SCLC-Y rank collapses from 1st to 10th under VIM removal, a separate finding from the
2026-10-10 audit). Threshold-perturbation and leave-one-sample-out results are unaffected and
remain valid as previously stated.

**Practical effect on the project's claims**: cluster 7's resistance-score prioritization
itself still holds (same cluster selected throughout), but the specific "robust to VIM removal"
qualifier must be dropped or heavily caveated in any future report — present the corrected
finding (fails the circularity check under C/D) explicitly rather than citing the superseded
`True` result above.
