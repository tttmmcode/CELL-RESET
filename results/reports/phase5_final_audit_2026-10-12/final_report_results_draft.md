# CELL-RESET v8.0 — Final Report Results Section (DRAFT)

Date: 2026-10-12. **Status: DRAFT contribution toward DOC-005** (`feature_registry.csv`: "Final manuscript/technical report + abstract + reference list," currently `NOT_STARTED`, depends on DOC-002/DOC-003/DOC-004 — none of which exist yet). This document is not DOC-005 itself and the project/reporting phase is not being marked complete by writing it. It is a judge-readable results narrative built directly from verified artifacts, intended as the results section once DOC-002–004 close the remaining gaps (an abstract, regenerated headline figures, and a formal limitations section are still outstanding).

Every number below is traced in `claim_to_evidence_ledger.md`. Evidence-type tags: **[data]** = directly observed, **[stat]** = a statistical test result, **[model]** = a computational model's output (a rank or fitted importance), **[lit]** = literature background, not a CELL-RESET result.

---

## 1. Dataset and analysis overview

CELL-RESET integrates single-cell RNA-seq from three GEO series (GSE281740, GSE138267, GSE164404) into a combined, Harmony-corrected atlas of 121,227 cells across 9,306 genes **[data]**. From this atlas, a stratified 2,141-malignant-cell subsample (by leiden cluster × `dataset_name` × treatment class, random seed fixed) was drawn as the gene-regulatory-network (GRN) analysis scope. A GENIE3-equivalent tree-ensemble method (`ExtraTreesRegressor`, following Huynh-Thu et al. 2010) was fit to infer 221,831 candidate TF→target regulatory edges across 1,378 transcription factors and 161 curated target genes, then pruned to each target's top 20 regulators by importance **[model]**. The resulting pruned top-30-regulator list was the input to every downstream analysis in this report: four confounder/robustness checks (dissociation stress, cell cycle, sequencing depth/library complexity, sample composition/batch), a DepMap CRISPR-essentiality cross-reference (26 SCLC cell lines), a DepMap cohort-representativeness check against this project's own PDX subtype composition, and a pre-committed five-clause decision rule applied to the full candidate list.

**What was not run**: an exhaustive leave-one-dataset-out sweep across all 24 contributing samples (only the single dominant one was tested); a composition-matched cell-count control to separate the composition effect from the accompanying cell-count reduction; external, cross-dataset GRN replication; and any perturbation or drug-reversal analysis (Phase 6, formally gated below).

## 2. Cellular-state findings

This report does not add new cell-state findings beyond what the project's Phase 1–4 work already established (summarized in `scientific_validity_matrix.md`'s Goal A rows, not re-verified here since no new cell-state analysis was run this session). For completeness, the state-level result most relevant to interpreting GRN candidates is: Cluster 5's top marker genes substantially overlap the dissociation-induced stress panel (van den Brink et al. 2017) **[lit]** and are flagged as likely-artifact, not drug-exposure-associated biology **[data]** — the same gene category (FOS/JUN/JUNB/FOSB/EGR1/ATF3) recurs as a confound at the GRN level in Section 5 below. No cell-state claim in this section was generated or re-tested by this audit.

## 3. Gene-regulatory-network results

The pruned (K=20) network is the only version of this network from which any topology-based claim (rank, summed importance) is drawn in this project — the original, unpruned network has uniform out-degree (every regulator connects to ~161/161 targets) and does not discriminate candidates **[data]**. All ranks cited in this report (e.g., "HES6, rank 12") refer to the pruned network's `summed_importance` ranking among 1,378 regulators.

**Critical distinction, maintained throughout**: an edge in this network is an *inferred statistical association* between a transcription factor's expression and a target gene's expression, learned by a tree ensemble. It is not, and has not been tested as, an *experimentally verified regulatory relationship* — no ChIP-seq, motif, reporter, or perturbation evidence exists anywhere in this project to confirm that any specific edge reflects direct regulation rather than co-expression, shared upstream control, or a technical correlate (e.g., depth, batch — Sections 5–6).

## 4. Candidate prioritization

Every regulator among the pruned network's top 30 by summed importance was scored against four evidence categories — network centrality, DepMap validation (where tested), stability (three separate axes, never merged), and technical association — using only already-computed artifacts, with no new model fit for this scoring step **[model]**. A literal, five-clause, pre-committed decision rule (fixed in writing before being applied; thresholds carried over unchanged from this project's own existing conventions, not tuned to the result) was then applied:

1. Pruned-network rank ≤15.
2. Not a member of the dissociation-stress gene panel.
3. DepMap CRISPR essentiality, BH-FDR-significant, in the SCLC-selective direction.
4. Rank stable (≤5-position change) under a different model-fitting random seed.
5. Rank stable (≤5-position change) under a genuine refit excluding the scope's single dominant sample.

**Result: zero of the 30 candidates satisfy all five clauses.** This is a decision-rule outcome — it reflects the rule's conservatism (five independent, all-must-hold requirements) at least as much as it reflects anything uniquely disqualifying about any one candidate. It does not establish that any candidate lacks biological relevance, and it is not a biological validity test.

| Candidate | Pruned rank | Clauses passed | The clause(s) that fail | What this means |
|---|---:|---|---|---|
| **HES6** | 12 | Centrality, not-stress, DepMap (padj=1.3×10⁻⁵), seed-stable | **Composition stability only** (rank 12→18 when the dominant sample is excluded) | The single candidate failing on exactly one, newly-added clause — not evidence of biological unimportance, but a real, disclosed composition-sensitivity limitation that must accompany any mention of HES6 |
| FOS | 1 | Centrality, DepMap (padj=5.3×10⁻³), seed-stable, composition-stable | Not-a-stress-gene | A pre-existing, previously-disclosed disqualifier (GRN-007), not new |
| KLF6 | 13 | Centrality, DepMap (padj=2.9×10⁻⁴), seed-stable, composition-stable | Not-a-stress-gene | Same as FOS |
| YBX1 | 4 | Centrality, not-stress, seed-stable | DepMap (not significant), composition stability (Δ=+9) | Two independent reasons, neither newly discovered |
| ASCL1 | 7 | Centrality, not-stress, seed-stable | DepMap (not significant), composition stability (Δ=+23, nearly drops out of the top-30) | The field's most literature-cited SCLC lineage TF; this project's own evidence does not support selective essentiality or composition-stable network centrality for it — reported as an honest negative finding, not suppressed |
| 15 others (ranks 16–30) | 16–30 | Not-stress (mostly) | Centrality (>15) and DepMap (untested, never defaulted to a score) | Untested, not disqualified-by-measurement, on the DepMap axis specifically |

**Composition sensitivity is the norm across this top-30, not the exception**: 22 of 30 candidates show a rank change exceeding the project's own pre-declared 5-position material-change threshold under the dominant-sample exclusion; several candidates outside the named set shift far more than HES6/YBX1/ASCL1 (SOX11 +168, ZNF706 +121 rank positions).

## 5. Robustness and confounders

Three structurally different kinds of evidence exist for this network and must not be collapsed into one "robustness score":

- **Ranking-input sensitivity** (GRN-007, cell-cycle axis of GRN-011): re-pruning the *already-fitted* edge table after excluding certain genes from consideration. Cheap, post-hoc, and does not test whether the underlying model fit itself would differ. Dissociation-stress-gene exclusion (GRN-007) shows FOS/JUNB/JUN's centrality is **partially** attributable to predicting other stress genes (27–32% importance loss on target exclusion, vs. 12–15% for non-stress comparators YBX1/SOX4) — real and quantified, but FOS/JUN/JUNB remain ranks 2–4 even with every stress target removed, so the confound does not fully explain their ranking. Cell-cycle marker exclusion (GRN-011 §1) shows **zero** detectable sensitivity (top-30 ρ=0.989, every candidate's rank exactly unchanged).
- **Genuine model-fit reproducibility** (GRN-008): an actual refit under a different random seed, same 2,141 cells. Highly stable: edge-level Pearson r=0.981, full dense ranking Spearman ρ=0.9994, pruned ranking ρ=0.895; HES6's pruned rank is identical (12→12).
- **Genuine model-fit composition sensitivity** (GRN-011 §3): an actual refit excluding the single dominant contributing sample (29.1% of the scope's cells — a property of the source cohort, not of this project's sampling design). Markedly less stable than the seed-only test: top-30 ρ=0.566, far below the material-change threshold. HES6 (+6), YBX1 (+9), and ASCL1 (+23) all cross it. **This is the most consequential single finding in this project's robustness work** — it is an axis GRN-008's seed-perturbation test could not have detected, since seed change and composition change are different manipulations answering different questions. This test is confounded with a simultaneous 29% cell-count reduction and has not been separated from it with a composition-matched control, and only one of the scope's 24 datasets (the dominant one) has been tested this way.
- **Technical association, not a ranking test** (GRN-011 §2): 13 of the top-30 regulators (43%), including HES6, FOS, KLF6, and YBX1, show a residual (post-normalization) correlation ≥0.3 between their own expression and sequencing depth or library complexity. This characterizes individual genes' expression, not network rank, and is reported but never used as a disqualifying criterion — it is a technical association, not proof of rank bias, and it has not been tested by regressing out depth and refitting.

## 6. DepMap representativeness

DepMap's 26 SCLC cell lines with CRISPR dependency data — the population actually used to test HES6/FOS/KLF6's essentiality — have a subtype composition that differs significantly from this project's own PDX cohort (χ²=12.87; a corrected Monte Carlo exact test gives p=0.0074, consistent with the originally-reported asymptotic p=0.0049, since the asymptotic test's validity assumption was marginal for this comparison and the exact test was run to confirm it) **[stat]**. The tested lines over-represent SCLC-N (34.8% vs. 12.8% in the PDX cohort) and under-represent SCLC-A (34.8% vs. the cohort's dominant 64.9%). Native DepMap subtype labels were unavailable for these lines; subtype calls were derived analogously, using this project's own marker-panel scoring method applied to bulk CCLE expression — not DepMap's own ground-truth annotation.

**This does not invalidate** HES6/FOS/KLF6's measured CRISPR essentiality in the 26 lines actually tested — those are real, correctly-computed facts about those specific lines. **It does mean** that "essential in SCLC lines" should not be read as "essential in a population representative of this cohort's majority SCLC-A composition." If any candidate's essentiality is specific to an SCLC-N/Y molecular context, the DepMap evidence may generalize less to this cohort than a naive reading would suggest.

## 7. Phase 6 gate

The project's own pre-existing, literal five-condition decision rule for authorizing Goal C (perturbation/reprogramming modeling) was applied as written, using evidence that did not exist when the rule was drafted (REG-005's result):

| # | Condition | Status |
|---|---|---|
| 1 | Goal A passes | True (with documented, non-blocking caveats) |
| 2 | Goal B has sufficiently credible evidence, per REG-005's pre-committed rule | **False** — 0/30 candidates meet REG-005's criteria |
| 3 | Perturbation data/method available | **False** — no LINCS/CMap data exists in this repository; `cellreset/perturbation.py` is an empty stub |
| 4 | Storage/compute feasible | True for a minimal path (14GB/237GB free) |
| 5 | Work fits before the freeze with adequate reporting time | On track |

The rule requires all five conditions; two are false. **Decision: NO-GO for Phase 6.** This is a rule-driven outcome, not an independent judgment call made by this report — condition 2 is the direct output of REG-005's own pre-committed rule, and condition 3 was already false before this analysis existed. No perturbation analysis, drug-reversal scoring, or new data acquisition has been performed or is implied as forthcoming.

## 8. Limitations and future work, in priority order

1. **Composition sensitivity is untested beyond the single dominant sample.** An exhaustive 24-way leave-one-dataset-out sweep would clarify whether HES6's (and YBX1's, ASCL1's) sensitivity is specific to this one sample or a general property of the network. Not run (resource-bounded; estimated ≈17 hours of serial compute).
2. **The composition effect is confounded with a 29% cell-count reduction.** A composition-matched random subsample of equal size would separate these two effects. Not run.
3. **No external, cross-dataset GRN replication exists.** Every result in this report comes from one PDX cohort's single-cell data; DepMap is the only independent validation source used, and its own representativeness has now been shown to be imperfect (Section 6).
4. **DepMap evidence covers only 15 of the 30 top candidates** (the ranks REG-002 happened to test); the remaining 15 are `INSUFFICIENT_EVIDENCE` on that axis specifically, never defaulted to a pass or fail.
5. **No perturbation, reversal, or functional validation of any kind exists for any candidate** — every claim in this report is correlative/associative or model-predicted, never causal or experimentally confirmed.
6. **The 1,390-gene TF panel and 192-gene curated target panel are not genome-wide** — a candidate absent from either panel could not have been detected regardless of its true biological importance.
7. **A formal limitations section (DOC-004), regenerated headline figures (DOC-003), and an abstract/reference list (DOC-002) remain outstanding** before this draft can be promoted to DOC-005 itself.

---

## What this project's strongest defensible contribution actually is

The evidence assembled across GRN-007/008/011, REG-003, REG-004, and REG-005 supports a specific, bounded framing: this project built and applied a **falsification-oriented evidence-screening pipeline** for computational SCLC regulator candidates — one that actively tests and separately reports dissociation-stress confounding, cell-cycle sensitivity, sequencing-depth/library-complexity association, model-refit seed stability, a previously-undetected sample-composition sensitivity, and DepMap cohort-representativeness, then applies a pre-committed, literal decision rule that is capable of rejecting every candidate rather than being built to validate one. The 0/30 result is neither proof that the screening method failed nor proof that it succeeded — it is the rule's output given the full evidence in hand, driven most directly by the newly-added composition-sensitivity clause. **No claim of methodological novelty relative to prior published work is made here** — this framing has not been checked against the broader computational-regulatory-genomics literature, and should not be stated as unprecedented without that review. What the evidence does support is that the project demonstrates, concretely and with real numbers, why a conservative, multi-axis robustness/falsification discipline can reject an otherwise-plausible candidate (HES6) on a dimension (sample composition) that a simpler single-seed stability check would have missed entirely.
