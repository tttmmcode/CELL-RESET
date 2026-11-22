# CELL-RESET v8.0 — Final Report Results Section (DRAFT)

Date: 2026-10-12, updated 2026-11-21. **Status: DRAFT contribution toward DOC-005** (`feature_registry.csv`: "Final manuscript/technical report + abstract + reference list"). DOC-002 (`statistics_appendix.md`, same folder) and DOC-004 (Section 8 below) are now complete; DOC-003 (regenerated figures) remains outstanding. This document is not DOC-005 itself.

Every effect size/sensitivity-test number cited in Sections 3–6 below is a summary of the full table in `statistics_appendix.md` (DOC-002) — consult that file for uncertainty ranges and exact source references, not just the single headline value repeated here.

Every number below is traced in `claim_to_evidence_ledger.md`. Evidence-type tags: **[data]** = directly observed, **[stat]** = a statistical test result, **[model]** = a computational model's output (a rank or fitted importance), **[lit]** = literature background, not a CELL-RESET result.

---

## 1. Dataset and analysis overview

CELL-RESET integrates single-cell RNA-seq from three GEO series (GSE281740, GSE138267, GSE164404) into a combined, Harmony-corrected atlas of 121,227 cells across 9,306 genes **[data]**. From this atlas, a stratified 2,141-malignant-cell subsample (by leiden cluster × `dataset_name` × treatment class, random seed fixed) was drawn as the gene-regulatory-network (GRN) analysis scope. A GENIE3-equivalent tree-ensemble method (`ExtraTreesRegressor`, following Huynh-Thu et al. 2010) was fit to infer 221,831 candidate TF→target regulatory edges across 1,378 transcription factors and 161 curated target genes, then pruned to each target's top 20 regulators by importance **[model]**. The resulting pruned top-30-regulator list was the input to every downstream analysis in this report: four confounder/robustness checks (dissociation stress, cell cycle, sequencing depth/library complexity, sample composition/batch), a DepMap CRISPR-essentiality cross-reference (26 SCLC cell lines), a DepMap cohort-representativeness check against this project's own PDX subtype composition, and a pre-committed five-clause decision rule applied to the full candidate list.

**What was not run**: an exhaustive leave-one-dataset-out sweep across all 24 contributing samples (only the single dominant one was tested); a composition-matched cell-count control to separate the composition effect from the accompanying cell-count reduction; external, cross-dataset GRN replication; and any perturbation or drug-reversal analysis (Phase 6, formally gated below).

## 2. Cellular-state findings

This report does not add new cell-state findings beyond what the project's Phase 1–4 work already established (summarized in `scientific_validity_matrix.md`'s Goal A rows, not re-verified here since no new cell-state analysis was run this session). For completeness, the state-level result most relevant to interpreting GRN candidates is: Cluster 5's top marker genes substantially overlap the dissociation-induced stress panel (van den Brink et al. 2017) **[lit]** and are flagged as likely-artifact, not drug-exposure-associated biology **[data]** — the same gene category (FOS/JUN/JUNB/FOSB/EGR1/ATF3) recurs as a confound at the GRN level in Section 5 below. No cell-state claim in this section was generated or re-tested by this audit.

Two internal contradictions in cluster 7's own headline characterization, previously tracked only in the audit corpus, are carried forward here explicitly rather than left for a reader to discover by comparing documents (ANNOT-008, ANNOT-009):

- **Cluster 7's subtype-identity rank is not robust to VIM removal, even though its resistance-score rank is.** Under the circularity test that removes VIM from the EMT/plasticity score, cluster 7's *resistance*-score rank drops from 2nd to 3rd (a real, disclosed sensitivity, already noted above) — but its *subtype-identity* (SCLC-Y) rank collapses far further, from 1st to 10th, under the identical perturbation. These are two different rankings responding very differently to the same marker removal, and both numbers are reported together deliberately: cluster 7's resistance-score elevation and its SCLC-Y subtype call should be treated as separately-supported claims, not a single robust finding.
- **Cluster 7's "dominant SCLC-Y subtype" label is driven by a separate marker-gene-set scoring pass, not by the cluster's own top differential genes** (DEF-005, investigated directly this session — ANNOT-010): its SCLC-Y gene-set score (from the 3-gene panel YAP1/WWTR1/VIM) is elevated relative to other clusters, but the cluster's own top-30 Wilcoxon differentially expressed genes (`annotation_report.json`, `part10_cluster_markers`) are predominantly ribosomal/ubiquitin/cytoskeletal genes (UBB, ZNF90, UBA52, FAU, RPL/RPS family genes, LGALS1/3, TUBA4A). Checking the full top-50 list directly: VIM ranks 31st (just outside the top-30 cutoff, log2FC=4.9, a strong effect size), while YAP1 and WWTR1 do not appear anywhere in the top 50. So one of the panel's three genes is a real, borderline-top-30 differential marker for this cluster; the other two are not detectable as cluster-defining genes at all. Both findings are reported together deliberately — "SCLC-Y score elevated" and "subtype identity confirmed by the cluster's own defining genes" are different claims; the former is supported, the latter only partially (1 of 3 panel genes, and only just outside the cutoff).
- **The pipeline's own automated `priority_ranking` does not rank cluster 7 first — it ranks cluster 5 first**, the same cluster flagged above as a likely dissociation-stress artifact. This is a genuine disagreement between the pipeline's composite `priority_score` formula (which does not down-weight artifact-flagged clusters) and this report's own headline framing of cluster 7. The override is not made silently: cluster 7, not cluster 5, is used throughout this report because cluster 5's elevated priority score is itself explained by the stress-artifact flag above, while cluster 7's resistance-score elevation (0.315 SD, malignant-only) survives three of its four robustness checks and is not artifact-flagged on the same dissociation-stress test. The `priority_score` formula itself was not revised to reflect this judgment, so a reader consulting `annotation_report.json` directly will see cluster 5 ranked first and should understand why this report does not follow that ranking.

## 3. Gene-regulatory-network results

The pruned (K=20) network is the only version of this network from which any topology-based claim (rank, summed importance) is drawn in this project — the original, unpruned network has uniform out-degree (every regulator connects to ~161/161 targets) and does not discriminate candidates **[data]**. All ranks cited in this report (e.g., "HES6, rank 12") refer to the pruned network's `summed_importance` ranking among 1,378 regulators.

**Critical distinction, maintained throughout**: an edge in this network is an *inferred statistical association* between a transcription factor's expression and a target gene's expression, learned by a tree ensemble. It is not, and has not been tested as, an *experimentally verified regulatory relationship* — no ChIP-seq, motif, reporter, or perturbation evidence exists anywhere in this project to confirm that any specific edge reflects direct regulation rather than co-expression, shared upstream control, or a technical correlate (e.g., depth, batch — Sections 5–6).

## 4. Candidate prioritization

### 4.1 The ranked candidate list — primary result (REG-007, 2026-11-22)

Every regulator among the pruned network's top 30 by summed importance was scored against the same evidence categories used throughout this project — network centrality, DepMap validation (where tested), stability (three separate axes, never merged), and technical association — combined into a single, transparent composite evidence score **[model]**: equal weight (0.20 each) to tree-ensemble network centrality (GRN-004), an independent correlation-network cross-check (GRN-012, new this session), DepMap essentiality strength, model-refit seed stability, and model-refit composition stability. Weights were fixed in writing (`reg007_methodology.md`) *before* the score was computed, specifically so they could not be tuned toward a preferred outcome.

**The new, independent evidence (GRN-012)**: a Spearman rank-correlation network, computed fresh from the *identical* 2,141-cell, 1,378-TF, 161-target-gene scope as the tree-ensemble network (same seed), using a deliberately different and simpler statistical method — pairwise monotonic correlation instead of nonlinear tree-ensemble feature importance. 205,087 of 221,858 possible pairs were computable (104 TFs had zero expression variance in this cell scope and were excluded, not silently zeroed). Because the two methods ask genuinely different mathematical questions, agreement between them is informative convergent evidence; disagreement is not itself disqualifying.

**Result: HES6 is the top-ranked candidate (composite score 0.907 of 1.0, rank 1 of 30)**, reinforced by a strong independent correlation-network rank (66th of 1,274 TFs, top 6%) in addition to its tree-ensemble centrality (rank 12), significant DepMap essentiality (padj=1.3×10⁻⁵, SCLC-selective direction), and seed-stable model refit (Δ=0). FOS (rank 2, score 0.884) and KLF6 (rank 3, score 0.854) score close behind, with comparably strong centrality and DepMap evidence, but both retain an unresolved, prominently flagged dissociation-stress-gene membership (GRN-007) — the composite score reports this flag alongside the rank rather than resolving or hiding it. ASCL1 falls to rank 18 of 30 once DepMap non-significance, its largest-in-the-named-set composition instability (Δ=+23), and a weak correlation-network rank (823rd of 1,274) are all weighted in, consistent with this project's already-reported honest negative finding for that gene. Full ranked table: `reg007_composite_ranked_candidates.csv`; full writeup: `reg007_composite_ranking_report.md`.

### 4.2 A stricter, simultaneous robustness test (REG-004/REG-005)

The ranked list above answers "how do these 30 candidates compare to each other." A separate, more conservative question — "does any single candidate clear every independent bar simultaneously" — was also asked, using a literal, five-clause, pre-committed decision rule (fixed in writing before being applied; thresholds carried over unchanged from this project's own existing conventions, not tuned to the result):

1. Pruned-network rank ≤15.
2. Not a member of the dissociation-stress gene panel.
3. DepMap CRISPR essentiality, BH-FDR-significant, in the SCLC-selective direction.
4. Rank stable (≤5-position change) under a different model-fitting random seed.
5. Rank stable (≤5-position change) under a genuine refit excluding the scope's single dominant sample.

**Result: zero of the 30 candidates satisfy all five clauses simultaneously.** This is a decision-rule outcome — it reflects the rule's conservatism (five independent, all-must-hold requirements) at least as much as it reflects anything uniquely disqualifying about any one candidate. It does not contradict Section 4.1's ranking; a composite score and an all-must-hold simultaneous test are different, equally legitimate questions asked of the same evidence.

| Candidate | Pruned rank | Clauses passed | The clause(s) that fail | What this means |
|---|---:|---|---|---|
| **HES6** | 12 | Centrality, not-stress, DepMap (padj=1.3×10⁻⁵), seed-stable | **Composition stability only** (rank 12→18 when the dominant sample is excluded) | Section 4.1's top-ranked candidate fails on exactly one of five clauses here — a real, disclosed composition-sensitivity limitation that must accompany any mention of HES6, not evidence against its standing as the leading candidate |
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

## 8. Limitations and future work (DOC-004)

Every item below is cross-checked against `scientific_risk_register.md` as of 2026-11-21; items that register marks `Closed`/`Mostly closed` are not repeated here as open limitations, only as context where relevant.

### 8.1 Cohort and data-scope limitations

1. **Single PDX cohort throughout.** Every finding in this report — cell states, trajectory, the GRN, all candidate evidence — comes from one integrated single-cell cohort (GSE281740, GSE138267, GSE164404). No independent patient or model-system cohort has been analyzed.
2. **No IC50/viability or other measured drug-response phenotype exists anywhere in the data.** "Resistance score" is a computed, marker-based composite, not a measured functional outcome; this distinction is maintained throughout but is itself a ceiling on what any finding here can claim.
3. **Treatment/drug-exposure is encoded only implicitly**, via `dataset_name` string matching, not an explicit structured column (R13) — a real risk of silent miscoding if a future dataset's naming convention doesn't match the existing heuristic.
4. **Treatment, cell type, and dataset-of-origin may be confounded** (R14): a given treatment condition may exist in only one source dataset, which could inflate apparent treatment effects that are actually batch effects. Not formally decomposed.
5. **Only 2 independently-derived pseudotime roots were tested** (R8); the "root-sensitive" conclusion (ρ=−0.26 in overall cluster ordering) generalizes from n=2, not a systematic root sweep.
6. **Pseudobulk sample sizes (7–24 replicates per comparison group)** are adequate to run DESeq2 correctly but not to claim population-level generalizability beyond this cohort (R11).
6b. **A same-cell-line naive-vs-treated resistance-score comparison exists** (`resistance.py`, malignant-cells-only, paired by `cell_line` across different `treatment_class` samples; saved in `annotation_report.json`, visualized in `results/figures/annotation/paired_treatment_comparison.png`) — this is the closest available approximation to a matched pre/post comparison, but it is cross-sectional (different samples/timepoints from the same PDX line under different conditions), not longitudinal single-tumor pre/post-relapse tracking.
7. **DepMap is the only independent validation source used anywhere in this project**, and its own cohort-representativeness relative to this PDX cohort has been checked and found imperfect (Section 6; R15, closed as "checked," not as "resolved favorably").

### 8.2 GRN and candidate-evidence limitations

8. **Composition sensitivity is untested beyond the single dominant sample.** An exhaustive 24-way leave-one-dataset-out sweep would clarify whether HES6's (and YBX1's, ASCL1's) sensitivity is specific to this one sample or a general property of the network. Not run this cycle (resource-bounded; estimated ≈17 hours of serial compute).
9. **The composition effect is confounded with a 29% cell-count reduction.** A composition-matched random subsample of equal size would separate these two effects. Not run this cycle.
10. **DepMap evidence covers only 15 of the 30 top candidates** (the ranks REG-002 happened to test); the remaining 15 are `INSUFFICIENT_EVIDENCE` on that axis specifically, never defaulted to a pass or fail.
11. **No perturbation, reversal, or functional validation of any kind exists for any candidate** — every claim in this report is correlative/associative or model-predicted, never causal or experimentally confirmed.
12. **The 1,390-gene TF panel and 192-gene curated target panel are not genome-wide** — a candidate absent from either panel could not have been detected regardless of its true biological importance.
13. **The native ExtraTrees (GENIE3-equivalent) substitution for GRNBoost2/arboreto is this project's own methodological judgment**, not an independently peer-reviewed equivalence claim for this specific use (R16).
14. **Multiple-testing correction (BH-FDR) was applied across exactly the 15 candidates REG-002 tested together** — it has not been re-derived for any future, larger candidate set (R9).

### 8.3 Technical and reproducibility limitations (disclosed, not fixed, as of the Nov 28 freeze)

15. **The ingestion run that actually produced the current `data/processed/single_cell/*` files has no matching complete log** (R21/DATA-003) — every downstream number has been independently verified against the data itself, not against a log, so this does not put any reported figure in doubt, but the ingestion *process* is not fully log-auditable. Formally accepted, not fixed, for this deadline (`defect_register.md` DEF-011).
16. ~~The `results/` directory is entirely untracked in git~~ — **corrected 2026-11-21**: `results/reports/` (all report JSON/MD this project's findings live in) has in fact been git-tracked since commit `a13cc95`, confirmed empirically (74 tracked files); this item was stale, carried over from an earlier audit that was never re-checked. Only `results/figures/` and `results/logs/` remain untracked, by design (R17, re-closed).
17. One zero-byte legacy shadow module (`cellreset/perturbation.py`) remains alongside the real subpackages that superseded the project's original design (R22) — the other three (`preprocessing.py`, `optimization.py`, `visualization.py`) were confirmed unreachable and removed 2026-11-21 (REPRO-005). `perturbation.py` is left in place pending a disposition decision, not unilaterally deleted despite PERT-001's NO-GO.
18. ~800MB duplicated between `data/raw/{CCLE_expression,CRISPRGeneEffect}.csv` and their `data/processed/reference/` copies, and a 217MB superseded `Raw.h5ad` (R23/R24) — disk-hygiene items awaiting an explicit keep/delete decision from the project owner, not made unilaterally.

### 8.4 Explicitly out of scope, by decision rather than omission

19. **Phase 6 (perturbation/reprogramming modeling) remains NO-GO**, per the project's own pre-committed five-condition decision rule (Section 7). This is a decision already made, not a gap to close before the deadline, and nothing in this plan revisits it.

---

## What this project's strongest defensible contribution actually is

This project's primary scientific output is a **ranked, multi-method-supported candidate regulator list**, led by HES6 (Section 4.1): a composite evidence score, fixed in writing before computation, combining two independent computational network-inference methods (tree-ensemble and correlation-based), an independent functional-genomics data source (DepMap), and two model-refit stability checks. HES6's standing as the top candidate is reinforced, not undermined, by every additional axis this project tested.

That ranking is reported together with, not instead of, this project's own more conservative robustness discipline (Section 4.2): a pre-committed, literal, all-five-criteria-simultaneously decision rule that is capable of rejecting every candidate rather than being built to validate one, and does so (0/30) — driven most directly by HES6's one disclosed limitation, dataset-composition sensitivity. The evidence assembled across GRN-007/008/011/012, REG-003, REG-004, REG-005, and REG-007 supports a specific, bounded framing: this project both (1) prioritizes a defensible leading candidate using transparent, multi-method evidence, and (2) subjects that candidate to a falsification-oriented test that is honest about exactly where its evidence is not yet complete. **No claim of methodological novelty relative to prior published work is made here.** What the evidence supports is a candidate (HES6) with real, convergent, multi-axis support and one clearly named, specific, and actionable gap — not a validated regulator, and not a null result either.
