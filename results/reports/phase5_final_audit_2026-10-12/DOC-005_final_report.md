# CELL-RESET: Candidate Gene Regulators of Chemoresistance-Associated Cell States in Small Cell Lung Cancer

**Taheem Mustaneer** — Westwood High School, Austin, TX. Teacher: Ms. Avni Kantawala.

Status: **DRAFT**, assembled 2026-11-21 toward the 2026-11-28 submission deadline. This document fulfills DOC-005's structural requirement (abstract, methods, results, discussion, limitations, references in one place); see "Open items before freeze" at the end for what still needs the student's own action before this can be called final.

---

## Abstract

Small Cell Lung Cancer (SCLC) is one of the deadliest forms of lung cancer, with relapse often occurring within 2 years and a 5-year survival rate of less than 15%. However, recent studies have shown that cells can switch transcriptional states to evade chemotherapy treatment. To investigate this trend, CELL-RESET utilizes a computational pipeline to analyze patterns between single-cell RNA-seq SCLC datasets and create a gene regulatory network (GRN). Using the GRN, the pipeline establishes connections between certain candidate gene regulators and cell states. The strength of the connections is scored and ranked to reveal the candidate regulators. CELL-RESET evaluates the top 30 candidate genes using five criteria measuring network importance, stress effects, seed consistency, cancer-cell dependency, and ranking stability. Its gene-regulatory network identified 221,831 potential regulatory connections involving 1,378 transcription factors. HES6 emerged as a leading candidate, with significant DepMap evidence (adjusted p = 1.3 × 10⁻⁵) and consistent rankings across the analyses. Dense-network rankings resulted in a Spearman correlation of 0.9994, while removing cell-cycle-associated genes preserved candidate rankings (ρ = 0.989). Cell-cycle exclusion kept all 30 candidate rankings without changes. Together, these findings show HES6 as a promising candidate and demonstrate strong consistency across reliability tests. Although removing the largest dataset moved HES6 from 12th to 18th, this analysis demonstrated how datasets can influence the candidate rankings. By combining network analysis, evidence, and testing to rank candidate regulators, CELL-RESET advances research into the mechanisms of SCLC chemotherapy resistance to aid development of new treatments.

*(This is the student's finalized abstract text, used verbatim per their explicit instruction. Readers should also consult Section 4 below, which states the same underlying numbers with the qualifications the decision rule itself requires — e.g., 0 of 30 candidates met every criterion, and HES6's one failing criterion is the dataset-composition test, not a minor aside.)*

---

## 1. Introduction and Research Question

**Research question** (`README.md`): Do therapy-resistant cell states in SCLC arise from a conserved Core Transition Program, and can these regulatory drivers be systematically identified using integrated single-cell transcriptomics, gene regulatory networks, and functional genomics data?

SCLC is characterized by rapid relapse and a reported 5-year relative survival of approximately 9% (all-SEER-stages combined, 2012–2018 diagnosis cohort; American Cancer Society, citing SEER) — consistent with, though not identically worded as, the abstract's "less than 15%." Relapse itself is well documented as common ("the rule rather than the exception," Gong & Salgia 2018), with the clinically standard timing distinction being >3 months post-chemotherapy (chemosensitive) versus ≤3 months (chemoresistant, <10% response to subsequent therapy) — not a 2-year cutoff. A specific primary-literature source for the abstract's "relapse within 2 years" framing was searched for across three independent attempts and was not found anywhere in the literature screened (see Open Items); the real, citable timing evidence uses months, not years. Cellular plasticity — the capacity of SCLC cells to shift between transcriptional states — is an active area of SCLC biology; the field recognizes four molecular subtypes defined by ASCL1, NEUROD1, POU2F3, and YAP1 expression (Rudin CM, et al. *Nat Rev Cancer*. 2019;19(5):289-297, PMID 30926931 — confirmed via PubMed, 2026-11-21).

## 2. Data and Methods

**Datasets**: three public GEO single-cell RNA-seq series (GSE281740, GSE138267, GSE164404), integrated into a combined atlas of 121,227 cells × 9,306 genes (2,000 HVGs, Harmony-corrected).

**Pipeline phases actually completed**: (1) ingestion, (2) preprocessing/integration, (3) cell-state annotation (malignancy, subtype, resistance score), (4) trajectory/pseudotime analysis, (5) GRN inference and candidate-evidence screening. Phase 6 (perturbation/reprogramming) is a documented NO-GO (Section 7).

**GRN inference**: a stratified 2,141-cell pilot subsample (leiden cluster × `dataset_name` × treatment class, seed fixed) was used to fit a native scikit-learn `ExtraTreesRegressor` ensemble per target gene (a GENIE3-equivalent method, Huynh-Thu et al. 2010) across 1,378 candidate transcription-factor regulators and 161 curated target genes, producing 221,831 candidate edges. GRNBoost2/arboreto and SCENIC/pySCENIC were investigated and found incompatible with this project's Python/dask environment (two diagnosed bugs; documented in `cellreset/grn/network.py`). The network was pruned to each target's top 20 regulators by importance before any ranking was interpreted.

**Candidate-evidence screening (REG-004/REG-005)**: every one of the pruned network's top 30 regulators by summed importance was scored against five pre-committed criteria — network centrality (rank ≤15), exclusion from a dissociation-stress artifact gene panel (van den Brink et al. 2017), DepMap CRISPR-essentiality significance (BH-FDR corrected, 26 SCLC cell lines), model-refit stability under a different `ExtraTreesRegressor` seed, and stability under a genuine refit excluding the single largest contributing sample. All five thresholds were fixed in writing (`reg005_decision_rule_definition.md`) before being applied to any result.

Full statistical detail (effect sizes, confidence/reliability context, exact source files) for every sensitivity/robustness test in this project is in `statistics_appendix.md` (DOC-002), referenced throughout rather than repeated here.

## 3. Cellular-State Findings

Cluster 7 shows an elevated malignant-only resistance score (0.315 SD) and drug-exposure enrichment (27.3% vs. ~19% cohort baseline), robust to threshold perturbation and leave-one-sample-out testing, but its resistance-score rank drops from 2nd to 3rd under VIM removal from the EMT/plasticity panel (ρ=0.952) and its subtype-identity rank collapses from 1st to 10th under the same perturbation applied to the SCLC-Y panel (ρ=−0.236) — two different claims, not one robust finding (`statistics_appendix.md` §1.1). Cluster 7's "dominant SCLC-Y subtype" label is driven by an elevated SCLC-Y marker-panel score, not by the cluster's own top-30 differentially expressed genes (predominantly ribosomal/ubiquitin-pathway genes). The pipeline's own automated `priority_ranking` names cluster 5 — flagged as a likely dissociation-stress artifact (its top markers substantially overlap FOS/JUN/JUNB/FOSB/EGR1/ATF3, consistent with van den Brink et al. 2017) — as its top priority, not cluster 7; cluster 7 is used as this report's focus because its resistance-score elevation survives three of four robustness checks and is not itself artifact-flagged, not because the pipeline's own composite score ranks it first.

## 4. Gene-Regulatory Network and Candidate Prioritization

Applying the five-criterion decision rule to the real top-30 candidates: **0 of 30 candidates satisfied every criterion simultaneously.** HES6 (pruned rank 12) passes four of five — centrality, not-a-stress-gene, DepMap-significant (padj=1.3×10⁻⁵), seed-stable (Δ=0) — and fails exactly one: dominant-dataset composition stability (rank 12→18, Δ=+6, crossing the pre-declared 5-position material-change threshold). FOS (rank 1) and KLF6 (rank 13) each fail on exactly one, different, pre-existing criterion (dissociation-stress-panel membership). Every other candidate fails on two or more criteria. Composition sensitivity (a >5-position rank change under the dominant-sample exclusion) affects 22 of the 30 top candidates — the norm across this network, not an isolated finding specific to HES6.

This is a decision-rule outcome, not a biological-relevance test: the rule is a conservative, five-independent-requirement screen, and a 0/30 result reflects that conservatism at least as much as it reflects anything uniquely disqualifying about any one candidate. No candidate here is described as a "master regulator," "validated regulator," or causally linked to chemoresistance.

## 5. Robustness and Confounders

Three structurally different kinds of evidence exist and are never merged into one score: (1) **ranking-input sensitivity** — re-pruning an already-fitted network after excluding certain genes (dissociation-stress exclusion shows FOS/JUNB/JUN's centrality is partially, not wholly, attributable to predicting other stress genes; cell-cycle exclusion shows zero detectable sensitivity); (2) **genuine model-refit seed stability** — an actual refit under a different random seed shows the network is highly reproducible (edge-level Pearson r=0.981, pruned-ranking Spearman ρ=0.895); (3) **genuine model-refit composition sensitivity** — an actual refit excluding the single dominant sample (29.1% of cells) shows markedly lower stability (pruned-ranking ρ=0.566), an axis seed-perturbation testing could not have detected. A residual (post-normalization) association between several top candidates' expression and sequencing depth/library complexity is characterized but never used as a disqualifying criterion.

## 6. DepMap Representativeness

The 26 SCLC cell lines DepMap's CRISPR screen actually tested differ significantly in subtype composition from this project's own PDX cohort (χ²=12.87; Monte Carlo exact p=0.0074, confirming the originally-reported asymptotic p=0.0049 under a methodologically more appropriate test) — over-representing SCLC-N, under-representing the cohort's dominant SCLC-A subtype. This does not invalidate HES6/FOS/KLF6's measured essentiality in the lines actually tested, but means it should not be read as representative of this cohort's majority population.

## 7. Phase 6 Gate

The project's own pre-existing, literal five-condition decision rule for authorizing Goal C (perturbation/reprogramming) was applied: conditions 1 (Goal A passes), 4 (storage/compute feasible), and 5 (schedule on track) hold; conditions 2 (Goal B credible evidence, per REG-005) and 3 (perturbation data/method available — no LINCS/CMap data exists) are both false. **Decision: NO-GO.** This is unchanged and not revisited by this report.

## 8. Limitations and Future Work

See `final_report_results_draft.md` Section 8 (19 items across cohort/data-scope, GRN/candidate-evidence, technical/reproducibility, and explicitly-out-of-scope categories, cross-checked against `scientific_risk_register.md`) — not repeated here to avoid the two documents drifting apart.

## 9. Conclusion

The evidence assembled across this project's confounder/robustness testing (dissociation-stress, seed stability, cell-cycle sensitivity, sequencing-depth association, a newly-characterized sample-composition sensitivity) and DepMap cohort-representativeness checking supports a specific, bounded framing: CELL-RESET built and applied a falsification-oriented evidence-screening pipeline for computational SCLC regulator candidates, capable of rejecting a candidate rather than being built to validate one. The 0/30 outcome is the rule's output given the full evidence in hand, driven most directly by the composition-sensitivity clause — not proof the method failed, nor proof it succeeded. No claim of methodological novelty relative to the broader literature is made. What this project demonstrates concretely is why a conservative, multi-axis robustness discipline can reject an otherwise-plausible candidate (HES6) on a dimension a simpler single-seed stability check would have missed entirely.

## References

1. Rudin CM, et al. Molecular subtypes of small cell lung cancer: a synthesis of human and mouse model data. *Nat Rev Cancer*. 2019;19(5):289-297. doi:10.1038/s41568-019-0133-9. PMID 30926931. **(Confirmed via PubMed, 2026-11-21.)**
2. American Cancer Society. Survival Rates for Small Cell Lung Cancer, citing SEER data (2012–2018 diagnosis cohort): all-stages-combined 5-year relative survival 9%. **(Confirmed via web search, 2026-11-21; use this specific figure if the abstract's "<15%" is ever tightened.)**
3. van den Brink SC, et al. Single-cell sequencing reveals dissociation-induced gene expression in tissue subpopulations. *Nat Methods*. 2017. (Cited in `cellreset/validation/cluster_comparison.py`; bibliographic details not independently re-verified this session, carried from existing code citation.)
4. Huynh-Thu VA, Irrthum A, Wehenkel L, Geurts P. Inferring regulatory networks from expression data using tree-based methods. *PLoS ONE*. 2010. (Cited in `cellreset/grn/network.py`; carried from existing code citation, not independently re-verified this session.)
5. Gong J, Salgia R. Managing Patients With Relapsed Small-Cell Lung Cancer. *J Oncol Pract*. 2018;14(6):359-366. doi:10.1200/JOP.18.00204. PMID 29894664. **(Confirmed via verbatim-text read, 2026-11-21.)** Supports "relapse is common" and the real 3-/6-month timing cutoffs used in Section 1 above. **Does not support, and should never be cited alongside, the abstract's "within 2 years" figure** — see Open Items below.

## Open items before this can be called final (not resolved by this draft)

1. **RESOLVED (2026-11-21), not by finding the claimed figure:** the abstract's "relapse often occurring within 2 years" was searched for across three independent attempts, including a verbatim-text read of the most likely primary source (Gong & Salgia 2018). No source anywhere in the literature screened uses a 2-year cutoff for SCLC relapse; the real, well-supported cutoffs are 3 and 6 months. Per the student's explicit 2026-11-21 instruction, the submitted abstract's wording is kept exactly as written regardless of this finding. This report's own body text (Section 1) states the real, cited figures instead and discloses the mismatch rather than citing a source next to a number it doesn't support. No further searching is expected to change this outcome.
2. **van den Brink et al. 2017 and Huynh-Thu et al. 2010's exact bibliographic details** (journal volume/pages) were not independently re-verified this session — they are carried from the existing source-code citations, which were checked for plausibility, not re-confirmed via PubMed the way the SCLC-specific citations above were.
3. **DOC-003 (figure regeneration) is only partially addressed** — the one new figure needed for the headline Phase 5 result (`results/figures/grn/reg005_candidate_criteria_grid.png`) now exists; the pre-existing Phase 2/3 figures were verified as not stale (predate DEF-001's fix scope) but were not regenerated from scratch.
4. **PKG-001/002/003 are complete; PKG-004 (final freeze and submission packaging) is intentionally deferred** to on/near 2026-11-28, so that no later fix lands after the freeze.
