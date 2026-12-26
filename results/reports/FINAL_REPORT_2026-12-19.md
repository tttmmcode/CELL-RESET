# CELL-RESET: Final Results, Analysis, and Conclusion

**Taheem Mustaneer** — Westwood High School, Austin, TX. Teacher: Ms. Avni Kantawala.

Compiled 2026-12-19 from the project's own verified analysis files (`reg007_composite_ranked_candidates.csv`, `reg005_decision_rule_definition.md`, `grn013_results_report.md`, `grn014_results_report.md`, `defect_register.md`, `statistics_appendix.md`). This document synthesizes those results into one narrative; it does not introduce any new computation. Where a figure or citation appears below, it was independently verified earlier in the project (DEF-035 correction, 2026-11-24; literature citations confirmed via PubMed/Europe PMC, 2026-11-21 through 2026-12-18) rather than restated from memory.

---

## 1. What this project asked

Small cell lung cancer (SCLC) relapses quickly after chemotherapy, and a growing body of evidence suggests tumor cells survive treatment partly by shifting between transcriptional states rather than only through classical drug-resistance mutations. This project asked: **can a computational pipeline, built from public single-cell RNA-seq and independent functional-genomics data, identify candidate transcription-factor regulators of this state-switching behavior in SCLC — and can that candidate list hold up under its own internal stress-testing?**

The question has two parts, and this report keeps them separate throughout: (1) *which genes does the evidence point to*, and (2) *how much should that evidence be trusted*. Conflating them — reporting a ranked list as if it were a validated finding — is the single most common way computational biology results overstate themselves, and this project was explicitly structured to avoid it.

## 2. Data and method, briefly

Three public GEO single-cell RNA-seq datasets (GSE281740, GSE138267, GSE164404) were integrated into a combined atlas of 121,227 cells across 9,306 genes. A stratified 2,141-cell subsample was used to fit a tree-ensemble gene regulatory network (GENIE3-equivalent `ExtraTreesRegressor`, Huynh-Thu et al. 2010) across 1,378 candidate transcription factors and 161 curated target genes, producing 221,831 candidate regulatory edges, pruned to each target's top 20 regulators. The top 30 regulators by network importance were then scored against five independent lines of evidence — network centrality, exclusion from a known dissociation-stress artifact panel, DepMap CRISPR-essentiality in 26 SCLC cell lines, stability under a different random model-fitting seed, and stability under a genuine model refit excluding the single largest contributing dataset.

## 3. Results

### 3.1 Cellular-state findings

Before any gene-level candidate work, the pipeline annotated cell states directly from the integrated atlas. The one state-level result most relevant to interpreting the GRN candidates below: **cluster 7** shows an elevated malignant-only resistance score (0.3147 SD above the malignant-cell mean) and a higher drug-exposure fraction among its malignant cells (27.3%, parsed from real GEO sample names, vs. roughly 19% across the cohort). This resistance-score elevation survives three of four robustness checks run against it (a threshold-perturbation sweep and a leave-one-sample-out test both held; a fourth, below, did not).

The fourth check is a disclosed inconsistency, not a robust finding: removing *VIM* from the scoring panel (a circularity check, since VIM is itself an EMT/plasticity marker) drops cluster 7's resistance-score rank only modestly, from 1st to 3rd (Spearman ρ=0.952 vs. baseline) — but removing the same gene from the separate SCLC-Y subtype-identity panel collapses cluster 7's subtype rank from 1st to 10th (ρ=−0.236, a near-total, sign-reversing disruption). These are two different claims about cluster 7, responding very differently to the same perturbation, and are reported separately rather than averaged into one robustness verdict. Checked against the cluster's own top-50 differentially expressed genes, *VIM* ranks 31st (log2FC=4.9) while *YAP1* and *WWTR1* — the other two genes in the SCLC-Y marker panel — do not appear in the top 50 at all, meaning cluster 7's "dominant SCLC-Y subtype" label is only partially supported by the cluster's own defining genes. Separately, the pipeline's own automated priority-ranking formula ranks **cluster 5**, not cluster 7, as its top priority — but cluster 5's top marker genes substantially overlap a known dissociation-induced stress-gene panel (van den Brink et al. 2017), so this report follows cluster 7 instead, on the basis that cluster 7's elevation is not itself artifact-flagged.

*Source: `results/reports/validation_postfix_2026-10-10/rigor_report.json`, `results/reports/cluster_comparison/cluster5_vs_cluster7.json`, `results/reports/annotation/annotation_report.json`.*

### 3.2 The ranked candidate list (REG-007)

Every one of the top-30 regulators was scored with a composite evidence formula — equal weight (0.20 each) across tree-ensemble centrality, an independent correlation-network cross-check (GRN-012), DepMap essentiality, seed stability, and composition stability. Weights were fixed in writing before any score was computed.

| Rank | Candidate | Composite score | Centrality (of 1,378) | DepMap padj | Seed-stable | Composition-stable |
|---:|---|---:|---:|---:|---|---|
| 1 | **SOX4** | 0.864 | 5 | 2.6×10⁻⁵ (significant) | Yes (Δ=0) | **No** (Δ=28) |
| 2 | FOS | 0.791 | 1 | 0.86 (n.s.) | Yes | Yes |
| 3–4 | JUN / JUNB | — | 2–3 | n.s. | Yes | Yes |
| 9 | HES6 | 0.707 | 12 | 0.94 (n.s.) | Yes | **No** (Δ=6) |
| 11 | ASCL1 | 0.698 | 7 | 6.4×10⁻³ (significant) | Yes | **No** (Δ=23) |

**SOX4 is the top-ranked candidate.** It combines a statistically significant DepMap essentiality result with strong network centrality and perfect seed stability, but its rank shifts the most of any candidate discussed here when the single largest contributing dataset is excluded (rank 5→33), and it has weak support from the independent correlation-network method (rank 482 of 1,274). Both strengths and weaknesses are part of the result, not footnotes to it.

Full ranked table: `reg007_composite_ranked_candidates.csv` (30 rows).

### 3.3 A stricter, simultaneous test (REG-004/REG-005)

A separate, more conservative question was also asked: does any candidate pass all five evidence criteria *at the same time*, with no averaging. **Zero of 30 candidates pass all five.** SOX4 and ASCL1 each pass four of five, failing only on composition stability. FOS, JUN, and JUNB each fail **two** criteria, not one — they are dissociation-stress-panel genes *and* are not DepMap-significant (FOS padj=0.86, JUN/JUNB padj≈0.999) — so each passes 3 of 5, not 4. This result is a rule applied as pre-written, not a judgment call made after seeing the data — and it is reported as a null/negative result on the "does one candidate clear every bar" question, distinct from the ranking above.

### 3.4 Isolating what the composition-sensitivity finding actually means (GRN-013)

The largest disclosed weakness above — rank instability when the dominant dataset is excluded — was itself tested for a confound: removing that dataset also removes 29% of the cells, so instability could reflect sample size, not which sample. A composition-matched control re-fit the network on a *random* subsample of the same size instead of a targeted exclusion. Result: only 1 of 30 candidates shifted materially under the random control, versus 22 of 30 under the targeted exclusion. **This confirms the instability is about which sample is removed, not how many cells remain** — sharpening the original finding rather than explaining it away.

### 3.5 DepMap cohort representativeness (REG-003)

The 26 SCLC cell lines DepMap's CRISPR screen actually tested differ significantly in subtype composition from this project's own cohort (χ²=12.87; Monte Carlo exact p=0.0074). The 23 of those 26 lines with usable CCLE expression data for subtype scoring are 34.8% SCLC-N and 34.8% SCLC-A, versus the PDX cohort's 12.8% SCLC-N and 64.9% SCLC-A — DepMap over-represents SCLC-N roughly 2.7-fold and under-represents the cohort's dominant SCLC-A subtype by nearly half. This does not invalidate the measured essentiality results above, but means "essential in these 26 lines" should not be read as "representative of this cohort's majority population."

### 3.6 Molecular mechanism and literature cross-check (GRN-014)

Three candidates sit in molecular mechanisms with independent, published support, verified directly (not from memory) via PubMed/Europe PMC:

- **SOX4 directly transactivates *EZH2***, driving the repressive histone mark H3K27me3 and epithelial-to-mesenchymal transition (Tiwari et al., *Cancer Cell*, 2013).
- **ASCL1 is an established lineage oncogene** required for survival in most neuroendocrine lung cancers, acting through a 72-gene regulon including *BCL2* (Augustyn et al., *PNAS*, 2014). This project's pipeline recovered ASCL1 (network rank 7, DepMap padj=6.4×10⁻³) with no subtype label ever supplied to the model — a meaningful internal check that the method finds biologically real genes, not just statistically convenient ones.
- ***EZH2* itself is a published, PDX-validated driver of SCLC chemoresistance** specifically, via silencing of *SLFN11* (Gardner et al., *Cancer Cell*, 2017) — independent of anything this project computed.

A direct, pre-registered test asked whether this project's own network recovers the specific SOX4→EZH2 edge (EZH2 is one of the 161 target genes). **Raw result: SOX4 ranks 12th of 1,378 regulators of EZH2.** A control was run before interpreting this: SOX4's *median* rank across all 161 targets is also in the top 0.80%, essentially identical to its EZH2-specific rank. **This is reported as an honest null result** — SOX4's apparent EZH2 "regulation" is indistinguishable from its generic network centrality. The same systematic check across all 30 candidates found ASCL1 as the one exception worth noting (EZH2 rank 4th of 1,378, top 0.29%, vs. its own typical rank of top 0.98% across all 161 targets) — reported as exploratory, not confirmatory, and consistent with a separate paper describing an EZH2–ASCL1 pathway via the opposite causal direction (Murai et al., *Cell Discov*, 2015).

### 3.7 Phase 6 gate decision

The project's own pre-existing, five-condition decision rule for authorizing Phase 6 (in-silico perturbation/reprogramming modeling, including any LINCS/CMap-based drug-reversal analysis) was applied as written:

| # | Condition | Status |
|---|---|---|
| 1 | Goal A (cell-state findings) passes | True |
| 2 | Goal B has sufficiently credible evidence, per REG-005 | **False** — 0/30 candidates (Section 3.3) |
| 3 | Perturbation data/method available | **False** — no LINCS/CMap data exists in this repository |
| 4 | Storage/compute feasible | True |
| 5 | Work fits before the deadline with adequate reporting time | **Stale** — earlier drafts marked this "on track" against a 2026-11-28 target; that date has passed (today is 2026-12-20) without this condition being formally revisited, so its status should be confirmed rather than assumed true |

The rule requires all five conditions to hold; conditions 2 and 3 are definitively false regardless of condition 5's now-stale status. **Decision: NO-GO.** No perturbation, drug-reversal, or reprogramming analysis has been run or is implied as forthcoming. This is a direct, rule-driven consequence of Section 3.3's result, not a separate judgment call.

## 4. Analysis

Three distinct kinds of evidence were produced, and the central analytical discipline of this project is keeping them separate rather than merging them into one number:

1. **Relative ranking evidence** (3.2) — among these 30 genes, which has the most support, combined transparently. SOX4 leads.
2. **Absolute, falsification-oriented evidence** (3.3) — does any candidate clear every bar at once. None do. This is a real result, not a shortcoming of the report.
3. **Mechanistic plausibility evidence** (3.6) — independent of this project's own computation, is there a published reason to believe the top candidates are biologically real. For SOX4 and ASCL1, yes; for the specific SOX4→EZH2 edge inside this project's own network, no — that one test came back null, and that null result is part of the analysis, not an omission from it.

The project's single largest technical finding, across all three kinds of evidence, is that **sample composition — not model randomness — is the dominant source of instability in this network.** Seed-based refitting shows the model is highly reproducible (edge-level Pearson r=0.981). Excluding the single largest dataset degrades the ranking far more (Spearman ρ drops from 0.895 to 0.566) — and the composition-matched control (3.4) confirms this is specific to *which* sample is excluded, not how many cells are removed. This means any claim this project makes is implicitly conditioned on the specific dataset mixture used, and that condition is stated rather than hidden. This same instability is also why Section 3.7's Phase 6 gate remains NO-GO: the gate's one unmet evidentiary condition (Section 3.3's 0/30 result) is a direct downstream consequence of this composition sensitivity.

The DepMap evidence, while statistically significant for SOX4 and ASCL1, is drawn from a cell-line population that does not represent this cohort's dominant subtype (3.5). This caps how far the DepMap result can generalize, regardless of its p-value.

The literature cross-check (3.6) strengthens confidence in the pipeline's ability to recover real biology (via ASCL1, found blind to subtype) while simultaneously showing that not every plausible-sounding mechanistic story is actually present in this project's own data (the SOX4→EZH2 edge specifically). Both outcomes come from the same checking process, and reporting only the ones that "worked" would misrepresent what was actually found.

Finally, the cell-state finding that motivated this entire candidate search (3.1) is itself a mixed result, not a clean premise: cluster 7's resistance-score elevation is real and survives most robustness checks, but its *subtype-identity* call is only partially supported by the cluster's own marker genes. Any claim connecting a candidate gene to "chemoresistance-associated cell states" inherits this caveat, not just the GRN-level ones discussed above.

## 5. Conclusion

CELL-RESET identifies **SOX4 as the leading candidate regulator** of chemoresistance-associated cell states in this SCLC cohort, under a transparent, pre-committed composite evidence score combining two independent network-inference methods, an independent functional-genomics dataset, and two model-refit stability checks. This ranking is reported together with — not instead of — a stricter test showing that SOX4, like every other candidate, does not pass all five evidence criteria simultaneously, falling short specifically on sensitivity to which dataset dominates the input sample. A direct literature cross-check (GRN-014) neither confirms nor strengthens SOX4's proposed EZH2-linked mechanism inside this project's own network; that specific test is null, and is reported as null.

SOX4 is not described here as a "master regulator," a "validated regulator," or causally linked to chemoresistance. It is a computationally prioritized candidate, supported by multiple independent methods, with two clearly stated, specific, and actionable evidentiary gaps: its sensitivity to dataset composition, and the absence of a confirmed mechanistic edge in this project's own network for its most literature-plausible mechanism. That the project's own process found, disclosed, and quantified both of these gaps — rather than reporting only the positive result — is itself treated as part of what this project demonstrates, not a weakness in how it is written up.

Because REG-005's evidence standard was not met, the project's own pre-committed decision rule for Phase 6 (in-silico perturbation/drug-reversal modeling) resolves to **NO-GO** (Section 3.7). This is a planned, rule-driven stopping point, not an unfinished step: the computational portion of this project concludes with a prioritized, evidence-scored candidate list rather than a perturbation experiment, because the rule written before any result existed says that is the honest place to stop.

## 6. Limitations

- Every finding comes from a single integrated PDX cohort; no independent patient or model-system cohort has been analyzed.
- No measured drug-response phenotype (e.g., IC50/viability) exists anywhere in the data; "resistance" is a computed, marker-based score.
- DepMap is the only independent validation source used, and its cell-line population does not represent this cohort's dominant subtype.
- Composition sensitivity has been tested against exclusion of one dominant dataset, not an exhaustive leave-one-dataset-out sweep across all contributing samples.
- No perturbation, reversal, or functional validation exists for any candidate; every claim here is correlative or model-predicted, not causal or experimentally confirmed.
- The transcription-factor and target-gene panels used are curated, not genome-wide; a regulator outside either panel could not have been detected regardless of its true importance.

## 7. Future work and impact

- **Targeted validation**: CRISPR knockdown/knockout of SOX4 in an SCLC cell-line model, measuring both the proposed cell-state shift and chemotherapy response directly, would be the most direct test of this project's leading result.
- **Composition robustness**: a full leave-one-dataset-out sweep (all contributing samples, not just the largest) would clarify whether the composition sensitivity found here is specific to one dataset or a general property of this cohort.
- **Independent cohort replication**: applying the same pipeline to an independent SCLC single-cell dataset would test whether SOX4's ranking generalizes beyond this specific cohort.
- **Genome-wide panel**: extending the transcription-factor and target-gene panels beyond this project's curated set could reveal regulators invisible to the current scope.
- **Subtype-matched functional data**: generating or sourcing CRISPR essentiality data in cell lines matching this cohort's actual subtype composition would remove the representativeness gap identified in Section 3.5.
- **Broader impact**: if SOX4's role is validated functionally, it would add a specific, chromatin-mechanism-linked (via EZH2) candidate to the small set of known SCLC state-switching regulators, and — given EZH2 inhibitors already exist clinically for other cancers — could point toward a repurposing strategy for chemoresistant SCLC rather than a drug developed from scratch.
