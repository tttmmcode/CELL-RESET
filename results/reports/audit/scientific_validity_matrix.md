# Scientific Validity Matrix — CELL-RESET v8.0

Audit date: 2026-10-10. Every major scientific claim made anywhere in this project's reports, classified as: **Directly supported** / **Supported with substantial caveats** / **Exploratory hypothesis** / **Unsupported** / **Contradicted by evidence**. Evidence paths are repeated from the phase agents' verification; see `audit_evidence_index.md` for commands.

## Research question verification

The repository's actual, current research question (from `README.md`) is:

> "Do therapy-resistant cell states in SCLC arise from a conserved Core Transition Program (CTP), and can these regulatory drivers be systematically identified using integrated single-cell transcriptomics, gene regulatory networks, and functional genomics data?"

This **differs** from the question quoted in this audit's prompt ("What cellular mechanisms drive chemoresistance... which regulators can computationally reprogram resistant cells..."). The prompt's version is closer to what the project's Goal C aspires to; the repository's own README version is narrower (identification of a conserved program, not explicitly claiming reprogramming capability in the question itself, though the Hypothesis section below it does invoke "reproducible... regulators"). **Neither version is being silently replaced here** — this matrix evaluates claims against both, and flags where either framing exceeds current evidence.

## Goal A — Characterize treatment-associated / putative-resistance transcriptional states

| Claim | Classification | Evidence | Caveat/correction needed |
|---|---|---|---|
| Integrated atlas: 121,227 cells × 9,306 genes, 2,000 HVGs, Harmony-corrected | **Directly supported** | Direct h5py read of `integrated.h5ad`/`annotated.h5ad`; 3 independent sources agree | None |
| 10 Leiden clusters at resolution 0.8 is a defensible clustering choice | **Directly supported** | `clustering.py`'s documented resolution-selection rule (robustness plateau, not raw silhouette argmax); reported in `annotation_report.json` | Resolution choice is a modeling decision, not a ground truth — appropriately presented as such |
| Cluster 7 shows elevated malignant-only resistance score (0.315 SD) and drug-exposure enrichment (27.3% vs. ~19% baseline) | **Directly supported** | `cluster5_vs_cluster7.json`, independently re-verified | "Resistance score" is a computed marker-based composite, not a measured phenotype — this distinction is already maintained in the code's OBSERVED/COMPUTED/INFERRED tagging scheme and must be preserved in the final report |
| Cluster 7 robust to VIM removal, threshold perturbation, malignant-only restriction, leave-one-sample-out | **Supported with substantial caveats** | Resistance-score rank does survive VIM removal (drops to rank 2); but subtype-identity rank collapses 1→10 under the same perturbation (DEF-002); and 3 of the underlying robustness tests still use the pre-fix all-cells averaging (DEF-001) | Re-run after ANNOT-004/005/006 land; report the VIM-removal caveat explicitly for subtype identity |
| Cluster 7 is "dominant subtype SCLC-Y" | **Supported with substantial caveats** | SCLC-Y gene-set score is elevated, but the cluster's own top-30 differential genes are ribosomal/ubiquitin, not SCLC-Y markers (DEF-005) | Soften language; report both findings |
| Cluster 5 resembles a dissociation-induced stress artifact (FOS/JUN/JUNB/FOSB/EGR1/ATF3/HSP panel), not drug-exposure-associated biology | **Directly supported** | Markers verified directly; 8.9% drug exposure (below baseline); literature-grounded artifact flag (van den Brink et al. 2017) correctly cited as a flag, not a certainty | None — this is one of the project's strongest, most carefully-reasoned findings |
| Cluster 5 and Cluster 7 are transcriptionally distinct, non-overlapping states | **Directly supported** | 0 shared top-30 markers; PAGA connectivity rank 20/45 | None |
| Project's automated `priority_ranking` identifies cluster 5 (not 7) as top priority | **Contradicted relative to the headline narrative** | `annotation_report.json: priority_ranking[0]` = cluster 5 (DEF-004) | Must be reconciled (ANNOT-009) before final report — cannot both claim cluster 7 as the headline finding and leave the pipeline's own ranking disagreeing, unexplained |
| Pseudotime places Cluster 7 as most distal from two independently-chosen roots | **Directly supported** | Verified exact in `trajectory_report.json` under both roots | None |
| Root choice materially affects overall cluster ordering (ρ=-0.259) | **Directly supported, narrow basis** | Exact value verified | Based on n=2 roots (DEF-024) — sufficient to support "not root-invariant," thin for a general "root-sensitive" characterization |
| PAGA does not support a direct root→Cluster-7 or root→Cluster-5 transition | **Directly supported (negative result, correctly preserved)** | Strongest edge 3↔4 (0.540); all root/7/5 edges below top quartile | None — this is a genuine strength: the project reports a negative result rather than suppressing it |
| Late-pseudotime genes enriched for DDR/HR pathway members (CHEK1, BRCA1, BRCA2, BRIP1) | **Exploratory hypothesis** | Verified present in `late_pseudotime_genes`, computed at pseudobulk resolution (avoiding pseudoreplication) | Correctly labeled "mechanistically plausible, not proof" in the existing report — keep that framing |
| Cells "transition" from a naive to a resistant state over time | **Unsupported as a directional/causal claim** | No RNA velocity exists (confirmed absent, not fabricated); PAGA does not support directionality; pseudotime is not biological time | Any such language in the README or final report must be removed or explicitly hedged as "association along a computed pseudotime axis, not a demonstrated temporal transition" |

## Goal B — Infer, prioritize, and validate candidate regulators

| Claim | Classification | Evidence | Caveat/correction needed |
|---|---|---|---|
| A real GRN was inferred (221,831 TF→target edges, 1,378 regulators, 161 targets) | **Directly supported** | Row count, header, content, and exact summary-statistic values all independently verified against `grn_network_edges.csv`/`grn_pipeline_summary.json` | None — this is genuinely executed, not fabricated |
| GENIE3-equivalent (ExtraTrees) is a legitimate substitute for GRNBoost2 given the environment incompatibility | **Supported with caveats** | Both are tree-ensemble-importance methods in the GENIE3/GRNBoost2 family; pySCENIC natively supports a GENIE3 backend | This is the project's own methodological judgment, not an independently peer-reviewed equivalence claim for this specific use — state as "a documented, scientifically-motivated substitution," not as unquestionably equivalent |
| The network's degree/centrality statistics discriminate meaningful regulators | **Contradicted by the project's own QC** | `network_qc.py` confirms out-degree is uniform (160-161 for nearly all regulators) — DEF-006 | No regulator ranking should be described as validated by network topology until GRN-004 (pruning) is complete |
| 27% of top-centrality "regulators" are dissociation-stress artifact genes | **Directly supported** | Exact overlap (8/30) verified; this mirrors the Cluster 5 finding at the network level | None — another genuine strength: an actively tested, quantified confound, not an assumed one |
| HES6 shows FDR-corrected, SCLC-selective CRISPR essentiality (padj=1.3e-5) and is not a dissociation-stress gene | **Directly supported, exploratory as a regulator claim** | Exact value verified in `candidate_analysis.json` | Essentiality ≠ regulatory causality for resistance specifically — HES6 is a defensible discovery-stage candidate, not a validated "master regulator"; no claim beyond "discovery-stage" is currently justified |
| KLF6 and FOS show DepMap significance | **Supported with substantial caveats** | Verified, but both are dissociation-stress-panel genes | Cannot currently distinguish their DepMap signal from general stress/fitness essentiality unrelated to resistance specifically |
| ASCL1 (the field's most-cited SCLC lineage TF) shows no selective essentiality in this DepMap cohort | **Directly supported (honest negative finding)** | Verified exact (padj=0.673) | Correctly reported as a negative finding relative to literature expectation, not suppressed — a genuine strength |
| Any candidate regulator here is a validated "master regulator" of chemoresistance | **Unsupported** | No network pruning, no stability testing, no confounder testing beyond dissociation-stress, no external cohort validation has occurred | Must not be stated in the final report; "discovery-stage candidate" is the correct, current ceiling of claim |
| DepMap validation of candidates is non-circular | **Directly supported** | `depmap_validation.py`'s own docstring explicitly orders validation after candidate nomination; SCLC-line identification (exact `Subtype` match) is independent of this study's own clustering | None |
| DepMap SCLC lines are representative of this PDX cohort's subtype composition | **Unable to verify — not yet checked (REG-003)** | No cross-reference between DepMap line subtypes and PDX cohort subtype calls exists yet | Must be checked before treating DepMap validation as representative, not just non-circular |

## Goal C — Nominate interventions toward a therapy-sensitive state ("reprogramming")

| Claim | Classification | Evidence | Caveat/correction needed |
|---|---|---|---|
| A computational reprogramming/signature-reversal analysis exists | **Unsupported — confirmed absent** | `cellreset/ctp/*.py` (0 bytes), `cellreset/perturbation.py` (0 bytes), no LINCS/L1000/CMap data anywhere, no reversal/distance code found by repo-wide search | Do not describe any part of this project as having performed or validated reprogramming |
| Any specific compound or intervention is supported by this project's data | **Unsupported — confirmed absent** | No compound is nominated anywhere in code or reports | Do not introduce one without PERT-001/002/003 explicitly authorizing and completing the minimal signature-distance analysis, and even then, label it speculative |
| A resistant-state and a therapy-sensitive reference signature have been defined | **Unsupported — confirmed absent** | No such definitions exist in code | PERT-002 would be the first time this exists, contingent on the Phase 6 go/no-go decision |

## Cross-cutting claims

| Claim | Classification | Evidence |
|---|---|---|
| 217/217 tests passing | **Directly supported** | Re-executed fresh this audit (333.9s, exit code 0) |
| Prior "202/202" test count | **Verified but outdated** | True at the time it was reported (before the 15 GRN tests were added in the Phase-5 commit); not a discrepancy, just a stale snapshot |
| The project lacks IC50/viability measurements, lineage tracing, and matched pre/post-relapse observations | **Partially verified — nuance found this audit** | IC50/viability and lineage tracing are confirmed absent (no such data type exists anywhere in `data/`). A same-cell-line naive-vs-treated comparison does exist (`resistance.py:165-189`, paired by `cell_line` across different `treatment_class` samples) — this is the closest available approximation to a matched comparison, but it is cross-sectional (different samples/timepoints from the same PDX line under different conditions), not longitudinal single-tumor pre/post-relapse tracking. The original claim is correct in substance but should be stated with this nuance rather than as a flat absence. |
| `results/` is entirely untracked in git | **Verified current** | `git ls-files results/` = empty; `.gitignore:39` |
| Disk free space ≈10GB | **Verified current, worse than prior report's ~18GB** | `df -h` this session |

## Summary: claim ceiling for the final report

The strongest claim this project's current evidence actually supports is approximately: *"Cluster 7 is a transcriptionally distinct, malignant-cell-enriched population with an elevated computed resistance-marker score and drug-exposure enrichment relative to cohort baseline, not directly connected to a tested pseudotime root by PAGA; HES6 is a discovery-stage candidate regulator with non-circular, FDR-corrected DepMap functional support, distinguished from a dissociation-stress artifact that confounds most of the network's other top-ranked genes."* Anything beyond this — a validated master regulator, a demonstrated transition, or a reprogramming result — is not currently supported and should not appear in the final report's conclusions without new evidence this audit did not find.
