# Scientific Risk Register — CELL-RESET v8.0

Audit date: 2026-10-10. Ranked by (1) threat to scientific validity, (2) impact on the final contribution, (3) cost to resolve. "Owner/action" assumes a single-person (student) project with Claude Code as an assistant; "decision deadline" is calendar-dated against the 2026-12-31 hard deadline.

## Overclaiming / framing risks

| # | Risk | Prob. | Impact | Detection method | Mitigation | Decision deadline |
|---|---|---|---|---|---|---|
| R1 | Final report implies "master regulator identified" or "reprogramming demonstrated" when evidence only supports "one discovery-stage candidate (HES6) with non-circular DepMap support" | Medium | **Critical** — single biggest way this project could be scientifically indefensible under judge questioning | Re-read final manuscript language line-by-line against phase_status_matrix.md before freeze | Lock report language to the hedged vocabulary already used in `final_phase5_report.md` (DISCOVERY-STAGE ONLY, TIER 2/3, not validated) | Nov 15 (lock claim-language template) and Dec 24 (final audit) |
| R2 | README's pitch ("Core Transition Program," "temporal transitions," LINCS/pySCENIC as if routine) oversells relative to what Phase 4–6 actually found/built | High (already true today) | Medium — a judge who reads the README before the report will anchor on an inflated framing | Direct comparison, already done this audit | Rewrite README to match actual phase statuses before Nov 1 | Nov 1 |
| R3 | Drug exposure (a metadata label) gets described as "resistance" without the "putative/inferred" qualifier in some downstream figure or caption | Low (code is currently well-hedged) | High if it happens — directly violates governing principle #11 | Grep final figures/captions for "resistant" vs. "drug-exposed" before freeze | Standardize terminology; one glossary paragraph in final report | Dec 10 (freeze) |

## Statistical / methodological risks

| # | Risk | Prob. | Impact | Detection method | Mitigation | Decision deadline |
|---|---|---|---|---|---|---|
| R4 | GRN network remains unpruned (161/161 out-degree); any regulator ranking cited downstream inherits this limitation | Certain (confirmed current state) | **Critical** — blocks Gate C and all of Phase 6 | Already detected: `network_qc.py` output | Implement top-K-per-target pruning in `network_qc.py`/`candidate_scoring.py`, re-score candidates | Nov 7 |
| R5 | Resistance-score averaging bug (all-cells vs. malignant-only) was fixed in `discovery.py` but **not** in `circularity.py` or `sensitivity.py` — some published robustness numbers (VIM-removal, threshold sensitivity) may rest on the unfixed, inflated all-cells average | High (confirmed present) | High — undermines the "robust to VIM removal" claim's internal consistency | Confirmed this audit via code read + `rigor_report.json` cross-check | Patch both modules to use the malignant-only mean, re-run the affected sensitivity analyses, diff old vs. new numbers | Oct 24 |
| R6 | Cluster 7's "dominant SCLC-Y subtype" label is driven by a separate marker-scoring pass, not by the cluster's own top differential genes (which are ribosomal/ubiquitin) — subtype identity may be weaker than resistance-score ranking implies | Medium | High — if a judge asks "what distinguishes cluster 7 biologically," the honest answer is currently "elevated resistance score + high translation," not "SCLC-Y" | Confirmed this audit, unaddressed in any existing report | Explicitly report both findings side by side; soften "dominant subtype SCLC-Y" to "SCLC-Y score elevated, but top differential genes are translation/ribosome-associated" | Nov 15 |
| R7 | Pipeline's own automated priority ranking names cluster 5 (dissociation-artifact-flagged) as #1, contradicting the cluster-7 headline narrative | Confirmed present | Medium-High — an internal contradiction a reviewer could easily surface | Already self-disclosed in `validation_report.md`, never resolved | Revise `priority_score` formula to down-weight dissociation-stress-flagged clusters, or explicitly document the override rationale in the final report | Nov 15 |
| R8 | Only 2 independently-derived pseudotime roots tested; "root-sensitive" conclusion generalizes from n=2 | Confirmed present | Medium — weakens, doesn't invalidate, Phase 4's negative result | Code inspection (`pipeline.py:86`) | Either add 1-2 more root criteria (cheap, reuses existing pipeline) or explicitly caveat "based on 2 roots" in final report | Nov 21 (optional) / Dec 10 (caveat, mandatory) |
| R9 | Multiple-testing correction exists for DepMap tests (BH-FDR, 15 candidates) but has not been extended to any future larger candidate set if the target panel expands | Low now, grows with scope | Medium | Will need re-check whenever candidate list changes | Re-apply BH-FDR correction over the full tested set at time of any rerun | Ongoing / Nov 7 |
| R10 | `phase4_final_report.{md,json}` have no generating script — manually assembled, not pipeline output | Confirmed present | Low-Medium — reproducibility gap, not a correctness problem (numbers verified to match source JSON) | Code search, no script found | Either write a small `assemble_phase4_report.py` or explicitly label the report as "hand-assembled from trajectory_report.json + cluster5_vs_cluster7.json" | Nov 21 |
| R11 | Pseudobulk sample sizes (7–24 replicates per comparison group) are adequate to run DESeq2 but not to claim population-level generalizability | Confirmed present, inherent to data | Medium, cannot be fixed without new data | N/A — structural | State explicitly as a limitation; do not claim generalization beyond this cohort | Dec 10 (final report language) |

## Confounding / circularity risks

| # | Risk | Prob. | Impact | Detection method | Mitigation | Decision deadline |
|---|---|---|---|---|---|---|
| R12 | Dissociation-stress artifact (FOS/JUN/JUNB/FOSB/ATF3/EGR1/KLF4/KLF6) contaminates both Cluster 5's marker signature AND 27% of Phase 5's top network-centrality regulators | Confirmed present | High, but **already being actively tested and reported**, which is a strength, not purely a weakness | Quantified in both `cluster5_vs_cluster7.json` and `final_phase5_report.md` | Continue excluding/flagging stress-panel genes from "candidate regulator" status; consider testing whether the artifact also partially contaminates clusters other than 5 (explicitly scoped as not yet done) | Nov 7 |
| R13 | Treatment/drug-exposure variable is encoded only implicitly via `dataset_name` string matching, not an explicit structured column — risk of silent miscoding if a new dataset is added later | Medium | Medium | Confirmed this audit (Phase 1 agent) | Materialize an explicit `treatment_class` obs column with a documented mapping table | Oct 24 |
| R14 | Treatment, cell type, and dataset-of-origin may be confounded (e.g., a given treatment condition exists in only one source dataset), inflating apparent treatment-associated signal | Unverified either way | High if true | Not yet checked — requires a 2-way table of dataset_name × treatment_class × leiden cluster | Build and inspect this confound table (cheap, uses existing metadata) | Oct 24 |
| R15 | DepMap SCLC cell lines (26 with CRISPR data) may not represent the same molecular subtypes present in this PDX cohort — functional validation could be testing a different population than the one scored in Phase 3 | Medium | High — this is the circularity/representativeness question underlying all of Phase 5's validation claims | Not yet checked — would require cross-referencing DepMap subtype labels against the PDX cohort's SCLC-A/N/P/Y subtype calls | Compare DepMap line subtype distribution to PDX subtype distribution; report overlap/mismatch explicitly | Nov 7 |
| R16 | GENIE3-equivalent substitution for GRNBoost2 is defended as "not a downgrade," but this is the project's own judgment, not an independent methodological citation check | Low-Medium | Medium | This audit's agents flagged it as a judgment call | One paragraph in the final report citing Huynh-Thu et al. 2010 and pySCENIC's own documented GENIE3 backend support (already partially done in `final_phase5_report.md`) | Nov 15 |

## Technical / reproducibility risks

| # | Risk | Prob. | Impact | Detection method | Mitigation | Decision deadline |
|---|---|---|---|---|---|---|
| R17 | **Entire `results/` directory (all report JSON/MD, logs, figures) is `.gitignore`d and untracked** — a fresh clone of this repo has none of the evidence this audit or any prior report relies on | Confirmed present | **Critical for archival/ISEF-reproducibility review** | `.gitignore:39`, `git ls-files results/` = empty | Carve an exception in `.gitignore` for `results/reports/` (small text files only; keep `results/logs`/large figures ignored if needed for size), commit the reports | **Oct 17** — fix before any further work accumulates untracked |
| R18 | Free disk space is 10GB/237GB (96% used), down from ~18GB two months ago, trend not attributable to this project | Confirmed present | **Critical** — blocks any larger-scale rerun or new download; risk of disk-full mid-run corrupting outputs | `df -h` this audit | Investigate non-project disk usage; do not attempt any download or full-scale GRN run until free space is confirmed stable and >20GB | **Immediately, before Gate B rerun** |
| R19 | `arboreto`/`dask`/`distributed`/`bokeh`/`pyarrow` (~150-300MB) remain installed despite being superseded by the native GENIE3-equivalent, and are not declared in any dependency manifest | Confirmed present | Low-Medium (disk + reproducibility-from-manifest gap) | Technical audit agent | Uninstall, or explicitly pin in requirements.txt if kept for future arboreto revisit | Oct 24 |
| R20 | `project_structure.txt` (112KB) is stale, predates the Phase 3/4 subpackage refactor — actively misleading if consulted as documentation | Confirmed present | Low | Technical audit agent | Regenerate or delete | Oct 24 |
| R21 | Ingestion run that actually produced current `data/processed/single_cell/*` has no matching complete log (existing ingestion logs are 3-line, wrong-version stubs from a month earlier) | Confirmed present | Medium — a reproducibility/traceability gap for Phase 1 specifically | Phase 1 agent, log timestamp cross-check | Re-run ingestion with full logging once, confirm it reproduces the same per-sample counts, archive the log | Oct 31 |
| R22 | 4 zero-byte legacy root-level modules (`cellreset/preprocessing.py`, `optimization.py`, `perturbation.py`, `visualization.py`) shadow/coexist with real subpackages of similar names | Confirmed present | Low (clutter, not correctness) | Technical audit agent | Delete, pending confirmation none are imported (grep already shows none are) | Low priority, any time before Dec 10 |

## Storage risk detail

| # | Risk | Prob. | Impact | Mitigation | Decision deadline |
|---|---|---|---|---|---|
| R23 | ~800MB duplicated between `data/raw/{CCLE_expression,CRISPRGeneEffect}.csv` and `data/processed/reference/` copies | Confirmed present | Low-Medium (disk only) | Flag for human review; do not delete without authorization | Any time |
| R24 | `data/processed/Raw.h5ad` (217MB), confirmed superseded/unrelated to the real integrated object | Confirmed present | Low (disk only) | Flag for human review; do not delete without authorization | Any time |

## Overall top 5 by combined severity

1. **R4** — unpruned GRN network (blocks Phase 5 Gate E and all of Phase 6).
2. **R18** — 10GB free disk (blocks any scale-up or new download; operational risk to the whole remaining schedule).
3. **R17** — `results/` untracked in git (archival/reproducibility risk to the entire project's evidence base).
4. **R1** — overclaiming in the final narrative (the single most judge-visible failure mode).
5. **R5** — averaging-bug fix not propagated to `circularity.py`/`sensitivity.py` (undermines a specific, already-published robustness claim).
