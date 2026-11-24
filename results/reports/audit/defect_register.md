# Defect Register — CELL-RESET v8.0

Audit date: 2026-10-10. 31 confirmed defects. All were verified directly against code, data, logs, or git history (see `audit_evidence_index.md` for commands run); none are invented or restated uncritically from a prior report. Severity: **Critical** (blocks project completion or invalidates a headline claim) / **High** / **Medium** / **Low** / **Informational**. Confidence reflects how directly each defect was observed (Confirmed = read the exact code/data; Suspected = inferred from indirect evidence).

---

### DEF-001 — Resistance-score focal-cluster selection uses an unfiltered (all-cells) mean in three modules, not the malignant-only mean — **RESOLVED 2026-10-10/11**
- **Category**: Software correctness / Scientific correctness (pseudoreplication-adjacent)
- **Severity**: High | **Confidence**: Confirmed (read all four sites directly)
- **Evidence**: `cellreset/validation/circularity.py:119`, `cellreset/validation/sensitivity.py:90`, `cellreset/validation/pipeline.py:82` all compute `adata.obs.groupby(cluster_key)["resistance_score"].mean().idxmax()` — unfiltered. By contrast, `cellreset/annotation/discovery.py:125` and `cellreset/trajectory/pipeline.py:75-76` correctly pre-filter to `is_malignant` before the same groupby.
- **Reproduction**: `grep -n 'groupby.*resistance_score.*mean' cellreset/ -r` and inspect each call site's preceding lines for an `is_malignant` filter.
- **Expected behavior**: every module that selects a "focal cluster" by resistance score should use the same, malignant-only definition established as correct in commit `961b247`.
- **Actual behavior**: 3 of 5 call sites still use the pre-fix, all-cells definition.
- **Root cause**: the bug fix (commit `961b247`) was applied to `discovery.py` only; the fix was never propagated to sibling modules computing the identical statistic.
- **Scientific consequence**: in the current data, the all-cells mean happens to still select cluster 7 as focal in each case (confirmed: cluster 7's all-cells mean, 0.786, is also the cluster-wise maximum), so the *headline conclusion is not currently flipped*. But `validation/pipeline.py:82`'s use is the most consequential — it selects the focal cluster for the actual pseudobulk DE comparison (`cluster{focal_cluster}_vs_other_malignant`), and there is no guarantee the two definitions will always agree on future reruns or dataset changes.
- **Downstream features affected**: ANNOT-004, ANNOT-005, ANNOT-006, STAT-002, STAT-003.
- **Fix**: replace `adata.obs.groupby(...)` with `adata.obs[adata.obs["is_malignant"]].groupby(...)` at all three sites; add a regression test per module analogous to `test_discovery.py::test_mean_resistance_score_excludes_non_malignant_cells`; re-run the three affected analyses (VIM-removal circularity test, threshold-sensitivity sweep, pseudobulk DE suite) and diff old vs. new numbers in a short addendum.
- **Test to verify fix**: a planted-synthetic test with a majority-non-malignant cluster whose all-cells mean and malignant-only mean would select *different* clusters as focal — asserting the malignant-only cluster is selected.
- **Estimated repair effort**: 7 hours total across 3 sites (2h + 2h + 3h, the last being larger because it also requires re-running pseudobulk DE).
- **Deadline**: 2026-10-16. **Blocks project completion**: No, but blocks treating the related robustness claims as fully reconciled.

- **RESOLUTION (2026-10-10/11)**: Fixed at all three sites via a new shared helper, `cellreset/validation/cluster_selection.py::select_focal_cluster_by_malignant_resistance`, imported into `circularity.py`, `sensitivity.py`, and `pipeline.py` in place of each inline `adata.obs.groupby(...)["resistance_score"].mean().idxmax()`. `circularity.py` required a second, deeper fix beyond the one-line focal-cluster selection: its per-variant `by_cluster` means (feeding every `per_variant[...]` statistic, not just the focal-cluster lookup) were ALSO computed over all cells, not just malignant ones — the same root cause with a larger surface area in that file specifically. 10 new regression tests added (`test_cluster_selection.py` x7, one each in `test_circularity.py`/`test_sensitivity.py`/new `test_pipeline.py`), each verified to **fail against the pre-fix code** (via a controlled `git stash` of just the 3 source fixes) and **pass against the fix** — not just written to look plausible. Full suite: 227/227 passing (217 + 10 new).
- **Recompute outcome**: the full Phase 3 rigor/validation pipeline was re-run against real data (`annotated.h5ad`, same as before) and the corrected output preserved at `results/reports/validation_postfix_2026-10-10/rigor_report.json` (original `rigor_report.json` left untouched for comparison). **Cluster 7 remains the focal/top-ranked cluster in all three modules** — the fix did not change *which* cluster is selected; pseudobulk DE gene counts are byte-identical (635/731/107 significant genes) and the threshold-sensitivity enrichment-ratio range is unchanged, since focal-cluster identity didn't change in those two modules. **However, the circularity (VIM-removal) verdict flipped from `survives_all_variants: True` to `False`**: under the corrected malignant-only calculation, cluster 7's resistance rank drops from 2nd (pre-fix, incorrectly "passing" the top-2 cutoff) to 3rd (post-fix, correctly failing it) under variants C/D (VIM removed from the emt_plasticity component). This means the project's prior claim that cluster 7's resistance signal "survived VIM removal" was itself a downstream consequence of this bug and is no longer accurate as stated — see the dated correction appended to `results/reports/validation/validation_report.md` and the updated `scientific_validity_matrix.md`.
- **Outcome**: `fixed` (code + tests). The bug fix itself is unconditionally correct; its scientific consequence (the VIM-removal verdict flip) is a genuine new finding, not a regression, and has been propagated to the scientific-validity documentation rather than left implicit in a JSON diff.

### DEF-002 — "Robust to VIM removal" claim is true for resistance-score rank but not for SCLC-Y subtype-identity rank
- **Category**: Scientific correctness (overclaiming/incomplete caveat)
- **Severity**: Medium | **Confidence**: Confirmed
- **Evidence**: `rigor_report.json: per_variant.B_vim_removed_from_SCLCY.focal_cluster_sclc_y_rank=10` (vs. rank 1 with VIM included); `validation_report.md:71`'s "robust to VIM removal" framing addresses only the resistance-score result.
- **Reproduction**: compare `cluster5_vs_cluster7.json`'s resistance-rank-under-VIM-removal result against `rigor_report.json`'s SCLC-Y-rank-under-VIM-removal result.
- **Root cause**: two different "robustness" questions (resistance ranking vs. subtype ranking) were tested but reported as if they were one finding.
- **Scientific consequence**: Cluster 7's SCLC-Y subtype identity is substantially less secure than the headline framing implies.
- **Downstream features**: ANNOT-008.
- **Fix**: state both results explicitly and separately in the final report; do not use "robust to VIM removal" as an unqualified descriptor of Cluster 7.
- **Verification**: manual review of final report language against both JSON sources.
- **Effort**: 3 hours. **Deadline**: 2026-11-07. **Blocks completion**: No.

### DEF-003 — Inconsistent evidentiary standard between Cluster 5 ("extremely stable") and Cluster 7 ("robust") leave-one-out framing
- **Category**: Scientific correctness (communication)
- **Severity**: Low-Medium | **Confidence**: Confirmed
- **Evidence**: Cluster 5 LOO: `max_abs_delta=0.0267`/`full_mean=0.0559` = 47.8% relative swing. Cluster 7 LOO: `max_abs_delta=0.1211`/`full_mean=0.3147` = 38.5%. `validation_report.md:33-35` calls Cluster 5 "extremely stable" (true in absolute terms) while treating Cluster 7's larger absolute-but-smaller-relative swing as the benchmark for "robust."
- **Root cause**: no single normalization convention (absolute vs. relative delta) was fixed before writing the narrative.
- **Fix**: report both clusters' LOO stability on the same (relative-to-baseline) basis in the final write-up; `cluster_comparison.py` itself computes correctly, this is a reporting-language issue only.
- **Effort**: 1 hour (writing only). **Deadline**: 2026-12-09. **Blocks completion**: No.

### DEF-004 — Automated `priority_score` ranking contradicts the Cluster 7 headline narrative
- **Category**: Scientific correctness (internal inconsistency)
- **Severity**: Medium-High | **Confidence**: Confirmed
- **Evidence**: `annotation_report.json: part9_biological_discovery.priority_ranking[0]` = cluster 5 (score 1.822) vs. cluster 7 (1.416). `validation_report.md:60-80` already acknowledges this but no code change followed.
- **Root cause**: `priority_score`'s composite formula (in `discovery.py`) weights NE-indeterminate/hybrid fractions in a way that favors cluster 5 regardless of the dissociation-stress flag.
- **Scientific consequence**: the pipeline's own automated output currently disagrees with the project's stated headline finding unless a human overrides it — a defensibility risk if a judge runs the pipeline and gets a different "top cluster" than the one in the report.
- **Downstream features**: ANNOT-009.
- **Fix**: either down-weight dissociation-stress-flagged clusters in the formula (requires a documented rationale for the new weighting) or keep the formula and explicitly document, in the report itself, why cluster 7 is prioritized despite not being `priority_ranking[0]`.
- **Effort**: 4 hours (formula revision + re-run + report language) or 1 hour (documentation-only path). **Deadline**: 2026-11-07. **Blocks completion**: No, but should not ship unresolved and undocumented.

### DEF-005 — Cluster 7's "dominant subtype SCLC-Y" label is not supported by its own top differential marker genes
- **Category**: Scientific correctness (interpretation)
- **Severity**: Medium | **Confidence**: Confirmed
- **Evidence**: Cluster 7's actual top-30 markers are ribosomal-protein/ubiquitin genes (RPL/RPS/UBB/UBA52/UBC/FAU); YAP1/WWTR1/VIM do not appear. The SCLC-Y label comes from a separate marker-*scoring* pass (gene-set score), not from differential expression.
- **Root cause**: subtype assignment and top-marker reporting are two different computations that were never cross-checked against each other.
- **Fix**: report both facts side by side; soften language to "elevated SCLC-Y gene-set score; however, the cluster's own top differential genes are translation/ribosome-associated, not classical SCLC-Y markers."
- **Effort**: 3 hours (investigation + write-up). **Deadline**: 2026-11-07. **Blocks completion**: No.

### DEF-006 — GRN network is fully dense (no top-K pruning); degree/centrality-based ranking is currently uninformative — **RESOLVED 2026-10-11**
- **Category**: Scientific correctness / Software correctness
- **Severity**: Critical | **Confidence**: Confirmed
- **Evidence**: `network_qc.py` output: regulator out-degree `{min:160, median:161, max:161}` across 1,378 regulators and 161 targets — confirms every TF nominally "regulates" nearly every target.
- **Reproduction**: `python -c` loading `grn_network_edges.csv`, group by TF, count non-null targets — reproduces the same ~161 for nearly all TFs.
- **Root cause**: `ExtraTreesRegressor.feature_importances_` rarely assigns exact zero to any feature when `max_features="sqrt"` samples across many trees; no top-K-per-target pruning step was added after switching from GRNBoost2 (which has this built in) to the native implementation.
- **Scientific consequence**: "number of targets" is not currently a discriminating criterion for any candidate; only `summed_importance` is currently meaningful (already correctly used for ranking — see GRN-006, not a defect). Any future network-topology-based claim (hub genes, module structure) is blocked until this is fixed.
- **Downstream features**: GRN-004 (the fix itself), REG-004, REG-005, Gate C of the deadline plan, and all of Phase 6.
- **Fix**: implement top-K-per-target pruning (e.g., retain each target's top 10-20 regulators by importance) in `network_qc.py`/`candidate_scoring.py`, with the K value and its rationale documented; keep the original unpruned network file unchanged on disk; add tests for tied edge weights and for TFs absent from a given target's top-K.
- **Test to verify fix**: assert the pruned network's out-degree distribution is non-uniform and that known highly-specific TF-target pairs survive pruning while diffuse low-importance edges are dropped.
- **Effort**: 8 hours. **Deadline**: 2026-10-26. **Blocks project completion**: Effectively yes for any claim resting on network topology or for Phase 6 to proceed credibly.
- **RESOLUTION (2026-10-11)**: Implemented `cellreset/grn/pruning.py::prune_top_k_per_target` (top-K-per-target, chosen over global top-K because each target's `feature_importances_` are normalized by sklearn to sum to 1.0 and are therefore comparable only within a target's own regression, not across targets — see `PruningConfig`'s docstring). K=20 selected after a sensitivity sweep over K∈{10,15,20,30} confirmed HES6's rank is stable (11-13) across the whole range. The chosen pruned network's `dense_network_warning` flag (from `network_qc.summarize_network`) is confirmed `False`, versus `True` for the original. 13 new regression tests (`tests/grn/test_pruning.py`) cover deterministic tie-breaking, reproducibility, self-edge/duplicate/non-finite-weight cleaning, empty input, invalid parameters, and coverage accounting. Original `grn_network_edges.csv` untouched; pruned output written to `grn_network_edges_pruned_top20.csv`. A cross-method robustness check (percentile-per-target pruning) and a parameter-sensitivity sweep both corroborate the K=20 ranking (~80% top-30 overlap, Spearman ρ=0.51-0.65 vs. the unpruned baseline and vs. the alternative method respectively). Full detail: `results/reports/grn/phase3_grn_pruning_report_2026-10-11.md`.
- **Outcome**: `fixed` (code + tests + real-data recompute). **Caveat carried forward, not resolved by this fix**: FOS/JUN/JUNB (known dissociation-stress-response genes, DEF-002/the project's own prior 27%-dissociation-stress-gene finding) remain the top-3 pruned-network regulators by summed importance — pruning fixes degree/centrality-meaninglessness, it does not test for or clear the dissociation-stress confound (GRN-007, still `NOT_STARTED`).

### DEF-034 — `run_grn_candidate_analysis.py` passed the same merged gene set as BOTH "independent" DE and trajectory evidence, making the two evidence columns identical by construction — **RESOLVED 2026-10-11**
- **Category**: Software correctness / Scientific correctness (circularity)
- **Severity**: Medium-High | **Confidence**: Confirmed
- **Evidence**: existing `results/reports/grn/candidate_analysis.json`: every candidate's `independent_de_evidence.n_targets_overlapping_de_hits` equals its `independent_trajectory_evidence.n_targets_overlapping_trajectory_genes` equals its own `n_targets` exactly (e.g. HES6: 161/161/161) — mathematically guaranteed, not a coincidental finding, because `scripts/run_grn_candidate_analysis.py` (pre-fix) passed `de_evidence_genes=set(priority_genes)` and `trajectory_evidence_genes=set(priority_genes)` — the identical, fully-merged target-gene panel for both arguments.
- **Root cause**: `priority_targets.py`'s `build_priority_target_genes()` only ever returned the fully-merged gene list; the calling script had no way to request the DE-specific or trajectory-specific subsets individually, so it fell back to passing the merged set to both.
- **Scientific consequence**: the existing `candidate_analysis.json`'s two "independent evidence" columns carried zero discriminating information for any candidate — a candidate's own `n_targets` mechanically determined both column values. This does not affect `network_evidence` (summed importance, used for the actual ranking) or `validation_score`/`stability_score` (both correctly `null`, unaffected).
- **Fix**: `priority_targets.py` now additionally exposes `provenance["gene_sets_by_source"]` (additive, non-breaking); `run_grn_candidate_analysis.py` updated to pass the DE-specific (`cluster5_vs_7_pseudobulk_de_top`) and trajectory-specific (`trajectory_associated_genes`) sets separately going forward. New test `test_build_priority_target_genes_exposes_distinct_gene_sets_by_source` added.
- **Verification**: re-scored candidates on the pruned network using the corrected wiring (`grn_pruning_report_2026-10-11.json`) — HES6's overlap counts changed from the mechanical 161/161/161 to genuinely discriminating 7/78 (DE) and 20/78 (trajectory), confirming the fix produces materially different, non-trivial output rather than a cosmetic change.
- **Not resolved by this fix**: both evidence subsets remain subsets of the network's own 161-gene target panel by construction (a separate, deeper, documented limitation — see `priority_targets.py`'s module docstring and the Phase 3 report §1a).
- **Outcome**: `fixed`. The original `candidate_analysis.json` was left untouched (historical, pre-fix record); the corrected re-scoring lives in the new, separately-dated pruning report.

### DEF-007 — GRN Gate D full-scale run reproducibility not independently re-confirmed
- **Category**: Reproducibility
- **Severity**: Medium | **Confidence**: Confirmed (self-disclosed in `final_phase5_report.md` §20, confirmed present via file timestamps — only one Gate D run exists)
- **Evidence**: determinism verified only at smoke-test scale (20-gene/100-cell); the actual 2,141-cell/1,512-gene run was executed once.
- **Root cause**: time budget in the prior session; each run costs ~51 minutes.
- **Fix**: re-run with the same seed and inputs; compare edge sets and importance correlation (target >0.9, matching the smoke-test precedent).
- **Effort**: ~1 hour active (mostly wait time ~51 min compute). **Deadline**: 2026-10-26 (bundle with DEF-006's rerun). **Blocks completion**: No, but should precede citing any specific edge weight as final.

### DEF-008 — `depmap_validation.py` field name changed after the run that produced `candidate_analysis.json`, never re-run
- **Category**: Software correctness / Reproducibility
- **Severity**: Low | **Confidence**: Confirmed
- **Evidence**: current code (`depmap_validation.py:115,124`) uses `sclc_more_essential_than_pan_cancer_direction`; the saved `candidate_analysis.json` and `final_phase5_report.md` (lines 175, 268) use `sclc_selectively_essential_direction`. File mtimes: `depmap_validation.py` edited 22:46:22, `candidate_analysis.json` produced 22:42:41 (before the edit).
- **Root cause**: a post-run rename intended to fix the field's implied-essentiality-at-positive-values issue (self-identified in `final_phase5_report.md` §16, §26 item 2) was never followed by a re-run.
- **Fix**: rename consistently, re-run candidate scoring (cheap — no new GRN inference needed, just re-reading the existing `grn_network_edges.csv`), confirm `candidate_analysis.json`'s field name and values are unchanged except for the label fix.
- **Effort**: 1 hour. **Deadline**: 2026-10-16. **Blocks completion**: No.
- **Resolved (2026-11-21)**: `depmap_validation.py` renamed to `sclc_selectively_essential_direction`, matching `candidate_analysis.json`, `reg004_scoring.py`, and `reg005_decision_rule.py`. Re-ran `scripts/run_grn_candidate_analysis.py`: freshly regenerated `candidate_analysis.json` is identical to the prior saved version for every statistical value (pvalue_fdr_adjusted, sclc_mean_dependency, significant_after_fdr_correction, direction) across all 15 DepMap-tested candidates — confirmed by direct diff, not assumed. Also re-ran `scripts/run_reg004_reg005_scoring.py`: output unchanged except the run timestamp (still 0/30 `MEETS_DISCOVERY_STAGE_CRITERIA`). This was a latent bug, not cosmetic — had DepMap validation ever been re-run from scratch before this fix, it would have raised a `KeyError` in `reg004_scoring.py`/`reg005_decision_rule.py`.

### DEF-009 — Stale `NetworkInferenceError` docstring still references GRNBoost2/arboreto
- **Category**: Software correctness (documentation drift)
- **Severity**: Informational | **Confidence**: Confirmed
- **Evidence**: `cellreset/grn/exceptions.py:28-30`.
- **Fix**: update docstring to reflect the ExtraTrees pivot.
- **Resolved (2026-11-21)**: docstring now reads "Raised when GRN network inference (ExtraTreesRegressor, the GENIE3-equivalent GRNBoost2/arboreto was replaced with) fails."
- **Effort**: 15 minutes. **Deadline**: 2026-10-16. **Blocks completion**: No.

### DEF-010 — `arboreto`/`dask`/`distributed`/`bokeh`/`pyarrow` installed but not reconcilable against dependency manifests
- **Category**: Reproducibility
- **Severity**: Medium | **Confidence**: Confirmed
- **Evidence**: `pip show arboreto dask distributed bokeh pyarrow` all succeed in the live venv; `requirements.txt` only mentions `arboreto`/`pyscenic` explicitly (with a comment noting arboreto is "installed but NOT used"); `dask`/`distributed`/`bokeh`/`pyarrow` do not appear as declared dependencies in any of `pyproject.toml`, `requirements.txt`, or `environment.yml`.
- **Root cause**: these were installed ad hoc as arboreto's transitive dependencies during the toolchain investigation and never captured in a manifest, nor uninstalled after the pivot away from arboreto.
- **Scientific consequence**: none directly (the GRN result doesn't depend on them), but the environment cannot currently be reproduced from the manifest files alone.
- **Fix**: either declare them explicitly (if arboreto is kept installed for a possible future revisit) or uninstall the entire chain now that the native ExtraTrees implementation supersedes it.
- **Effort**: 2 hours (decide + update manifest or uninstall + confirm test suite still passes). **Deadline**: 2026-10-26. **Blocks completion**: No.
- **Resolved (2026-11-21)**: declared explicitly, not uninstalled — consistent with the project's own standing rationale for keeping `arboreto` installed in case it's revisited. `dask>=2026.7.1`, `distributed>=2026.7.1`, `bokeh>=3.9.2`, `pyarrow>=25.0.1` added to `requirements.txt`, `pyproject.toml`, and `environment.yml`, matching the live venv's actually-installed versions exactly. No packages uninstalled; no code touched; full test suite unaffected by definition.

### DEF-011 — No complete ingestion log matches the actual data-producing Phase 1 run
- **Category**: Reproducibility / Data integrity
- **Severity**: Medium | **Confidence**: Confirmed
- **Evidence**: the only `*ingestion*.log` files are 3-line, wrong-version ("CELL-RESET v5.1 Initialized") stubs dated 2026-06-25, a full month before the `data/processed/single_cell/*` files they would need to describe (mtimes 2026-07-28). The log from 2026-07-28 (`cellreset_20260728_133012.log`) is only 7 lines and cuts off with no completion summary.
- **Root cause**: unclear — likely a logging configuration or run-invocation issue during the actual ingestion run; not investigated further this audit (would require re-running ingestion, which is out of this audit's authorized scope).
- **Scientific consequence**: the specific run that produced the current canonical single-cell data cannot be traced via logs; downstream numbers were independently cross-verified against the data itself and are not in doubt, but the *process* is not fully auditable.
- **Fix**: re-run ingestion with full logging enabled (e.g., confirm the logger is attached to a file handler before the pipeline starts) and confirm it reproduces the same per-sample counts; archive the resulting log.
- **Effort**: 3 hours. **Deadline**: 2026-10-16. **Blocks completion**: No.
- **Accepted, not fixed (2026-11-21)**: given the Nov 28 competition deadline, a full from-scratch ingestion re-run was judged not worth its cost/risk this week for a gap that affects log provenance only, not any reported number (every downstream figure was independently cross-verified against the data itself, per this entry's own "scientific consequence" line, not against a log). A partial, accidental re-run earlier this session (`python main.py`, stopped after 14/27 datasets once noticed) confirmed the ingestion code is still deterministic and content-identical to the existing processed data — it did not produce a complete log either, and the stray partial log was deleted rather than kept as a misleading half-record. This defect remains open for a future session with more time; it is explicitly listed in DOC-004's limitations section, not silently dropped.

### DEF-012 — Treatment/drug-exposure variable encoded only implicitly via `dataset_name` string matching
- **Category**: Data integrity
- **Severity**: Medium | **Confidence**: Confirmed (Phase 1 agent), Partially mitigated (a `treatment_class` field does exist downstream and is used consistently in `resistance.py`/`cluster_comparison.py`, but its construction from raw dataset names was not confirmed to be a documented, explicit mapping table rather than inline string-matching logic)
- **Evidence**: filenames like `GSM4104158_SC4_LY2606368.LB17003` encode treatment in the dataset name itself; no dedicated raw `treatment` column was found distinct from dataset-name-derived fields.
- **Root cause**: GEO deposits name samples by treatment in the filename rather than a structured field; the project's ingestion code appears to parse this via string matching rather than an explicit, auditable lookup table.
- **Scientific consequence**: low risk today (verified consistent in current use), but fragile — a future dataset with an unexpected naming convention could silently mis-assign treatment class.
- **Fix**: materialize an explicit mapping table (dataset_name → treatment_class) as a checked-in config/data file, with the current string-matching logic replaced by a lookup against it.
- **Effort**: 4 hours. **Deadline**: 2026-10-16. **Blocks completion**: No.

### DEF-013 — Hardcoded, inconsistently-capitalized absolute Windows paths embedded in generated metadata JSON
- **Category**: Software correctness / Reproducibility
- **Severity**: Low | **Confidence**: Confirmed
- **Evidence**: `data/processed/dataset_save_metadata.json` contains `"C:\\CELLRESET\\CELL-RESET\\Data\\Processed\\Raw.h5ad"` — note `Data\Processed` capitalized, while the actual directory on disk is `data\processed` (lowercase).
- **Root cause**: the path string appears to have been assembled/typed rather than derived consistently from `cellreset/config.py`'s path configuration.
- **Scientific consequence**: none on Windows (case-insensitive filesystem), but would break on a case-sensitive filesystem (Linux/macOS) and is a portability smell.
- **Fix**: ensure all generated path strings are built from `config.paths`, not hand-assembled.
- **Effort**: 2 hours. **Deadline**: 2026-10-26. **Blocks completion**: No.

### DEF-014 — Entire `results/` directory excluded from git via `.gitignore` — **RESOLVED 2026-10-10**
- **Category**: Reproducibility
- **Severity**: Critical | **Confidence**: Confirmed
- **Evidence**: `.gitignore:39: results/`; `git ls-files results/` returned zero files prior to the fix.
- **Scientific consequence**: every report, log, and figure this project (and this audit) cites was unrecoverable from a fresh clone.
- **Resolution**: commit `a13cc95` narrowed the ignore rule to `results/*` + `!results/reports/` (keeping `results/figures/` and `results/logs/` ignored for now, a separate, lower-priority follow-up) and committed the full 40-file `results/reports/` corpus, including all 12 audit deliverables. Verified post-commit: `git ls-files results/reports | wc -l` = 40, `git status` clean.
- **Outcome**: `fixed`. **Verification test**: `git check-ignore -v` on a sample report path now returns no output (not ignored); `git ls-files results/reports` is non-empty.

### DEF-032 — Case-insensitive path drift: git tracked capitalized `Data/`/`Results/`/`Figures/`/`Notebooks/`/`Scripts/` while all code uses lowercase — **RESOLVED 2026-10-10**
- **Category**: Reproducibility (newly discovered this session, while fixing DEF-014)
- **Severity**: Critical | **Confidence**: Confirmed
- **Evidence**: `git ls-files | sed -E 's#/.*##' | sort -u` showed `Data`, `Figures`, `Notebooks`, `Results`, `Scripts` as tracked top-level entries (89, 1, 11, 1, 4 files respectively) alongside lowercase `cellreset/`, `config/`, `tests/`. `core.ignorecase=true` (confirmed via `git config --get core.ignorecase`). On this machine's case-insensitive NTFS filesystem, `Data/...` and `data/...` are the same physical file, which is why `git status` always reported clean despite the mismatch.
- **Root cause**: the initial commit (`2e87d05`) scaffolded the repo using the README's capitalized directory-tree diagram; all subsequent pipeline code (`cellreset/config.py`, every script, every test) was written using lowercase paths, and the mismatch was invisible on Windows.
- **Scientific/technical consequence**: a fresh clone on any case-sensitive filesystem (Linux, macOS, most CI) would check out files at `Scripts/run_grn_candidate_analysis.py`, `Data/processed/...`, etc., while the code looks for lowercase paths — **the pipeline would not run at all**. This is a more fundamental reproducibility break than DEF-014, and this audit's own prior reproducibility claims should be understood as validated only for this specific Windows machine until this fix.
- **Resolution**: two-step case-only `git mv` (e.g. `git mv Data Data_tmp_rename && git mv Data_tmp_rename data`) for all 5 directories, verified to be pure renames with zero content change (blob SHA1 hashes identical before/after, directly compared via `git rev-parse HEAD:<old path>` vs `git rev-parse :<new path>`). Committed in `a13cc95` alongside the DEF-014 fix.
- **Outcome**: `fixed`. **Verification test**: `git ls-files | sed -E 's#/.*##' | sort -u` now shows only lowercase top-level directories.
- **Related**: this shares a root cause with DEF-013 (hardcoded `Data\Processed\Raw.h5ad` path found in generated metadata JSON) — both trace back to the same early capitalized-path convention.

### DEF-033 — ~850MB of DepMap CCLE/CRISPR CSVs committed into git history
- **Category**: Reproducibility / Performance and resources
- **Severity**: High | **Confidence**: Confirmed
- **Evidence**: `git cat-file -s` on the tracked blobs for `data/processed/reference/CCLE_expression.csv` and `CRISPRGeneEffect.csv` returned 428,460,827 and 419,810,043 bytes respectively — the full-size files, not placeholders. `git log --oneline --follow` traces their introduction to commit `b9a8d04` ("Complete Phase 1 ingestion pipeline"), the second commit in the project's history. `.git` is 1.8GB on disk, almost entirely explained by these two blobs.
- **Root cause**: these two reference files were committed before (or without) the `*.csv`-under-`data/raw`-style exclusions that later governed most other large data; `data/processed/reference/` was never added to `.gitignore`'s large-dataset exclusions the way `data/raw/`, `data/interim/`, `data/external/` were.
- **Scientific consequence**: none directly (the data itself is correct and unchanged) — this is a repository-hygiene and disk-usage issue, not a correctness issue.
- **Why this was not fixed this session**: removing already-committed large blobs from git history requires rewriting history (`git filter-repo`/BFG or equivalent), which rewrites every commit hash after `b9a8d04`, is not safely reversible, and would require a force-push if this repository is ever shared via a remote. This is categorically more invasive than anything authorized for this audit/fix session (which explicitly permits git commits but not history rewrites, force-pushes, or other destructive operations), so it requires a separate, explicit decision from the project owner.
- **Fix (proposed, not executed)**: if authorized, use `git filter-repo --path data/processed/reference/CCLE_expression.csv --path data/processed/reference/CRISPRGeneEffect.csv --invert-paths` (or BFG's equivalent) on a **fresh clone/backup copy** of the repository, verify the working tree still has the files on disk (they are not deleted, only removed from history), then replace the original repository only after confirming the rewritten history still passes the full test suite and preserves all other content.
- **Effort**: 2-3 hours, plus verification time. **Deadline**: no hard deadline — this does not block Dec 31 completion and should only be attempted if disk pressure or a decision to make the repo shareable (e.g., pushing to GitHub for the science fair submission) makes it necessary. **Blocks completion**: No.

### DEF-015 — Inconsistent random-seed declaration mechanism across modules
- **Category**: Reproducibility
- **Severity**: Low | **Confidence**: Confirmed
- **Evidence**: `config/annotation.yaml` hardcodes `random_state: 0` in YAML (4 places); `cellreset/grn/types.py:48,60` and `cellreset/trajectory/types.py:34,40` bury the same value in Python dataclass defaults; `config/preprocessing.yaml`/`config/datasets.yaml`/`config/config.yaml` have no seed keys at all; `config/ctps.yaml` is empty.
- **Scientific consequence**: none currently (seed=0 is used consistently in effect), but the inconsistent mechanism makes it easy for a future change to one module's seed to silently diverge from the others without anyone noticing.
- **Fix**: pick one mechanism (recommend: YAML config, overridable, with code defaults matching) and apply it uniformly. Optional — low priority.
- **Effort**: 3 hours. **Deadline**: 2026-10-26 (optional, cuttable). **Blocks completion**: No.

### DEF-016 — `project_structure.txt` is stale, predates the Phase 3/4 subpackage refactor
- **Category**: Reproducibility (documentation drift)
- **Severity**: Low | **Confidence**: Confirmed
- **Evidence**: file lists `cellreset/annotation.py`, `grn.py`, `preprocessing.py`, `trajectory.py`, `visualization.py` as flat files; current repo has these as real subpackages. mtime 2026-07-26, predating the Phase 3 (`fe16bf4`) and Phase 4/GRN subpackage commits.
- **Fix**: regenerate via `tree` or delete if no longer maintained.
- **Effort**: 30 minutes. **Deadline**: 2026-10-26. **Blocks completion**: No.

### DEF-017 — Zero-byte legacy root-level modules shadow real subpackages of the same name
- **Category**: Software correctness (dead code / clutter)
- **Severity**: Low | **Confidence**: Confirmed
- **Evidence**: `cellreset/preprocessing.py`, `optimization.py`, `perturbation.py`, `visualization.py` are all 0 bytes, coexisting with `cellreset/preprocessing/` (real package). Confirmed via grep that nothing imports these flat files directly (Python resolves the package over the module when both exist, so they are currently harmless but confusing).
- **Fix**: delete `preprocessing.py`, `optimization.py`, `visualization.py` (confirmed unused). Leave `perturbation.py` in place pending the Phase 6 go/no-go decision (DEF-018/DEF-019 depend on it).
- **Effort**: 30 minutes. **Deadline**: 2026-10-26. **Blocks completion**: No.

### DEF-018 — CTP/CTPS module and config are entirely unimplemented
- **Category**: Project-completion defect (expected gap, not an accidental bug)
- **Severity**: Critical for Goal C only; not applicable to Goals A/B | **Confidence**: Confirmed
- **Evidence**: `cellreset/ctp/{discovery,explainability,features,scoring}.py` are all 0 bytes; `cellreset/ctp/__init__.py:11-15` explicitly states "Not yet implemented"; `config/ctps.yaml` is 0 bytes.
- **Fix**: build only if the Phase 6 go/no-go decision (PERT-001) authorizes it; otherwise formally mark `CUT_FROM_SCOPE` with a documented reason.
- **Effort**: N/A pending decision. **Deadline**: 2026-11-09 (decision date). **Blocks completion**: No, if formally cut.

### DEF-019 — No LINCS/L1000/CMap perturbation data or code exists anywhere in the repository
- **Category**: Project-completion defect (expected gap)
- **Severity**: Critical for Goal C only | **Confidence**: Confirmed (repo-wide search for filenames and code references found nothing except unrelated matplotlib `cmap=` keyword usages)
- **Evidence**: `cellreset/perturbation.py` is 0 bytes; no file under `data/` matches LINCS/L1000/CMap naming.
- **Fix**: same as DEF-018 — contingent on PERT-001, and additionally contingent on a fresh disk-space check (10GB free is unlikely to support a new download of this scale without explicit authorization).
- **Effort**: N/A pending decision. **Deadline**: 2026-11-09. **Blocks completion**: No, if formally cut.

### DEF-020 — 8 of 9 pipeline-stage notebooks are literally empty, contradicting the README
- **Category**: Project-completion defect / documentation accuracy
- **Severity**: Low-Medium | **Confidence**: Confirmed
- **Evidence**: `notebooks/02_preprocessing.ipynb` through `09_figures.ipynb` (including `06_ctp_discovery.ipynb`, `07_ctps.ipynb`) are all 0 bytes; only `01_data_ingestion.ipynb` (3,118 bytes) and `config.ipynb` (1,023 bytes) have content. README states "Each stage can also be executed independently via notebooks."
- **Fix**: either populate the notebooks (low priority — the production pipeline runs via `cellreset/` + scripts, not notebooks) or correct the README claim.
- **Effort**: 1 hour (README fix only, recommended path). **Deadline**: 2026-10-26. **Blocks completion**: No.

### DEF-021 — Orphaned duplicate directories `notebooks/data/` and `notebooks/results/`
- **Category**: Data integrity / clutter
- **Severity**: Low | **Confidence**: Confirmed
- **Evidence**: `notebooks/data/` is empty; `notebooks/results/` contains 6KB of stale logs (`cellreset_20260625_230026.log`, `cellreset_20260625_230816.log`) and a report (`cellreset_report.json`) from the same early "v5.1"-era run flagged in DEF-011. These are confusingly named like the real top-level `data/`/`results/` directories.
- **Root cause**: an early, abandoned project layout (per-notebook local output directories) was superseded by the current `cellreset/` package + top-level `results/` convention, but the old directories were never removed.
- **Fix**: human-reviewed deletion candidate — flagged, not deleted, per audit boundaries.
- **Effort**: 30 minutes (after authorization). **Deadline**: pending human decision. **Blocks completion**: No.

### DEF-022 — `phase4_final_report.{md,json}` have no generating script in the repository
- **Category**: Reproducibility
- **Severity**: Medium | **Confidence**: Confirmed
- **Evidence**: repo-wide grep for `"phase4_final"` across `scripts/`, `cellreset/`, `tests/` returns zero matches. Numbers were independently verified to match `trajectory_report.json`/`cluster5_vs_cluster7.json` exactly — no evidence of alteration — but the files were evidently manually assembled.
- **Fix**: write a small `assemble_phase4_report.py` mirroring `scripts/run_cluster_5_vs_7_comparison.py`'s pattern, or explicitly label the report's header as "hand-assembled from trajectory_report.json + cluster5_vs_cluster7.json, not pipeline-generated."
- **Effort**: 3 hours (script) or 15 minutes (label-only path). **Deadline**: 2026-11-07. **Blocks completion**: No.

### DEF-023 — No persisted trajectory-specific run log
- **Category**: Reproducibility
- **Severity**: Low | **Confidence**: Confirmed
- **Evidence**: no `results/logs/*traj*` file exists; Phase 4 logging goes to stdout only.
- **Fix**: add a file handler to the trajectory pipeline's logger, consistent with ingestion/preprocessing/annotation's existing pattern.
- **Effort**: 1 hour. **Deadline**: 2026-10-26 (optional). **Blocks completion**: No.

### DEF-024 — "Root-sensitive" pseudotime conclusion is generalized from a single pairwise comparison (n=2 roots)
- **Category**: Scientific correctness (statistical power)
- **Severity**: Low-Medium | **Confidence**: Confirmed
- **Evidence**: `trajectory/pipeline.py:86`: `candidate_roots = (root_a, root_b) if root_a != root_b else (root_a,)` — exactly 2, never more.
- **Scientific consequence**: the negative/cautionary conclusion ("not root-invariant") is directionally justified by a single ρ, but "root-sensitive" as a general property is a thin basis from n=2. The project's own report is already appropriately hedged here ("NOT robust" rather than quantifying a degree of sensitivity), which limits the practical harm.
- **Fix**: add 1-2 more independently-justified root criteria (cheap — reuses existing pipeline machinery) if time allows; otherwise state the n=2 caveat explicitly in the final report.
- **Effort**: 4 hours (additional roots) or 15 minutes (caveat only). **Deadline**: 2026-11-07 optional / 2026-12-09 mandatory caveat. **Blocks completion**: No.

### DEF-025 — Silent broad `except Exception` around the entire pseudobulk/DE block in `cluster_comparison.py`
- **Category**: Software correctness (error handling)
- **Severity**: Medium | **Confidence**: Confirmed
- **Evidence**: `cellreset/validation/cluster_comparison.py:247-249` catches bare `Exception` around the whole pseudobulk/DE computation and returns `{"error": str(exc)}` instead of failing loudly.
- **Reproduction**: did not trigger on the current run (pseudobulk results are present and populated in the actual report), but the pattern itself is the defect — any future input change that breaks this block would silently produce a report section that merely says "error" rather than halting the pipeline or surfacing a traceback.
- **Fix**: narrow the exception type caught, or keep it broad but log the full traceback at ERROR level and re-raise (or at minimum flag the run as degraded) rather than returning a quiet dict.
- **Test to verify fix**: a test that deliberately breaks the pseudobulk inputs and asserts the pipeline either raises or logs at ERROR level, not just returns `{"error": ...}` silently.
- **Effort**: 2 hours. **Deadline**: 2026-10-26. **Blocks completion**: No.

### DEF-026 — Narrow silent fallback in exact-duplicate detection for oversized matrices
- **Category**: Software correctness (error handling)
- **Severity**: Low-Medium | **Confidence**: Confirmed
- **Evidence**: `cellreset/ingestion/validate.py:149-153`: `except Exception: return 0` as a fallback inside duplicate-row detection, used when the matrix is too large for the primary method.
- **Scientific consequence**: a genuine "0 duplicates" result is currently indistinguishable from "duplicate check silently failed and defaulted to 0."
- **Fix**: distinguish the two cases explicitly (e.g., return `None`/a distinct sentinel and log a warning naming the skip reason, rather than reporting a misleading 0).
- **Effort**: 1 hour. **Deadline**: 2026-10-26. **Blocks completion**: No.

### DEF-027 — DepMap reference data provenance (release version/date) not recorded
- **Category**: Data integrity
- **Severity**: Low | **Confidence**: Confirmed
- **Evidence**: `sample_info_metadata.json`/`CRISPRGeneEffect_metadata.json` record only local ingestion timestamp (2026-07-28), file size, and row/column counts — no DepMap portal release identifier.
- **Fix**: document the release version if recoverable from the original download; otherwise flag permanently as an unknown-provenance limitation in the final report.
- **Effort**: 1 hour. **Deadline**: 2026-10-16. **Blocks completion**: No.

### DEF-028 — Free disk space at 10GB/237GB (96% used), a continuing downward trend; **extended 2026-10-11 to free system memory, also volatile**
- **Category**: Performance and resources
- **Severity**: Critical | **Confidence**: Confirmed (measured directly this audit via `df -h`)
- **Evidence**: this session's `df -h .` → `237G total, 227G used, 10G free`. Prior audit (two months earlier) measured ~18-19GB free. This project's own on-disk footprint (~22GB, per `du`) has not grown correspondingly, so the decline is attributable to something else on the machine, not to CELL-RESET's own operations.
- **Scientific/operational consequence**: blocks any larger-scale GRN rerun, any new dataset download (ruling out most of Phase 6's LINCS path by default), and creates real risk of a disk-full failure mid-run corrupting an in-progress output.
- **Fix**: investigate non-project disk usage (outside this audit's authorized scope to remediate directly); treat 10GB as a hard ceiling for all remaining planning; re-measure before any compute-heavy rerun.
- **Effort**: 2 hours investigation (by the student/owner, not Claude, since it concerns the whole machine). **Deadline**: immediately, before GRN-004/GRN-005. **Blocks project completion**: Potentially, if it degrades further — must be monitored continuously, not just checked once.
- **Phase 3 addendum (2026-10-11)**: this machine's *free system memory* (14GB total RAM) is similarly volatile and not under this project's control. A Phase 3 attempt to re-fit the GRN with a different random seed (for a model-fit stability check) failed twice with `MemoryError` — once while running concurrently with a full test-suite re-run (~1.2GB free at the time, a real contention case), and once again when re-attempted in isolation minutes later, by which point free memory had independently dropped to ~359MB with no project job running at all. This is the same "something else on the machine" pattern already on record for disk, now confirmed for RAM as well. **Practical consequence**: any future GRN-005 (reproducibility rerun) or GRN-008 (bootstrap resampling, which requires multiple concurrent or sequential full fits) attempt should re-check free memory immediately beforehand and expect possible failure unrelated to the pipeline's own correctness — not retry repeatedly hoping for a better moment, but document the measured constraint, as done here.
- **Phase 4 addendum (2026-10-11)**: re-measured at the start of the Phase 4 session: 525MB free, later fluctuating up to 1.78GB mid-session — both readings below the 3.1GB that already failed in isolation in Phase 3. GRN-008 (model-fit stability) was therefore not attempted a third time this phase; see `results/reports/phase4_grn_robustness_2026-10-11/phase4_grn_stability_report.md` for the full resource evidence and the alternative (dataset-level resampling) plan for a future session. This confirms the volatility is persistent across sessions, not a one-off.
- **Correction, Phase 4 closeout (2026-10-11)**: `scripts/run_grn_refit_stability_check.py` constructed its config via `GRNConfig()` without overriding `cell_scope.target_n_cells`, which defaults to 25,000 (`CellScopeConfig`'s own default) -- NOT the `target_n_cells=2000` the original Gate D run actually used (per `grn_pipeline_summary.json`, giving 2,141 real cells). This means **both of Phase 3's prior `MemoryError` failures were very likely attempting the ~12x-larger, never-validated ~25,000-cell scope**, not the comparable 2,141-cell pilot scope as previously stated in `phase3_grn_pruning_report_2026-10-11.md` §4a and this entry's own Phase 3 addendum above. The 1.2GB/3.1GB free-memory figures themselves are still accurate measurements; what they describe is a bigger, different job than reported. This was caught and fixed before a third attempt repeated the same mistake a third time (see the GRN-008 resolution below for the corrected attempt's outcome). The resource-volatility finding (RAM fluctuating independently of this project, mirroring the disk pattern) is unaffected by this correction and remains valid on its own measured terms.
- **GRN-008 resolution (2026-10-11, same-day closeout session)**: a tested, backward-compatible `n_jobs` option was added to `cellreset/grn/types.py::NetworkConfig` (default `-1`, unchanged for every other caller), diagnosed from joblib's loky-backend per-process overhead at `n_jobs=-1` as the likely true memory bottleneck (separate from, and in addition to, the scope bug above). The corrected refit — real 2,141-cell scope, `n_jobs=1`, `network.random_state=1` — completed successfully in 1,901.7s. Result: edge-level importance Pearson r=0.981; full-ranking Spearman ρ=0.9994 (dense)/0.895 (pruned K=20); HES6 rank 12→12 identical at the pruned level; the network's top-5 regulators (FOS/JUNB/JUN/YBX1/SOX4) have identical ranks in both seeds. **GRN-008 is `COMPLETE_VERIFIED`**, not blocked — the earlier BLOCKED determination is superseded, not retracted as having been wrong at the time (it was the correct call given the evidence then in hand, including the undiscovered scope bug). Full detail: `results/reports/phase4_grn_robustness_2026-10-11/grn008_decision.md`, `grn008_stability_results.json`.

### DEF-029 — ~800MB duplicated between `data/raw/` and `data/processed/reference/` DepMap CSVs
- **Category**: Performance and resources
- **Severity**: Low | **Confidence**: Confirmed
- **Evidence**: `CCLE_expression.csv` (408.8MB in `data/raw/`, 408.6MB in `data/processed/reference/`) and `CRISPRGeneEffect.csv` (420.2MB / 400.4MB) — near-identical sizes consistent with the same source file copied during ingestion.
- **Fix**: human-reviewed deletion candidate (keep the processed copy, which is the one actually consumed downstream); flagged, not deleted.
- **Effort**: 15 minutes (after authorization). **Deadline**: pending human decision. **Blocks completion**: No.

### DEF-030 — `data/processed/Raw.h5ad` (217MB) is a superseded, unrelated object easily confusable with the real integrated data
- **Category**: Performance and resources / Data integrity
- **Severity**: Low | **Confidence**: Confirmed
- **Evidence**: shape [1,406, 19,221] (bulk-reference-scale, matching DepMap's ~1,406 cell lines), unrelated to the real 121,227×9,306 single-cell integrated object despite the misleadingly generic filename.
- **Fix**: human-reviewed deletion candidate; flagged, not deleted.
- **Effort**: 15 minutes (after authorization). **Deadline**: pending human decision. **Blocks completion**: No.

### DEF-031 — README overstates the project's actual implementation state
- **Category**: Project-completion defect / scientific communication
- **Severity**: Medium | **Confidence**: Confirmed
- **Evidence**: README presents LINCS L1000 integration, pySCENIC-based regulon modeling, "Core Transition Program," and per-stage notebook execution as if routine/implemented; none of these reflect the actual current state (LINCS: absent entirely; pySCENIC: never installed; CTP: 0-byte stubs; notebooks: 8/9 empty).
- **Scientific consequence**: a reader (including a judge) who reads the README before the technical report will anchor on a materially inflated picture of what exists.
- **Fix**: rewrite README to match `phase_status_matrix.md`'s actual determinations, retaining the original research question/hypothesis framing but correcting the pipeline/technology-stack claims.
- **Effort**: 3 hours. **Deadline**: 2026-10-26. **Blocks completion**: No, but should not ship unrevised.

---

### DEF-035 — `depmap_validation.py` mislabeled CRISPR-dependency columns by assuming `read_csv(usecols=...)` preserves request order — **RESOLVED 2026-11-24**
- **Category**: Software correctness (data pipeline) / Scientific correctness (this is the project's single most consequential defect — it corrupted the headline candidate's primary piece of independent evidence)
- **Severity**: Critical | **Confidence**: Confirmed (reproduced directly, fix verified against a new regression test)
- **Evidence**: `cellreset/grn/depmap_validation.py` (pre-fix) read `usecols = ["Unnamed: 0"] + [crispr_gene_to_col[g] for g in genes_with_crispr_data]` then did `crispr.columns = genes_with_crispr_data` — assigning the REQUESTED gene order as column labels. `pandas.read_csv(usecols=...)` returns columns in FILE order, not request order (confirmed directly: for the original 15-candidate request, file order was `['ASCL1','ATF3','DLX5','EGR1','FOS','HES6','HMGN3','JUN','JUNB','JUND','KLF6','SOX11','SOX4','YBX1','ZNF90']` against a requested order of `['FOS','JUNB','JUN','YBX1','SOX4','SOX11','ASCL1','HMGN3','EGR1','ATF3','ZNF90','HES6','KLF6','DLX5','JUND']` — every column was silently mislabeled with a different gene's real data).
- **Reproduction**: `pd.read_csv(path, usecols=[...])` then compare `df.columns` to the `usecols` list passed in — they differ whenever the file's native column order differs from the request order, which it does here (the file is alphabetically sorted; the request list was not).
- **Expected behavior**: each column's label should reflect the gene whose data it actually contains.
- **Actual behavior**: under the original 15-gene request, the column labeled "HES6" in every downstream artifact actually contained **SOX4's** real CRISPR dependency data; the column labeled "FOS" actually contained **ASCL1's** real data. This was discovered only because extending the test to all 30 candidates (a different request-list composition) produced a *different* wrong mapping, surfacing an inconsistency that a same-size, same-order re-run would never have revealed.
- **Root cause**: a well-known pandas gotcha (`usecols` does not reorder; it subsets in file order) combined with code that assumed otherwise.
- **Scientific consequence (severe)**: every DepMap CRISPR-essentiality result this project has reported for any of the top-30 candidates was computed from mislabeled data. HES6's headline evidence (padj=1.3×10⁻⁵, cited throughout DOC-005, the claim ledger, the final report draft, and both published plain-language reports as its strongest independent support) was **not HES6's own data — it was SOX4's**. The true, correctly-labeled result: HES6 is **not** DepMap-significant (padj=0.836/0.940 depending on correction scope); the true significant candidates (BH-FDR across all 30 together) are **SOX4, SOX11, ASCL1, ZNF706, TFDP1, INSM1**. REG-007's composite ranking, recomputed with the fix, now places **SOX4 first** (composite score 0.864), not HES6 (which drops to 9th, 0.707).
- **Why existing tests didn't catch this**: `tests/grn/test_depmap_validation.py`'s synthetic test data happened to list its 2 genes in the same order in both the file and the request — the exact condition under which this bug is invisible.
- **Fix**: `crispr.columns = [_parse_gene_symbol(c) for c in crispr.columns]` — parse each column's actual returned name instead of assuming order. One-line fix; the surrounding logic (per-gene Mann-Whitney U test, BH-FDR correction) was already correct and needed no change.
- **Test added**: `test_validate_candidates_does_not_mislabel_genes_when_request_order_differs_from_file_order` — deliberately constructs a synthetic file with the two genes in the OPPOSITE order from the request, and asserts each gene's own data is attributed to it. Fails against the pre-fix code, passes against the fix.
- **Downstream artifacts regenerated after the fix**: `candidate_analysis.json` (REG-002), `reg004_reg005_candidate_evidence.json` and `reg004_reg005_candidate_table.csv` (REG-004/REG-005 — the CSV itself also had an independent staleness problem, see DEF-036), `reg008_depmap_full30_table.csv` (REG-008, new), `reg007_composite_ranked_candidates.csv` (REG-007). REG-005's own decision-rule *logic* was correct throughout and needed no fix — it was given wrong inputs, not computed wrongly; still 0/30 pass under the corrected inputs.
- **Not affected**: REG-003's DepMap subtype-representativeness check (`scripts/run_reg003_depmap_subtype_check.py`) uses `.rename(columns={...})` keyed by actual column name, not position — checked directly and confirmed correct. The χ²=12.87 representativeness finding is unaffected.
- **Effort**: ~4 hours (investigation, fix, regression test, full re-propagation through REG-002/004/005/007/008, documentation rewrite). **Found**: 2026-11-24, while extending REG-002's DepMap scope from 15 to 30 candidates at the user's request to "run multiple analyses to verify results." **Blocks completion**: this defect's correction is the single highest-priority documentation update remaining before the Nov 28 deadline.

### DEF-036 — `reg004_reg005_candidate_table.csv` was stale (dated 2026-10-12) and silently diverged from its own source JSON — **RESOLVED 2026-11-24**
- **Category**: Software/pipeline completeness (missing automation, not a computational-correctness bug)
- **Severity**: High | **Confidence**: Confirmed
- **Evidence**: `scripts/run_reg004_reg005_scoring.py` writes only `reg004_reg005_candidate_evidence.json`; it never wrote the CSV table. The CSV (`reg004_reg005_candidate_table.csv`) that every later analysis — including REG-007's composite ranking and multiple prior "verification" passes — read from was a one-time, hand-derived snapshot from 2026-10-12, never regenerated when the JSON was later updated (e.g., by the DEF-035 fix).
- **Scientific consequence**: REG-007's composite ranking (published 2026-11-22) was computed from this stale CSV, meaning it reflected neither the corrected DepMap data nor any other post-Oct-12 refinement to the JSON, without that gap being visible anywhere.
- **Fix**: `scripts/rebuild_reg004_reg005_table.py` — a proper JSON-to-CSV conversion, written to reproduce the CSV's existing schema exactly, run fresh every time the JSON changes rather than relying on a stale hand-derived copy.
- **Effort**: ~1 hour. **Found**: 2026-11-24, in the course of investigating DEF-035. **Blocks completion**: No, now resolved.

## Severity summary

36 defects total (31 from the audit cycle + 5 newly discovered during the fix sessions: DEF-032, DEF-033 on 2026-10-10; DEF-034 on 2026-10-11; DEF-035, DEF-036 on 2026-11-24). 8 are now resolved (DEF-001, DEF-006, DEF-014, DEF-032, DEF-034, DEF-035, DEF-036).

| Severity | Count | IDs |
|---|---|---|
| Critical | 6 | DEF-006 (**resolved**), DEF-014 (**resolved**), DEF-018/019 (paired, Goal-C-scoped), DEF-028, DEF-032 (**resolved**), DEF-035 (**resolved**) |
| High | 3 | DEF-001 (**resolved**), DEF-033, DEF-036 (**resolved**) |
| Medium-High | 2 | DEF-004, DEF-034 (**resolved**) |
| Medium | 10 | DEF-002, DEF-007, DEF-010, DEF-011, DEF-012, DEF-020, DEF-022, DEF-025, DEF-031, (DEF-005 borderline Medium) |
| Low-Medium | 4 | DEF-003, DEF-005, DEF-024, DEF-026 |
| Low | 10 | DEF-009, DEF-013, DEF-015, DEF-016, DEF-017, DEF-021, DEF-023, DEF-027, DEF-029, DEF-030 |
| Informational | 1 | DEF-009 (cross-listed) |

**Note on DEF-018/DEF-019**: these are "critical" only relative to Goal C; they do not block Goals A or B and are expected to be formally cut rather than fixed, per the Phase 6 decision rule in `deadline_execution_plan.md`.

**Resolved 2026-10-10 (commit `a13cc95`)**: DEF-014 (results/reports/ now tracked in git) and DEF-032 (case-insensitive path drift fixed via case-only renames).
**Resolved 2026-10-10/11 (commit `bddc08b`)**: DEF-001 (resistance-score focal-cluster selection, malignant-only mean).
**Resolved 2026-10-11 (Phase 3, pending commit)**: DEF-006 (GRN top-K-per-target pruning) and DEF-034 (DE/trajectory evidence-wiring circularity, newly discovered this session). All five were verified post-fix (tests + real-data recompute), not just assumed fixed.

**Resolved 2026-10-11 (Phase 4 closeout session, same day)**: the DEF-028-addendum scope bug in `run_grn_refit_stability_check.py` (found and fixed), and GRN-008 itself (bootstrap/stability feature, tracked in `feature_registry.csv`, not a numbered DEF — upgraded from `BLOCKED` to `COMPLETE_VERIFIED` once the scope bug and the true memory bottleneck were both fixed). REG-003 (also feature-registry-tracked, not a DEF) was completed the same session, finding R15's representativeness concern confirmed, not resolved favorably — a real finding carried forward, not a defect fix.

No duplicate defects were recorded under different IDs; where multiple features share one root cause (e.g., DEF-001 affecting ANNOT-004/005/006), this is noted via the "Downstream features affected" field rather than creating repeat entries.
