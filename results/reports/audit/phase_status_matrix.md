# Phase Status Matrix — CELL-RESET v8.0

Audit date: 2026-10-10. All statuses below are this audit's independent determination (cross-checked against code, data, logs, and git history by six separate investigation passes), not a restatement of prior self-reports. Deadline: 2026-12-31 23:59 America/Chicago.

Legend: **Implemented & verified** / **Implemented, not independently verified** / **Partial** / **Investigated, not executed** / **Planned, not started** / **Blocked** / **Scientifically unsupported/invalidated**.

---

## Phase 1 — Data acquisition & ingestion

| Item | Status | Evidence | Remaining effort |
|---|---|---|---|
| 3 scRNA-seq GEO datasets (GSE281740, GSE138267, GSE164404) + 3 DepMap reference tables registered and present | **Implemented & verified** | `config/datasets.yaml:17-62`; files present under `data/raw/` matching names | None |
| 24/27 datasets ingested into integrated matrix, 3 excluded with documented rationale | **Implemented & verified** | `config/preprocessing.yaml` comment block; `preprocessing_report.json` | None |
| Per-sample ingestion QC/validation JSONs | **Implemented & verified** | `data/processed/single_cell/*_metadata.json`/`*_validation.json` reconcile with `preprocessing_report.json` | None |
| Ingestion run traceability (logs matching the actual July 28 data-producing run) | **Accepted, disclosed limitation (2026-11-21, DATA-003)** | Only ingestion logs present are 3-line, wrong-version (v5.1) stubs from 2026-06-25, a month before the data they claim to describe exists (2026-07-28 mtimes). A full re-run was judged not worth the time/resource risk for the Nov 28 deadline; every downstream number is independently verified against the data itself, not against a log | Explicitly listed in `final_report_results_draft.md` Section 8 (DOC-004) |
| Explicit structured `treatment`/`drug_exposure` obs column | **Confirmed still not independent (2026-11-21, DATA-004)** | Direct code read of `resistance.py:158-162` confirms `treatment_class` is constructed by string-parsing `dataset_name` via `parse_treatment_condition` — not an independent, explicitly-curated mapping. Formally accepted as a disclosed limitation, not fixed this cycle (real ~4h work) | Explicitly listed in `final_report_results_draft.md` Section 8 |
| DepMap reference data provenance (release version/date) | **Unverified** | `*_metadata.json` sidecars record only local ingestion timestamp, not DepMap portal release version | 1 hr: document release version from original download if recoverable, else flag permanently |
| `Raw.h5ad` (217MB) status | **Investigated, not executed (deletion)** | Confirmed shape 1,406×19,221 — an unrelated, superseded bulk-reference object, not part of the 121,227×9,306 lineage | Awaiting explicit user authorization |

**Phase 1 overall: COMPLETE WITH CAVEATS.** Core data is real and internally consistent; the caveat is a traceability/logging gap, not a correctness problem.

---

## Phase 2 — Preprocessing & integration

| Item | Status | Evidence |
|---|---|---|
| Integrated object: 121,227 cells × 9,306 genes | **Implemented & verified** (direct h5py read of `integrated.h5ad` and `annotated.h5ad`, both report JSONs, and the preprocessing log, all four agree) |
| 2,000 HVGs (Seurat flavor, batch_key=dataset_name) | **Implemented & verified** — `var/highly_variable` boolean sum in h5ad = exactly 2000 |
| Harmony batch correction, 50 PCs | **Implemented & verified** — code (`batch_correction.py`) matches config; `obsm` contains `X_pca_harmony` |
| QC thresholds (min 200 genes/cell, max 20% mito, min 3 cells/gene) applied and logged per-sample | **Implemented & verified** |
| Raw counts preserved alongside normalized data | **Implemented & verified** — `layers/counts` present, `raw_counts_preserved: true` |
| Full ingestion→integration reproducibility from raw inputs without manual steps | **Implemented, not independently re-executed** — code path is deterministic and logged, but a fresh end-to-end rerun from `data/raw/` was not performed this audit (would cost disk + ~hours; deferred, see storage audit) |

**Phase 2 overall: COMPLETE.** Best-supported phase in the project — logs, reports, and raw HDF5 structure all agree independently.

---

## Phase 3 — Cell annotation & candidate-state identification

| Item | Status | Evidence |
|---|---|---|
| 10 Leiden clusters, resolution 0.8 | **Implemented & verified** |
| Cluster 7: n=1,801, 34% malignant, resistance score 0.315 SD (malignant-only), drug-exposure 27.3% vs ~19% baseline | **Implemented & verified** — exact match to `cluster5_vs_cluster7.json` |
| Cluster 5: n=10,322, 94% malignant, resistance 0.056 SD, dissociation-stress marker panel, 8.9% drug exposure | **Implemented & verified** |
| Cluster 5/7 transcriptionally distinct (0 shared top-30 markers, PAGA rank 20/45) | **Implemented & verified** |
| Resistance-score "averaging bug" (malignant-fraction weighting) found and fixed | **Fully resolved (2026-10-10/11, DEF-001)** | Fixed at all three sites via a shared `select_focal_cluster_by_malignant_resistance` helper (`discovery.py`, `circularity.py`, `sensitivity.py`); `circularity.py`'s deeper per-variant `by_cluster` means were also fixed; 10 new regression tests; full rigor pipeline re-run against real data, preserved at `results/reports/validation_postfix_2026-10-10/rigor_report.json` |
| Robustness to VIM removal | **Partial — true for resistance-score rank, false for subtype-identity rank** | Resistance rank for cluster 7 survives (drops to rank 2, score 0.223); but cluster 7's "dominant SCLC-Y subtype" rank collapses from 1→10 when VIM is removed from the SCLC-Y marker panel |
| "Extremely stable" cluster 5 under leave-one-sample-out | **Contradicted on a consistent-standard basis** | Cluster 5's relative LOO swing (47.8% of baseline) is *larger* than cluster 7's (38.5%) — the "stable" framing holds only in absolute terms because cluster 5's baseline is near zero |
| Cluster 7's "SCLC-Y" identity driven by its own top differential genes | **Unsupported as stated** | Cluster 7's actual top-30 markers are ribosomal-protein/ubiquitin genes, not SCLC-Y markers (YAP1/WWTR1/VIM do not appear); the SCLC-Y label comes from a separate marker-scoring pass, not from what distinguishes the cluster |
| Automated pipeline's own priority ranking vs. headline narrative | **Self-contradiction, acknowledged but unresolved** | `annotation_report.json`'s own `priority_ranking[0]` names cluster 5 (the artifact-flagged cluster), not cluster 7, as top priority (1.822 vs 1.416) |
| Silent broad exception in `cluster_comparison.py:247-249` around pseudobulk/DE block | **Fixed (2026-11-21, STAT-005)** — narrowed to `(PseudobulkError, KeyError)`; an unexpected bug now propagates instead of being reported as `{"error": ...}`; 2 new regression tests |

**Phase 3 overall: COMPLETE WITH SCIENTIFIC CAVEATS.** The headline cluster-7 narrative is real but less uniformly robust than prior reports implied; the averaging-bug fix needs to be propagated to two more modules before any robustness claim using them is trusted.

---

## Phase 4 — Trajectory & state-transition analysis

| Item | Status | Evidence |
|---|---|---|
| Two independently-derived root candidates (drug-exposure-based → cluster 9; resistance-score-based → cluster 0) | **Implemented & verified** — genuinely different selection criteria in code, not two labels for one choice |
| Spearman ρ = -0.26 between roots | **Implemented & verified** — exact value -0.2591, n=113,382 |
| Cluster 7 most pseudotime-distal under both roots | **Implemented & verified** |
| PAGA does not support root→7 or root→5 transition; strongest edge is 3↔4 (connectivity 0.540) | **Implemented & verified** — all root/7/5-involving edges rank 13–28 of 45, below the top quartile |
| Late-pseudotime DDR/HR genes (CHEK1, BRCA1, BRCA2, BRIP1) | **Implemented & verified**, computed at pseudobulk (not per-cell) resolution — a real pseudoreplication safeguard |
| No RNA velocity fabricated | **Confirmed absent, honestly documented** — no `scvelo`/`cellrank` import anywhere; code explicitly states it would require unspliced/spliced layers never captured in Phase 1 |
| "Root-sensitive" conclusion strength | **Partial — technically correct, statistically underpowered** — based on exactly 2 roots; a single pairwise ρ is a thin basis for "root-sensitive" as a general property |
| `phase4_final_report.{md,json}` generation | **Disclosed, not automated (2026-11-21, TRAJ-005)** — no script in the repo produces these files; both now carry an explicit hand-assembled provenance note naming their exact two source files (`trajectory_report.json`/`cluster5_vs_cluster7.json`). Numbers cross-check correctly (no evidence of alteration); still not a reproducible pipeline step, by disclosed choice, not by omission |
| Persisted trajectory run log | **Not found** — no `results/logs/*traj*` file exists |

**Phase 4 overall: CONDITIONAL.** Mechanically sound and honestly reported; the specific root→resistant-cluster transition hypothesis is not supported, and that negative result has been preserved rather than suppressed.

---

## Phase 5 — GRN inference & regulator prioritization

| Item | Status | Evidence |
|---|---|---|
| Real network inference executed (not just toolchain investigation) | **Implemented & verified** | Stratified 2,141-cell scope (cluster 7: 78, 9: 601, 5: 171 preserved), 1,378 TF × 161-target `ExtraTreesRegressor` run, 221,831 edges in `grn_network_edges.csv` — row count, header, and spot-checked values all verified directly |
| arboreto/GRNBoost2 genuinely incompatible with this environment; pivot to native GENIE3-equivalent | **Implemented & verified** — no arboreto code path remains in `network.py`; two specific diagnosed errors documented in module docstring |
| Network is fully dense (median out-degree 161/161, no pruning) | **Implemented & verified** — `network_qc.py` output confirms exactly `{min:160, median:161, max:161}` |
| Candidate ranking by summed importance, not raw degree | **Implemented & verified** — `candidate_scoring.py:58` consumes `top_regulators_by_summed_importance` |
| ~~DepMap validation: HES6 (padj=1.3e-5), KLF6 (padj=3e-4) significant; ASCL1 non-significant~~ | **STALE — CORRECTED 2026-11-24 (DEF-035).** A column-mislabeling bug in `depmap_validation.py` attributed SOX4's real data to the "HES6" label and ASCL1's to "FOS." Corrected, verified values (BH-FDR across all 30 candidates): **SOX4** (padj=2.6e-5), **SOX11** (padj=5.85e-4), **INSM1** (padj=6.35e-4), **TFDP1** (padj=4.33e-3), **ASCL1** (padj=6.42e-3, now significant — reverses the row this replaces), **ZNF706** (padj=3.54e-2) are significant. **HES6 (padj=0.94) and KLF6 (padj=0.999) are NOT significant.** See `defect_register.md` DEF-035, `reg008_depmap_full30_table.csv`. |
| 8/30 top-centrality regulators are dissociation-stress genes | **Implemented & verified** |
| pySCENIC not installed; no motif database present | **Confirmed absent** |
| Reproducibility of the full-scale (Gate D) run | **Confirmed (2026-11-21, GRN-005)** — same-seed rerun at actual 2,141-cell scale: edge-level importance Pearson r=1.000000 (100% bit-identical, not merely correlated), top-30 ranking Spearman ρ=1.0, HES6 rank 13→13. Exceeds the >0.9 acceptance criterion |
| Minor field-name mismatch (`sclc_more_essential_than_pan_cancer_direction` vs. report's `sclc_selectively_essential_direction`) | **Fixed (2026-11-21, GRN-009)** — this was confirmed to be a live latent bug (would raise `KeyError` on any fresh DepMap-validation re-run), not cosmetic; renamed, re-ran both `run_grn_candidate_analysis.py` and `run_reg004_reg005_scoring.py`, output byte-identical except timestamp |
| Stale docstring in `exceptions.py` still referencing GRNBoost2/arboreto | **Fixed (2026-11-21, GRN-010)** |
| Full-scale originally-designed run (~25,000 cells × ~9,700 genes) | **Not attempted** — current result is explicitly a pilot/reduced scope |
| GRN network pruning (top-K-per-target, K=20) | **Implemented & verified** (2026-10-11, Phase 3) — `dense_network_warning` confirmed `False` post-pruning; original `grn_network_edges.csv` preserved unchanged; 13 new tests |
| Dissociation-stress confounder sensitivity of the pruned-network ranking | **Implemented & verified, to a resource-appropriate extent** (2026-10-11, Phase 4A) — post-hoc regulator/target exclusion (no model refit) quantifies the confound as real but partial for FOS/JUN/JUNB (27-32% importance loss on target exclusion vs. 12-15% for non-stress comparators); HES6 never collapses or becomes implausibly dominant across variants |
| Bootstrap/stability resampling (Gate G, independent model-fit reproducibility) | **Implemented & verified (2026-10-11, closeout session)** — a scope bug (not true resource infeasibility) explained the two prior `MemoryError` failures; corrected (real 2,141-cell scope, `n_jobs=1`) refit succeeded: edge-level Pearson r=0.981, full-ranking Spearman ρ=0.9994 (dense)/0.895 (pruned K=20), HES6 rank 12→12 identical at the pruned level |
| Confounders beyond dissociation-stress (cell cycle, sequencing depth, batch, PDX source) | **Implemented & verified (2026-10-12, GRN-011)** — cell-cycle target-exclusion: zero sensitivity. Depth/complexity: HES6/FOS/KLF6/YBX1 flagged as residually associated (characterization only). **A genuine refit excluding the GRN scope's single dominant sample found a major rank-sensitivity result** (top-30 Spearman ρ=0.566, below the 0.7 threshold; HES6 12→18, YBX1 4→13, ASCL1 7→30) — a new, distinct caveat, separate from (and not detected by) the seed-stability result above |
| External dataset validation | **Planned, not started** |

**Phase 5 overall: COMPLETE (as scoped), updated 2026-10-12, DepMap inputs corrected 2026-11-24.** The original unpruned-network limitation is fixed (Phase 3), the dissociation-stress confound is quantified (Phase 4A), independent model-fit (seed) reproducibility is positively demonstrated (GRN-008), the remaining confounder axes are tested (GRN-011), a composition-vs-cell-count control (GRN-013) separated those two effects, and the full three-tier evidence scoring (REG-004), the literal minimum-evidence decision rule (REG-005), and a composite ranking (REG-007) are implemented and applied to the real top-30 candidate list. **Result: 0/30 candidates meet REG-005's discovery-stage bar** — unchanged by the DEF-035 correction, since the rule's logic was always correct (only its DepMap input was wrong). Under the composite ranking (REG-007), **SOX4 is the top-ranked candidate** (not HES6, which was reported as the leader before DEF-035 was found and fixed); SOX4 fails REG-005 on exactly one clause (composition-sensitivity, by a larger margin than HES6's previous Δ). No regulator in this network should be treated as more than a discovery-stage candidate. See `results/reports/phase5_grn011_2026-10-12/reg004_reg005_candidate_report.md` and `reg007_composite_ranking_report.md`, and `defect_register.md` DEF-035.

---

## Phase 6 — Regulator validation & computational reprogramming

| Item | Status | Evidence |
|---|---|---|
| CTP/CTPS module (`cellreset/ctp/*.py`, `config/ctps.yaml`) | **Planned, not started** — all four `.py` files are 0 bytes; `__init__.py` explicitly documents them as "not yet implemented"; config file is 0 bytes |
| LINCS/L1000/CMap perturbation data or code | **Confirmed absent** — `perturbation.py` is 0 bytes; no LINCS/L1000/CMap file or reference anywhere in `data/`; only "cmap" hits are matplotlib colormap keywords |
| DepMap functional validation (as a standalone Phase 6 activity, distinct from Phase 5's candidate scoring) | **Does not exist as separate activity** — the only real DepMap validation that ran is Phase 5's candidate-scoring step; nothing additional was run under a "Phase 6" label |
| Resistant-state vs. therapy-sensitive reference signature definition | **Confirmed absent** — no code anywhere defines or compares such signatures |
| Computational reversal/signature-distance score | **Confirmed absent** |
| Candidate interventions/compounds nominated | **Confirmed absent — none proposed anywhere in code or reports** |
| Notebooks intended for this phase (`06_ctp_discovery.ipynb`, `07_ctps.ipynb`) | **Confirmed absent (empty, 0 bytes)** |
| Experimental validation feasibility | **Structural constraint, not a gap to close** — purely computational, public-data project with no lab access; stated plainly, not treated as a missing deliverable |

**Phase 6 overall: NOT STARTED, by a formal NO-GO decision (2026-10-12, `PERT-001`), not merely by omission.** Phase 5's prerequisites are now complete (see above) — Phase 6 is blocked by the project's own literal 5-condition decision rule, which fails on two independent grounds: no candidate meets REG-005's evidence bar (Goal B condition), and no perturbation data/method exists (`perturbation.py` is still a 0-byte stub, condition 3, unchanged). See `results/reports/phase5_grn011_2026-10-12/phase6_gate_assessment.md`. Goal C (nominate interventions) currently has zero implementation of any kind, and this session confirms that is the correct state given current evidence, not an oversight.

---

## Cross-cutting

| Item | Status | Evidence |
|---|---|---|
| Test suite | **Implemented & verified** — 338/338 passing, re-run fresh 2026-11-21 (234.72s), independent of any prior report (338 = 334 from the prior session's final run + 4 new regression tests added this session for STAT-005/STAT-006) |
| `results/` (all reports, logs, figures) tracked in git | **Reports tracked, figures/logs deliberately not (corrected 2026-11-21, R17/PKG-003)** — `.gitignore` excludes `results/*` but re-includes `!results/reports/`; `git ls-files results/reports` returns 74 tracked files, confirmed empirically. This correction landed in commit `a13cc95`, before this matrix's own prior claim was written — the prior claim was stale, not a live gap. `results/figures/` (6.9MB) and `results/logs/` (119KB) remain untracked by design |
| Disk free space | **10.8 GB free of 237 GB (96% used, re-checked 2026-11-21)** — stable relative to the ~10GB figure from the prior session, not continuing to decline this session |
