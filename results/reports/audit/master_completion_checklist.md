# Master Completion Checklist — CELL-RESET v8.0

Audit date: **2026-10-10**. Deadline: **2026-12-31 23:59 America/Chicago** (82 days remaining). Full per-feature detail (status, priority, estimated effort, target date, blockers, acceptance criteria) lives in `feature_registry.csv` — this document is the readable index and narrative companion. Defect IDs (DEF-NNN) referenced below are fully detailed in `defect_register.md`.

Status vocabulary used throughout: `NOT_INSPECTED`, `NOT_STARTED`, `IN_PROGRESS`, `IMPLEMENTED_UNVERIFIED`, `TESTING`, `BLOCKED`, `FAILED`, `COMPLETE_VERIFIED`, `CUT_FROM_SCOPE`, `OBSOLETE_PENDING_APPROVAL`. A feature is marked `COMPLETE_VERIFIED` only when its documented acceptance criteria (in `feature_registry.csv`) were actually checked against code/data this audit — not because a file exists or a test merely runs.

## Index by subsystem

| Subsystem | Prefix | Goal | Features | Complete | Cut from scope | Remaining (not started / in progress / unverified / blocked / failed) |
|---|---|---|---|---:|---:|---:|
| [Data ingestion](#data-ingestion-data) | DATA | A | 7 | 2 | 0 | 5 |
| [Preprocessing & integration](#preprocessing--integration-prep) | PREP | A | 5 | 4 | 0 | 1 |
| [Cell annotation & candidate states](#cell-annotation--candidate-states-annot) | ANNOT | A | 10 | 7 | 0 | 3 |
| [Statistical analysis / validation layer](#statistical-analysis--validation-layer-stat) | STAT | A | 7 | 4 | 0 | 3 |
| [Trajectory analysis](#trajectory-analysis-traj) | TRAJ | A | 6 | 4 | 1 | 1 |
| [GRN inference](#grn-inference-grn) | GRN | B | 11 | 8 | 0 | 3 |
| [Regulator validation](#regulator-validation-reg) | REG | B | 6 | 5 | 0 | 1 |
| [Computational reprogramming (Goal C)](#computational-reprogramming-goal-c-pert) | PERT | C | 6 | 1 | 3 | 2 |
| [Reproducibility & infra](#reproducibility--infra-repro) | REPRO | — | 10 | 2 | 0 | 8 |
| [Scientific reporting](#scientific-reporting-doc) | DOC | A/B/C | 6 | 1 | 0 | 5 |
| [Packaging & delivery](#packaging--delivery-pkg) | PKG | A/B/C | 4 | 0 | 0 | 4 |
| **Total** | | | **78** | **38** | **4** | **36** |

*Updated 2026-10-10 (same day, post-audit fix session): REPRO-001 and the newly-discovered REPRO-009 are now `COMPLETE_VERIFIED` (commit `a13cc95`); REPRO-010 (git-history cleanup decision) was added, `BLOCKED` pending human authorization. Total feature count rose from 75 to 77.*

*Updated 2026-10-10/11 (Phase 2 — resistance-score bug fix): ANNOT-004, ANNOT-005, ANNOT-006, STAT-002, STAT-003 are now `COMPLETE_VERIFIED` (DEF-001 resolved). Focal-cluster identity (cluster 7) unchanged throughout; the VIM-removal circularity verdict flipped from `True` to `False` — a real finding, documented in `defect_register.md` and appended as a dated correction to `results/reports/validation/validation_report.md`.*

*Updated 2026-10-11 (Phase 3 — GRN pruning): GRN-004 is now `COMPLETE_VERIFIED` (DEF-006 resolved: top-K-per-target pruning implemented, K=20, 13 new tests). A new defect, DEF-034 (DE/trajectory evidence-wiring circularity in `run_grn_candidate_analysis.py`), was discovered and resolved in the same session. GRN-007/GRN-008/REG-004/REG-005 remain not started — pruning does not by itself validate any candidate or clear the already-documented dissociation-stress confound. See `results/reports/grn/phase3_grn_pruning_report_2026-10-11.md`.*

*Updated 2026-10-11 (Phase 4 — GRN confounder/stability): GRN-007 re-scoped (the registry's original definition conflated the already-completed cluster-level dissociation-stress check with an actually-never-done GRN-ranking-level one) and now `COMPLETE_VERIFIED` for the ranking-level sensitivity analysis specifically; the original "cell cycle/depth/batch/PDX source" scope is split out as new feature `GRN-011` (`NOT_STARTED`). GRN-008 formally `BLOCKED` with current-session resource evidence (525MB-1.78GB free RAM, below the 3.1GB that already failed a refit). See `results/reports/phase4_grn_robustness_2026-10-11/`. **Incidental correction**: this update's direct recount of every checkbox in this document found the Total row had been undercounting `COMPLETE_VERIFIED` by 1 even before this phase's own change (a pre-existing bookkeeping drift, not something this phase caused) — the Total row's Complete/Remaining figures below are now a direct checkbox count, not a carried-forward delta.*

*Updated 2026-10-11 (same-day closeout session — Phase 4 closeout, GRN-008 decision, REG-003): REG-003 is now `COMPLETE_VERIFIED` — the 26 DepMap CRISPR-tested SCLC lines are NOT subtype-representative of the PDX cohort (χ²=12.87, p=0.0049), qualifying (not discarding) every DepMap-based candidate claim. GRN-008, marked `BLOCKED` just above, was then found to have been blocked by a real scope bug (the refit script never overrode `target_n_cells`, so both "failures" actually ran a ~12x-larger unintended scope) rather than true infeasibility; fixed (a tested `n_jobs` config option) and re-attempted correctly — succeeded (edge-level Pearson r=0.981, full-ranking Spearman rho=0.9994 dense/0.895 pruned, HES6 rank 12→12 identical at the pruned level). GRN-008 is now `COMPLETE_VERIFIED`. See `results/reports/phase4_grn_robustness_2026-10-11/grn008_decision.md` and `results/reports/reg003_depmap_subtype_representativeness_2026-10-11/`.*

*Updated 2026-10-12 (GRN-011 + independent Phase 4 re-review): GRN-011 is now `COMPLETE_VERIFIED` — cell-cycle target-exclusion shows zero sensitivity, depth/complexity residual correlation flags HES6/FOS/KLF6/YBX1 (characterization only), and a genuine bounded refit excluding the GRN scope's single dominant sample (29.1% of cells) found a **major** rank-sensitivity result (top-30 Spearman rho=0.566, below the 0.7 threshold; HES6 12→18, YBX1 4→13, ASCL1 7→30). No input gap remains before REG-004/REG-005. Independent re-review of Phase 4 also caught and fixed two real issues, both corrected with dated addenda rather than silent edits: (1) REG-003's chi-square test had 3/4 expected cell counts below the standard reliability threshold — an exact Monte Carlo test was added and confirms the original finding (exact p=0.0074 vs. the original asymptotic p=0.0049); (2) `phase4_candidate_evidence_table.csv`'s ASCL1 row incorrectly stated "not in pruned top-30" when ASCL1 is actually rank 7, contradicted by Phase 4A's own same-session output — corrected. This update's direct recount (same discipline as 2026-10-11's) found one more pre-existing bookkeeping drift, independent of this session's own changes: **TRAJ-006's checkbox was `[ ]` despite its own status label reading `CUT_FROM_SCOPE`** (every other `CUT_FROM_SCOPE` line uses `[x]`) — fixed for internal consistency; this did not change the Total row's Cut-from-scope count (already correctly 4, counting by status label, not checkbox glyph) but did change the raw `[x]` grep count from 38 to 39, now matching Complete(35)+Cut(4)=39 exactly. Total Complete=35/78, Cut=4, Remaining=39 (35+4+39=78); the GRN subsystem row moves from 7/4 to 8/3 complete/remaining.*

*Updated 2026-10-12 (REG-004, REG-005, PERT-001 — Phase 5 completion and Phase 6 gate): REG-004 and REG-005 implemented, tested (16+14 tests), and run against the real pruned-network top-30. **REG-005's literal, pre-committed rule finds 0/30 candidates `MEETS_DISCOVERY_STAGE_CRITERIA`** — HES6 fails on exactly one clause (the new, mandatory dominant-dataset-composition-sensitivity clause, rank 12→18); FOS/KLF6 fail on exactly one (pre-existing dissociation-stress-panel membership). See `results/reports/phase5_grn011_2026-10-12/reg004_reg005_candidate_report.md`. PERT-001 (the Phase 6 gate decision) is now also `COMPLETE_VERIFIED`: **decision is NO-GO** — the project's own literal 5-condition rule fails on two conditions (Goal B credible evidence per REG-005's result, and perturbation data/method availability, unchanged). No Phase 6 implementation was performed. Direct recount: Total Complete=38/78, Cut=4, Remaining=36 (38+4+36=78); REG moves from 3/3 to 5/1 complete/remaining; PERT moves from 0/3 to 1/2 complete/remaining.*

The "Remaining" column collapses `NOT_STARTED`, `IN_PROGRESS`, `IMPLEMENTED_UNVERIFIED`, `BLOCKED`, and `FAILED` into one count for this index; `feature_registry.csv` carries the exact status of every individual feature — use that file, not this table, when the distinction between e.g. "FAILED" (a known, fixable defect) and "NOT_STARTED" (no work begun) matters.

**Denominator note** (figures updated 2026-10-12 via direct recount, twice this day — see both addenda above): **38/78 `COMPLETE_VERIFIED`** (49%) counts *features*, not effort or lines of code, and treats Goal-C features that are formally `CUT_FROM_SCOPE` as closed-but-not-complete (they are intentionally excluded, not finished). If the 4 `CUT_FROM_SCOPE` features (3 PERT + 1 TRAJ) and the FAILED-but-cheap cosmetic fixes are set aside, the ratio of Goal A+B features that are either complete or on a documented ≤1-week fix path is considerably higher — but that is a different, softer denominator and is reported separately in `remaining_work_estimate.md`, not conflated with this count.

---

## Data ingestion (DATA)

Phase 1. Goal A. 7 features, 2 complete, 3 failed (fixable), 2 blocked on human authorization.

- [x] **DATA-001** Dataset registry and routing — `COMPLETE_VERIFIED`
- [x] **DATA-002** Per-dataset ingestion + validation JSON — `COMPLETE_VERIFIED`
- [ ] **DATA-003** Ingestion run traceability — `FAILED` (DEF-011: stale/wrong-version logs don't match the actual data-producing run)
- [ ] **DATA-004** Explicit `treatment_class` mapping table independent of `dataset_name` string-matching — `IMPLEMENTED_UNVERIFIED` (DEF-012)
- [ ] **DATA-005** DepMap provenance documentation — `NOT_STARTED` (DEF-027)
- [ ] **DATA-006** `Raw.h5ad` disposition — `BLOCKED` on human authorization (DEF-030)
- [ ] **DATA-007** Duplicate DepMap CSV disposition — `BLOCKED` on human authorization (DEF-029)

## Preprocessing & integration (PREP)

Phase 2. Goal A. 5 features, 4 complete — the best-supported subsystem in the project.

- [x] **PREP-001** QC filtering — `COMPLETE_VERIFIED`
- [x] **PREP-002** Normalization + HVG (2000 genes, verified via direct h5ad read) — `COMPLETE_VERIFIED`
- [x] **PREP-003** Harmony integration (121,227×9,306, verified in 3 independent sources) — `COMPLETE_VERIFIED`
- [x] **PREP-004** Raw counts preservation — `COMPLETE_VERIFIED`
- [ ] **PREP-005** Fresh end-to-end reproduction from raw inputs — `NOT_STARTED`, blocked by disk margin (DEF-028)

## Cell annotation & candidate states (ANNOT)

Phase 3. Goal A. 10 features. Core findings (clustering, malignant calling, Cluster 7 vs. 5 comparison) are solid; several secondary robustness/interpretation claims need correction before they can be cited without qualification.

- [x] **ANNOT-001** Leiden clustering (10 @ res 0.8) — `COMPLETE_VERIFIED`
- [x] **ANNOT-002** Malignant cell identification — `COMPLETE_VERIFIED`
- [x] **ANNOT-003** Resistance score (malignant-only, bug-fixed in `discovery.py`) — `COMPLETE_VERIFIED`
- [x] **ANNOT-004** Propagate fix to `circularity.py` — `COMPLETE_VERIFIED` (DEF-001 resolved 2026-10-10; focal cluster unchanged, but the VIM-removal circularity verdict flipped True→False — a real, documented finding, not a regression)
- [x] **ANNOT-005** Propagate fix to `sensitivity.py` — `COMPLETE_VERIFIED` (DEF-001 resolved; all numbers unchanged post-fix)
- [x] **ANNOT-006** Propagate fix to `validation/pipeline.py` pseudobulk focal-cluster selection — `COMPLETE_VERIFIED` (DEF-001 resolved; pseudobulk DE results byte-identical post-fix)
- [x] **ANNOT-007** Cluster 7 vs. 5 comparison — `COMPLETE_VERIFIED`
- [ ] **ANNOT-008** Reconcile VIM-removal subtype-rank instability — `FAILED` (DEF-002)
- [ ] **ANNOT-009** Reconcile `priority_score` vs. headline narrative — `FAILED` (DEF-004)
- [ ] **ANNOT-010** Investigate cluster 7's own top markers vs. SCLC-Y label — `NOT_STARTED` (DEF-005)

## Statistical analysis / validation layer (STAT)

Cross-cutting with Phase 3. Goal A. 7 features.

- [x] **STAT-001** Pseudobulk DE infrastructure (pydeseq2) — `COMPLETE_VERIFIED`
- [x] **STAT-002** VIM-removal circularity test — `COMPLETE_VERIFIED` (re-run post-fix; verdict changed True→False, see ANNOT-004)
- [x] **STAT-003** Threshold-perturbation sweep — `COMPLETE_VERIFIED` (re-run post-fix; numbers unchanged)
- [x] **STAT-004** Leave-one-sample-out sensitivity — `COMPLETE_VERIFIED` (correctly malignant-filtered; reporting-language fix only, DEF-003)
- [ ] **STAT-005** Harden silent broad except in `cluster_comparison.py` — `NOT_STARTED` (DEF-025)
- [ ] **STAT-006** Harden silent fallback in duplicate-detection — `NOT_STARTED` (DEF-026)
- [ ] **STAT-007** Paired naive-vs-treated same-cell-line comparison — `IMPLEMENTED_UNVERIFIED` (confirmed correctly malignant-filtered this audit; needs consumption/documentation check)

## Trajectory analysis (TRAJ)

Phase 4. Goal A. 6 features. Mechanically sound, honestly reports a negative result.

- [x] **TRAJ-001** Two independently-derived root candidates — `COMPLETE_VERIFIED`
- [x] **TRAJ-002** Root-sensitivity quantification (ρ=-0.259) — `COMPLETE_VERIFIED`
- [x] **TRAJ-003** PAGA connectivity (negative result preserved) — `COMPLETE_VERIFIED`
- [x] **TRAJ-004** Late-pseudotime DDR/HR genes (pseudobulk resolution) — `COMPLETE_VERIFIED`
- [ ] **TRAJ-005** Automate `phase4_final_report` generation — `FAILED` (DEF-022, currently hand-assembled)
- [x] **TRAJ-006** Add a 3rd/4th pseudotime root — `CUT_FROM_SCOPE` by default (DEF-024, optional strengthening only)

## GRN inference (GRN)

Phase 5. Goal B. 10 features. Real, executed, heavily cross-checked — and the location of the project's single biggest open scientific limitation.

- [x] **GRN-001** Stratified malignant-cell subsampling — `COMPLETE_VERIFIED`
- [x] **GRN-002** TF panel construction — `COMPLETE_VERIFIED`
- [x] **GRN-003** Native ExtraTrees GENIE3-equivalent inference (221,831 edges) — `COMPLETE_VERIFIED`
- [x] **GRN-004** Top-K-per-target network pruning — `COMPLETE_VERIFIED` (DEF-006 resolved 2026-10-11; K=20, 13 new tests, dense_network_warning False post-fix)
- [ ] **GRN-005** Second reproducibility rerun at pilot scale — `NOT_STARTED` (DEF-007), unblocked (GRN-004 complete) but not yet attempted + disk check
- [x] **GRN-006** Candidate ranking by summed importance (not raw degree) — `COMPLETE_VERIFIED`
- [x] **GRN-007** Dissociation-stress confounder sensitivity of the pruned-network ranking — `COMPLETE_VERIFIED` (2026-10-11, Phase 4A). Quantified via post-hoc regulator/target exclusion (no refit): HES6 rank 12→6/6/10 across variants (never collapses); FOS/JUN/JUNB lose 27-32% summed importance under stress-target exclusion vs. 12-15% for non-stress comparators — the confound is real but partial, not total. Re-scoped from the registry's original (broader) definition; see `GRN-011` for the remaining cell-cycle/depth/batch/PDX-source confounders this did not cover.
- [x] **GRN-008** Stability/bootstrap resampling (independent model-fit reproducibility) — `COMPLETE_VERIFIED` (2026-10-11, closeout session). A scope bug in the refit script (never overrode `target_n_cells`, so both earlier "failures" ran a ~12x-larger unintended scope) was found and fixed; a tested `n_jobs=1` config option fixed the actual memory bottleneck. Corrected refit succeeded: edge-level Pearson r=0.981, full-ranking Spearman rho=0.9994 (dense)/0.895 (pruned K=20), HES6 rank 12→12 identical at the pruned level. See `grn008_decision.md`/`grn008_stability_results.json`.
- [ ] **GRN-009** Fix `depmap_validation.py` field-name mismatch — `FAILED` (DEF-008)
- [ ] **GRN-010** Fix stale exceptions docstring — `FAILED` (DEF-009, cosmetic)
- [x] **GRN-011** Confounder testing beyond dissociation-stress (cell cycle, depth, batch, PDX source) — `COMPLETE_VERIFIED` (2026-10-12). Cell-cycle target-exclusion: zero sensitivity. Depth/complexity: HES6/FOS/KLF6/YBX1 flagged as residually associated (characterization, no rank change). **Dominant-sample genuine refit (major finding)**: excluding the GRN scope's single largest sample (29.1% of cells) drops top-30 Spearman rho to 0.566 (below the 0.7 threshold) — HES6 12→18, YBX1 4→13, ASCL1 7→30. `cell_line` composition differs from the pool by sampling design (disclosed, not a defect); `source_hint` is well-preserved. See `results/reports/phase5_grn011_2026-10-12/grn011_results_report.md`.

## Regulator validation (REG)

Phase 5/6a. Goal B. 6 features.

- [x] **REG-001** DepMap SCLC line identification (77 lines, exact-match) — `COMPLETE_VERIFIED`
- [x] **REG-002** DepMap CRISPR essentiality test (HES6/KLF6 significant, ASCL1 negative) — `COMPLETE_VERIFIED`
- [x] **REG-003** Cross-reference DepMap subtypes vs. PDX cohort subtypes — `COMPLETE_VERIFIED` (2026-10-11). Finding: NOT representative (χ²=12.87, p=0.0049) — the 26 CRISPR-tested lines are enriched for SCLC-N/Y, under-represent the cohort's dominant SCLC-A
- [x] **REG-004** Non-circular candidate-vs-marker distinction, applied to pruned network — `COMPLETE_VERIFIED` (2026-10-12). `cellreset/grn/reg004_scoring.py`, 16 tests, applies the existing discovery/validation/stability 3-tier design to the full pruned-network top-30, sourced from the DEF-034-fixed rescoring (not the stale `candidate_analysis.json`). Stability kept as 3 separate named axes (seed/cell-cycle/dominant-dataset-composition), never merged
- [x] **REG-005** Minimum-evidence rule for naming a "master regulator" — `COMPLETE_VERIFIED` (2026-10-12). `cellreset/grn/reg005_decision_rule.py`, 14 tests (incl. a direct test that seed-stability cannot override the composition-sensitivity clause). Applied to the real top-30: **0/30 `MEETS_DISCOVERY_STAGE_CRITERIA`** — HES6 fails on exactly one clause (new composition-sensitivity), FOS/KLF6 fail on exactly one (pre-existing stress-confound). See `reg004_reg005_candidate_report.md`
- [ ] **REG-006** DepMap provenance doc (cross-link to DATA-005) — `NOT_STARTED`

## Computational reprogramming (Goal C) (PERT)

Phase 6. Goal C — conditional. 6 features. **This subsystem does not exist as code today** and is the project's primary cuttable scope.

- [x] **PERT-001** Formal Phase 6 go/no-go decision — `COMPLETE_VERIFIED` (2026-10-12). **Decision: NO-GO.** The literal 5-condition rule (`deadline_execution_plan.md` lines 130-139) applied as written: condition 2 (Goal B credible evidence, per REG-005's own rule) is FALSE (0/30 candidates pass); condition 3 (perturbation data/method available) remains FALSE (no LINCS/CMap data, none acquired this session). See `results/reports/phase5_grn011_2026-10-12/phase6_gate_assessment.md`. No Phase 6 implementation performed
- [ ] **PERT-002** Resistant-vs-reference signature definition — `NOT_STARTED`, contingent on PERT-001
- [ ] **PERT-003** Computational reversal/distance score — `NOT_STARTED`, contingent on PERT-002
- [x] **PERT-004** LINCS/CMap data acquisition — `CUT_FROM_SCOPE` (DEF-019; disk constraint + no authorization)
- [x] **PERT-005** CTP/CTPS composite scoring module — `CUT_FROM_SCOPE` by default (DEF-018), pending PERT-001
- [x] **PERT-006** Candidate intervention/compound nomination — `CUT_FROM_SCOPE` by default, pending PERT-001/003

## Reproducibility & infra (REPRO)

Cross-cutting. 10 features (8 original + 2 newly discovered 2026-10-10). **REPRO-001 and REPRO-009 are now done** — both verified fixed in commit `a13cc95` on 2026-10-10, the same day as the audit.

- [x] **REPRO-001** Track `results/reports/` in git — `COMPLETE_VERIFIED` (DEF-014 resolved; 40 files now tracked)
- [x] **REPRO-009** Fix case-insensitive path drift (`Data`/`Results`/`Figures`/`Notebooks`/`Scripts` → lowercase) — `COMPLETE_VERIFIED` (DEF-032, newly discovered and fixed the same session — see `defect_register.md`; this was a more severe cross-platform reproducibility break than REPRO-001 itself)
- [ ] **REPRO-010** Decide whether to rewrite git history to remove ~850MB of DepMap CSVs committed in `b9a8d04` — `BLOCKED` on human authorization (DEF-033, newly discovered; not required for Dec 31 completion)
- [ ] **REPRO-002** Reconcile dependency manifests with installed packages — `FAILED` (DEF-010)
- [ ] **REPRO-003** Consistent seed-declaration mechanism — `NOT_STARTED` (DEF-015, optional)
- [ ] **REPRO-004** Regenerate/remove stale `project_structure.txt` — `NOT_STARTED` (DEF-016)
- [ ] **REPRO-005** Remove zero-byte legacy shadow modules — `NOT_STARTED` (DEF-017)
- [ ] **REPRO-006** Orphaned `notebooks/data`/`notebooks/results` disposition — `BLOCKED` on human authorization (DEF-021)
- [ ] **REPRO-007** Fix hardcoded/miscapitalized paths in generated metadata — `NOT_STARTED` (DEF-013)
- [ ] **REPRO-008** Rewrite README to match actual phase statuses — `NOT_STARTED` (DEF-031, DEF-020)

## Scientific reporting (DOC)

Cross-cutting, Goals A/B/C. 6 features.

- [x] **DOC-001** Scientific validity matrix — `COMPLETE_VERIFIED` (delivered this audit as `scientific_validity_matrix.md`)
- [ ] **DOC-002** Statistics appendix (effect sizes + uncertainty, consolidated) — `NOT_STARTED`, blocked on ANNOT-004/005/006, GRN-007/008
- [ ] **DOC-003** Regenerate all headline figures post-fix — `NOT_STARTED`, blocked on ANNOT-004/005/006
- [ ] **DOC-004** Limitations section — `NOT_STARTED`, blocked on PERT-001
- [ ] **DOC-005** Final manuscript/report + abstract + references — `NOT_STARTED`, blocked on DOC-002/003/004 — **critical path**
- [ ] **DOC-006** Non-board presentation materials (if required) — `NOT_STARTED`, blocked on DOC-005

## Packaging & delivery (PKG)

Cross-cutting, final-stage gate. 4 features.

- [ ] **PKG-001** Fresh reproducibility spot-check — `NOT_STARTED`, blocked on DOC-005
- [ ] **PKG-002** Final claims audit — `NOT_STARTED`, blocked on DOC-005, PKG-001 — **critical path**
- [ ] **PKG-003** Archival/version-control final state check — `NOT_STARTED`, blocked on REPRO-001
- [ ] **PKG-004** Final freeze and submission packaging — `NOT_STARTED`, blocked on PKG-002/003 — **last critical-path item**

---

## How to use this checklist

- Filter by phase/goal/priority/status/blocker: use `feature_registry.csv` (one row per feature, all these fields present as columns).
- Identify incomplete dependencies of a feature: look up its `blockers` column in the CSV, then recursively look up each blocker's own status.
- Calculate remaining effort: sum `remaining_effort_hours_estimate` in the CSV, filtered as needed — see `remaining_work_estimate.md` for pre-computed rollups by subsystem/goal/severity.
- Critical path: see `dependency_graph.md`.
