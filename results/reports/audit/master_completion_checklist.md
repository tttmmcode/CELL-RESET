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
| [GRN inference](#grn-inference-grn) | GRN | B | 10 | 4 | 0 | 6 |
| [Regulator validation](#regulator-validation-reg) | REG | B | 6 | 2 | 0 | 4 |
| [Computational reprogramming (Goal C)](#computational-reprogramming-goal-c-pert) | PERT | C | 6 | 0 | 3 | 3 |
| [Reproducibility & infra](#reproducibility--infra-repro) | REPRO | — | 10 | 2 | 0 | 8 |
| [Scientific reporting](#scientific-reporting-doc) | DOC | A/B/C | 6 | 1 | 0 | 5 |
| [Packaging & delivery](#packaging--delivery-pkg) | PKG | A/B/C | 4 | 0 | 0 | 4 |
| **Total** | | | **77** | **30** | **4** | **43** |

*Updated 2026-10-10 (same day, post-audit fix session): REPRO-001 and the newly-discovered REPRO-009 are now `COMPLETE_VERIFIED` (commit `a13cc95`); REPRO-010 (git-history cleanup decision) was added, `BLOCKED` pending human authorization. Total feature count rose from 75 to 77.*

*Updated 2026-10-10/11 (Phase 2 — resistance-score bug fix): ANNOT-004, ANNOT-005, ANNOT-006, STAT-002, STAT-003 are now `COMPLETE_VERIFIED` (DEF-001 resolved). Focal-cluster identity (cluster 7) unchanged throughout; the VIM-removal circularity verdict flipped from `True` to `False` — a real finding, documented in `defect_register.md` and appended as a dated correction to `results/reports/validation/validation_report.md`.*

*Updated 2026-10-11 (Phase 3 — GRN pruning): GRN-004 is now `COMPLETE_VERIFIED` (DEF-006 resolved: top-K-per-target pruning implemented, K=20, 13 new tests). A new defect, DEF-034 (DE/trajectory evidence-wiring circularity in `run_grn_candidate_analysis.py`), was discovered and resolved in the same session. GRN-007/GRN-008/REG-004/REG-005 remain not started — pruning does not by itself validate any candidate or clear the already-documented dissociation-stress confound. See `results/reports/grn/phase3_grn_pruning_report_2026-10-11.md`.*

The "Remaining" column collapses `NOT_STARTED`, `IN_PROGRESS`, `IMPLEMENTED_UNVERIFIED`, `BLOCKED`, and `FAILED` into one count for this index; `feature_registry.csv` carries the exact status of every individual feature — use that file, not this table, when the distinction between e.g. "FAILED" (a known, fixable defect) and "NOT_STARTED" (no work begun) matters.

**Denominator note**: "22/75 COMPLETE_VERIFIED" (29%) counts *features*, not effort or lines of code, and treats Goal-C features that are formally `CUT_FROM_SCOPE` as closed-but-not-complete (they are intentionally excluded, not finished). If the 3 `CUT_FROM_SCOPE` Goal-C features and the FAILED-but-cheap cosmetic fixes are set aside, the ratio of Goal A+B features that are either complete or on a documented ≤1-week fix path is considerably higher — but that is a different, softer denominator and is reported separately in `remaining_work_estimate.md`, not conflated with this count.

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
- [ ] **TRAJ-006** Add a 3rd/4th pseudotime root — `CUT_FROM_SCOPE` by default (DEF-024, optional strengthening only)

## GRN inference (GRN)

Phase 5. Goal B. 10 features. Real, executed, heavily cross-checked — and the location of the project's single biggest open scientific limitation.

- [x] **GRN-001** Stratified malignant-cell subsampling — `COMPLETE_VERIFIED`
- [x] **GRN-002** TF panel construction — `COMPLETE_VERIFIED`
- [x] **GRN-003** Native ExtraTrees GENIE3-equivalent inference (221,831 edges) — `COMPLETE_VERIFIED`
- [x] **GRN-004** Top-K-per-target network pruning — `COMPLETE_VERIFIED` (DEF-006 resolved 2026-10-11; K=20, 13 new tests, dense_network_warning False post-fix)
- [ ] **GRN-005** Second reproducibility rerun at pilot scale — `NOT_STARTED` (DEF-007), unblocked (GRN-004 complete) but not yet attempted + disk check
- [x] **GRN-006** Candidate ranking by summed importance (not raw degree) — `COMPLETE_VERIFIED`
- [ ] **GRN-007** Confounder testing beyond dissociation-stress — `NOT_STARTED`, unblocked (GRN-004 complete), not yet attempted. FOS/JUN/JUNB remain top-3 pruned-network regulators — confound not cleared by pruning.
- [ ] **GRN-008** Stability/bootstrap resampling — `NOT_STARTED`, unblocked (GRN-004 complete), not yet attempted
- [ ] **GRN-009** Fix `depmap_validation.py` field-name mismatch — `FAILED` (DEF-008)
- [ ] **GRN-010** Fix stale exceptions docstring — `FAILED` (DEF-009, cosmetic)

## Regulator validation (REG)

Phase 5/6a. Goal B. 6 features.

- [x] **REG-001** DepMap SCLC line identification (77 lines, exact-match) — `COMPLETE_VERIFIED`
- [x] **REG-002** DepMap CRISPR essentiality test (HES6/KLF6 significant, ASCL1 negative) — `COMPLETE_VERIFIED`
- [ ] **REG-003** Cross-reference DepMap subtypes vs. PDX cohort subtypes — `NOT_STARTED`
- [ ] **REG-004** Non-circular candidate-vs-marker distinction, applied to pruned network — `IMPLEMENTED_UNVERIFIED`; GRN-004 unblocked, discovery score now computed on pruned network (DEF-034 evidence-wiring fix applied); validation/stability tiers still blocked on GRN-007/GRN-008
- [ ] **REG-005** Minimum-evidence rule for naming a "master regulator" — `NOT_STARTED`, blocked on REG-003/GRN-007/GRN-008
- [ ] **REG-006** DepMap provenance doc (cross-link to DATA-005) — `NOT_STARTED`

## Computational reprogramming (Goal C) (PERT)

Phase 6. Goal C — conditional. 6 features. **This subsystem does not exist as code today** and is the project's primary cuttable scope.

- [ ] **PERT-001** Formal Phase 6 go/no-go decision — `NOT_STARTED` — **P0, decision gate, 2026-11-09**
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
