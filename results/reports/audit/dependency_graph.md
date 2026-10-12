# Dependency Graph & Critical Path — CELL-RESET v8.0

Audit date: 2026-10-10. Feature IDs reference `feature_registry.csv`.

**Status update (2026-10-12, Phases 3/4 closeout + GRN-011)**: GRN-004, GRN-007, GRN-008, GRN-011, and REG-003 are all now `COMPLETE_VERIFIED` (the diagram and table below are left as originally drawn for historical continuity, but the edges from these five nodes should be read as satisfied, not outstanding). GRN-008 was initially marked `BLOCKED` on resource grounds, then found to have been blocked by a real scope bug rather than true infeasibility; corrected and re-attempted successfully (edge-level Pearson r=0.981, full-ranking Spearman ρ=0.9994 dense/0.895 pruned) — see `results/reports/phase4_grn_robustness_2026-10-11/grn008_decision.md`. GRN-011 (cell cycle/depth/batch/PDX source) completed 2026-10-12: cell-cycle and depth/complexity axes show no/only-characterization-level sensitivity, but a bounded genuine refit excluding the GRN scope's single dominant sample (29.1% of cells) found a **major** rank-sensitivity result (top-30 Spearman ρ=0.566, below the 0.7 threshold; HES6 +6, YBX1 +9, ASCL1 +23 ranks) — a new, distinct caveat on HES6 not detected by GRN-008's seed-only stability test. See `results/reports/phase5_grn011_2026-10-12/grn011_results_report.md`. **No input gap now remains before REG-005** — writing and applying REG-005's minimum-evidence rule (and REG-004's full 3-tier scoring) is Phase 5 implementation work, not started this session (see `results/reports/phase5_grn011_2026-10-12/phase5_execution_plan.md`).

**Status update (2026-10-12, REG-004/REG-005/PERT-001)**: REG-004 and REG-005 are now also `COMPLETE_VERIFIED`. REG-005's literal, pre-committed rule, applied to the real pruned-network top-30, finds **0/30 `MEETS_DISCOVERY_STAGE_CRITERIA`** — HES6 fails on exactly its new, mandatory dominant-dataset-composition-sensitivity clause (rank 12→18); every other candidate fails on 1-3 clauses (dissociation-stress-panel membership, DepMap non-significance, composition sensitivity, or network rank outside the top-15). See `results/reports/phase5_grn011_2026-10-12/reg004_reg005_candidate_report.md`. **PERT-001 (the Phase 6 decision) is now also `COMPLETE_VERIFIED`: the decision is NO-GO**, per the project's own literal 5-condition rule (two conditions false — Goal B credible evidence per REG-005's result, and perturbation data/method availability). See `results/reports/phase5_grn011_2026-10-12/phase6_gate_assessment.md`. No Phase 6 implementation was performed. Everything downstream of PERT-001 (PERT-002/003) remains correctly un-authorized; PERT-004/005/006 remain `CUT_FROM_SCOPE` as before.

## Readable dependency map

```
REPRO-001 (git-track results/) ─────────────────────────────┐
                                                               │ (precondition: every later
DEF-028 disk check ──────────────────────────────────────────┤  feature's reports stay evidence)
                                                               │
ANNOT-003 (resistance-score fix, already done) ──┬──► ANNOT-004 (fix circularity.py)   ──┐
                                                  ├──► ANNOT-005 (fix sensitivity.py)    ──┼──► STAT-002, STAT-003 (re-run sensitivity analyses)
                                                  └──► ANNOT-006 (fix validation/pipeline.py) ──► STAT-007-adjacent pseudobulk re-run
                                                                                             │
                                                                                             ▼
                                                                                      DOC-002 (statistics appendix)
                                                                                             │
ANNOT-007 (cluster5v7 comparison, done) ──► ANNOT-008 (VIM/subtype caveat) ─┐               │
                                          └─► ANNOT-009 (priority_score reconcile) ──┤      │
                                          └─► ANNOT-010 (SCLC-Y marker check) ───────┤      │
                                                                                      ▼      ▼
GRN-003 (network inference, done) ──► GRN-004 (pruning) ──┬──► GRN-005 (repro rerun)       │
                                                            ├──► GRN-007 (confounders)       │
                                                            ├──► GRN-008 (stability)         │
                                                            └──► REG-004 (candidate-vs-marker)│
                                                                         │                    │
                                     REG-003 (DepMap subtype x-ref) ─────┼──► REG-005 (master-regulator evidence rule)
                                                                         │                    │
                                                                         ▼                    │
                                                              PERT-001 (Phase 6 go/no-go) ◄───┘
                                                                         │
                                        ┌────────────────────────────────┴──────────────────┐
                                        ▼ (if GO)                                             ▼ (if CUT, default)
                              PERT-002 → PERT-003 → PERT-006                        PERT-004/005/006 = CUT_FROM_SCOPE
                                        │                                                      │
                                        └──────────────────────┬───────────────────────────────┘
                                                                 ▼
                                                        DOC-004 (limitations section)
                                                                 │
DOC-003 (regenerate figures) ◄── ANNOT-004/005/006 ──────────────┤
                                                                 ▼
                                                        DOC-005 (final report) ◄── DOC-002, DOC-003, DOC-004
                                                                 │
                                                                 ▼
                                                        PKG-001 (repro spot-check)
                                                                 │
                                                                 ▼
                                                        PKG-002 (final claims audit) ◄── REPRO-001 (via PKG-003)
                                                                 │
                                                        PKG-003 (archival check) ──┘
                                                                 │
                                                                 ▼
                                                        PKG-004 (final freeze/packaging)
```

Trajectory (TRAJ-*) and most of REPRO-002..008 run in parallel alongside the main chain above — they feed into DOC-004/DOC-005 but do not block the ANNOT→GRN→PERT spine.

## Dependency table (hard vs. preference)

| Predecessor | Successor | Why | Hard or preference |
|---|---|---|---|
| ANNOT-003 | ANNOT-004, ANNOT-005, ANNOT-006 | The fix pattern (malignant-only filter) must exist and be tested once before being copied to 3 more sites | Hard |
| ANNOT-004/005/006 | STAT-002, STAT-003, DOC-002, DOC-003 | Sensitivity/circularity results and all figures derived from them are only valid after the fix lands | Hard |
| GRN-003 | GRN-004 | Pruning operates on the existing network; cannot prune a network that doesn't exist | Hard |
| GRN-004 | GRN-005, GRN-007, GRN-008, REG-004 | Reproducibility, confounder, and stability testing on the *pruned* network are the ones that matter for Phase 6 credibility; testing the unpruned network would need to be redone anyway | Hard |
| GRN-007, GRN-008, REG-003 | REG-005 | The minimum-evidence rule for naming a regulator needs confounder, stability, and representativeness evidence to be meaningful, not just declared | Hard |
| REG-005 | PERT-001 | The Phase 6 decision rule explicitly requires "Goal B has sufficiently credible evidence" | Hard |
| PERT-001 | PERT-002, PERT-003, PERT-004, PERT-005, PERT-006 | Nothing in Goal C should be built before the go/no-go decision is made | Hard |
| DEF-028 (disk check) | GRN-005, GRN-007, GRN-008, PREP-005, any PERT-004 stretch path | All of these write non-trivial temp/output data; must not run against an unknown disk margin | Hard |
| REPRO-001 | PKG-003 | Archival check requires reports to actually be tracked | Hard |
| DOC-002, DOC-003, DOC-004 | DOC-005 | Final report synthesizes all three | Hard |
| DOC-005 | PKG-001, PKG-002 | Can't spot-check or claims-audit a report that doesn't exist yet | Hard |
| TRAJ-005 (automate phase4 report) | — | No downstream feature strictly requires this; it's a reproducibility nicety | Preference, not hard |
| REPRO-003 (seed consistency), REPRO-004 (stale structure doc) | — | No downstream feature requires these | Preference, cuttable |
| TRAJ-006 (3rd/4th root) | DEF-024 caveat strength | Only strengthens an already-adequately-hedged claim | Preference, cuttable |

**Can proceed in parallel at any time, independent of the main chain**: PREP-005, REPRO-002 through REPRO-008 (except REPRO-001 which is prerequisite-critical), DATA-003/004/005/006/007, TRAJ-005/006, STAT-005/006.

## Remaining active work (rollups)

See `remaining_work_estimate.md` for the full numeric breakdown. Headline: **critical-path active work ≈ 55-70 hours**; **total remaining active work across all 49 non-complete, non-cut features ≈ 95-130 hours**. These are not the same number because a meaningful fraction of total effort (confounder testing, README rewrite, stale-doc cleanup, seed-consistency) is parallelizable or cuttable and does not sit on the critical path.

## Critical path (longest hard-dependency chain)

```
REPRO-001 (1h) → ANNOT-004/005/006 (7h) → GRN-004 (8h) → GRN-005 (1h active / ~1h wait)
  → GRN-007+GRN-008 (14h) → REG-003 (4h) → REG-005 (2h) → PERT-001 (2h, decision)
  → [PERT-002/003 (10h) if GO, else skip] → DOC-002+003+004 (13h) → DOC-005 (10h)
  → PKG-001 (2h) → PKG-002 (4h) → PKG-003 (1h) → PKG-004 (2h)
```

Critical-path active-hour sum (GO branch): ~81 hours. (CUT branch, skipping PERT-002/003's 10h: ~71 hours.) This is **active work**, not elapsed calendar time — elapsed time is longer due to decision-gate waiting, the ~51-minute-per-run GRN compute cost (small relative to review/writing time), and the part-time nature of the schedule. See `deadline_execution_plan.md` for the calendar mapping.

## Percentage of required features verified complete

**Recomputed directly from `feature_registry.csv`, twice on 2026-10-12** (the "22/75" figure originally here had gone stale across several completed sessions and is superseded, not merely restated): of the 78 total registered features, **38 are `COMPLETE_VERIFIED`** (49% by feature count — not by effort; the complete features are disproportionately the Phase 1-5 core work plus this session's GRN-011/REG-004/REG-005/PERT-001 resolutions, while remaining effort is concentrated in a smaller number of harder features like DOC-005). Of the 74 features that are **required** (excluding the 4 `CUT_FROM_SCOPE` Goal-C items), 38/74 = 51% are complete.
