# Next Session Handoff — CELL-RESET v8.0 (Post GRN-011 / Phase 4 Commit)

Updated: 2026-10-12, end of the "Phase 4 Review and Commit, Phase 5 Execution, and GRN-011" session. Phase 4 (closeout session's changes) plus this session's GRN-011 work were reviewed, tested, and committed this session — see the final response's repository-state section for the exact commit hash.

## What just got done (this session)

1. **Phase 4 independently re-reviewed before committing**: every specific numeric claim re-verified directly against raw JSON (GRN-008's r=0.981/ρ=0.9994/0.895/HES6 12→12; REG-003's χ²=12.87/p=0.0049) — all exact. Code diff (`types.py`/`network.py`'s `n_jobs` change, `test_network.py`'s new tests) confirmed backward-compatible. Two real issues found and fixed during this review (not pre-existing knowledge, newly caught): (a) REG-003's chi-square test had 3/4 expected cell counts below the standard reliability threshold — added `exact_multinomial_gof_pvalue` (Monte Carlo, 8 new tests), confirms the finding holds (exact p=0.0074 vs. the original asymptotic p=0.0049); (b) `phase4_candidate_evidence_table.csv`'s ASCL1 row said "not in pruned top-30," directly contradicted by Phase 4A's own same-session output (ASCL1 is rank 7) — corrected.
2. **GRN-011 completed** (`cellreset/grn/grn011_confounders.py`, 14 tests; `scripts/run_grn011_confounder_analysis.py`, `scripts/run_grn011_dominant_dataset_refit.py`): cell-cycle target-exclusion shows zero rank sensitivity for every candidate. Depth/complexity residual correlation flags HES6/FOS/KLF6/YBX1 (technical characterization, no rank change). **Major finding**: a genuine, bounded refit excluding the GRN scope's single dominant sample (29.1% of cells, `n_jobs=1`, 1,519 cells, completed in 1,319.3s with no resource failure) found the ranking materially changes (top-30 Spearman ρ=0.566, below the 0.7 threshold) — HES6 12→18, YBX1 4→13, ASCL1 7→30 all cross the material-change threshold. `cell_line` composition differs from the pool by sampling design (disclosed, not a defect, χ²=30.87/p=0.0003); `source_hint` is well-preserved (χ²=0.30/p=0.58).
3. **Phase 5 gate reaffirmed CONDITIONAL GO**, with a sharper, more specific condition: REG-005's eventual minimum-evidence rule must carry HES6's dominant-sample-composition-sensitivity as its own named clause, separate from (not merged with) GRN-008's seed-stability clause. No input gap remains before REG-004/REG-005 — both are Phase 5 implementation work, explicitly not performed this session.
4. **Registries updated and a pre-existing bookkeeping drift fixed**: `feature_registry.csv` (GRN-011 → `COMPLETE_VERIFIED`; REG-004/REG-005 dependency notes updated), `dependency_graph.md` (its own "22/75 complete" rollup had gone stale — recomputed directly to 35/78), `master_completion_checklist.md` (same staleness found and fixed; also fixed a TRAJ-006 checkbox/status-label mismatch unrelated to this session's own edits), `scientific_risk_register.md` (new entry R25 for the dominant-sample-sensitivity finding), `scientific_validity_matrix.md`, `resource_and_storage_audit.md` (documented memory volatility on a sub-minute timescale, new information), `phase_status_matrix.md`, `deadline_execution_plan.md`, `audit_evidence_index.md`.
5. Nothing was deleted or overwritten: every prior report, the original `grn_network_edges.csv`/`grn_network_edges_pruned_top20.csv`, and all Phase 4 evidence remain exactly as they were, with corrections appended, not substituted.

## The single highest-value next action

1. **Begin Phase 5 implementation strictly within the CONDITIONAL GO's permitted scope** (`phase4_grn_robustness_2026-10-11/phase5_gate_assessment.md`, including its 2026-10-12 addendum, and `phase5_grn011_2026-10-12/phase5_execution_plan.md`): apply the existing discovery-score framework (REG-004) to the full candidate list, then write REG-005's minimum-evidence rule as a literal pre-committed predicate — with an explicit, separate clause for dominant-sample-composition sensitivity (new this session), not merged with seed-stability.
2. No input gap remains. The only blockers possible now are implementation-time ones (writing the actual scoring/rule code), not missing evidence.

## Prerequisites

None beyond what already exists. Disk: 14GB free, stable. Memory: confirmed more volatile on a sub-minute timescale than previously documented (423MB-2.56GB swings within under a minute observed this session) — Phase 5's own planned work is cheap post-hoc analysis of already-saved JSON/CSV (no new model fit), so this should not block it; reuse the `n_jobs=1` pattern with a fresh, multi-reading memory check immediately before launch for any future GRN refit (GRN-011's own bounded refit succeeded at a ~1.3GB sustained reading, smaller/faster than GRN-008's).

## Open items not addressed this session (explicitly out of scope, not forgotten)

- **R14** (treatment/dataset-of-origin confounding, a 2-way `dataset_name` × `treatment_class` × `leiden` table) remains open — adjacent to but distinct from GRN-011's GRN-ranking-specific remit; not attempted here to avoid silently expanding GRN-011's approved scope.
- An exhaustive 24-way leave-one-dataset-out sweep and a composition-matched cell-count control (to separate GRN-011's composition effect from the simultaneous 29% cell-count reduction in the one bounded refit) remain unresolved extensions.
- External (cross-dataset) validation remains "planned, not started" — every stability/sensitivity check this project has run, including GRN-011, is within-cohort.

## Success criteria

Reviewer confirms the diff matches this document's description; `git status` clean after the reviewer's own review of the committed state; `pytest tests/ -q` continues to pass (303/303 as of this session) with no further code changes.

## Failure criteria and fallback

None anticipated for this session's own work — every claim was independently re-verified against raw evidence before being written down, including two real issues this session caught in material believed-settled from the prior session. The one substantive new risk (R25, HES6/YBX1/ASCL1 dominant-sample sensitivity) is disclosed, not hidden, and has a clear path forward (REG-005 must name it explicitly).
