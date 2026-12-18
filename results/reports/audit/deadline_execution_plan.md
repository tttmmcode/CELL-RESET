# Deadline Execution Plan — CELL-RESET v8.0 (Revised)

> **Note (2026-12-18):** this plan's HES6-centric contingency language (e.g. "proceed with HES6 as the sole retained candidate," "the non-circular DepMap test already passed (HES6, KLF6, FOS)") reflects pre-DEF-035 data. HES6 is not DepMap-significant under corrected data; SOX4 is the current top-ranked candidate. See `defect_register.md` DEF-035. This plan's milestone dates are also superseded by the later, compressed `deadline_execution_plan` work done toward a self-set 2026-11-28 target — this document's own original hard deadline (below) was 2026-12-31.

Audit date: **2026-10-10**. Hard deadline: **2026-12-31, 23:59 America/Chicago**. 82 calendar days remain. This revises the prior audit cycle's execution plan to use the specific anchor dates supplied for this cycle, and to incorporate the deeper feature/defect decomposition in `master_completion_checklist.md`, `feature_registry.csv`, and `defect_register.md`. Where the evidence justified a change from the supplied anchors, that is noted explicitly — otherwise the anchors are used as given.

**Assumption carried over from the prior cycle, still unconfirmed**: this plan assumes a part-time student schedule (~10-15 hrs/week). If actual availability differs, every date between now and Dec 10 should be rescaled proportionally; the milestones themselves (not just the dates) are the thing to preserve.

**Status update (2026-10-11)**: GRN-004, GRN-007 (re-scoped to the dissociation-stress-specific check; the "beyond dissociation-stress" remainder is now tracked as `GRN-011`), and REG-003 are all `COMPLETE_VERIFIED` — ahead of their **2026-11-07** target date. REG-003's finding matches the contingency this plan already anticipated at line 112: the DepMap line set is **not** representative of the PDX cohort (χ²=12.87, p=0.0049) — per that line's own pre-written instruction, the DepMap result is qualified more heavily, not discarded. GRN-008 remains in progress/pending a corrected resource-appropriate attempt; see `results/reports/phase4_grn_robustness_2026-10-11/grn008_decision.md`.

**Status update (2026-10-12)**: GRN-008 completed successfully (see above link, now resolved not pending) and GRN-011 is now also `COMPLETE_VERIFIED`, both ahead of schedule (GRN-008 had no formal date; GRN-011's target was 2026-11-07). GRN-011 found a new, material finding — HES6/YBX1/ASCL1 are rank-sensitive to removal of the GRN scope's single dominant sample — that must be carried into REG-005's rule design. No input gap now remains before REG-004/REG-005; both remain `NOT_STARTED`/`IMPLEMENTED_UNVERIFIED` as **Phase 5 implementation work**, not performed this session. See `results/reports/phase5_grn011_2026-10-12/`.

## Milestone anchors (as supplied, used as given)

| Date | Milestone | Features closing this milestone |
|---|---|---|
| **2026-10-12** | Report tracking and storage baseline completed | REPRO-001 (git-track `results/`); `resource_and_storage_audit.md`'s baseline (already delivered this audit) |
| **2026-10-16** | Resistance-score correction and regression tests completed | ANNOT-004, ANNOT-005, ANNOT-006 (all 3 sites of DEF-001), plus the cheap cosmetic fixes DATA-003 (partial), DATA-005, GRN-009, GRN-010, REG-006 |
| **2026-10-26** | GRN pruning and initial reproducibility work completed | GRN-004 (pruning), GRN-005 (repro rerun), plus REPRO-002/003/004/005/007, DATA-004, STAT-005/006, DEF-031 (README rewrite) |
| **2026-11-07** | Major confounder and stability assessment completed | GRN-007, GRN-008, REG-003, ANNOT-008, ANNOT-009, ANNOT-010, TRAJ-005, DEF-024 caveat (TRAJ-006 itself stays cut) |
| **2026-11-09** | Formal Phase 6 go/no-go decision | PERT-001, using REG-005's evidence rule |
| **2026-11-23** | Core validation completed; optional reversal analysis completed or formally cut | REG-004, REG-005; PERT-002/003 either finished (if GO) or confirmed `CUT_FROM_SCOPE` (if NO-GO, the default expectation) |
| **2026-12-09** | Final analysis outputs and report draft completed | DOC-002, DOC-003, DOC-004, DOC-005 (draft) |
| **2026-12-10** | **Analysis freeze** | No new exploratory analysis, new data, or new methods after this date |
| **2026-12-20** | Reproducibility and primary documentation complete | PKG-001, DOC-005 (final), DOC-006 if required |
| **2026-12-27** | Final claims audit complete | PKG-002, PKG-003 |
| **2026-12-31 23:59 CT** | **Final project completion deadline** | PKG-004 |

This cycle's audit date (2026-10-10) is 2 days before the first anchor (2026-10-12) — no recalculation of the anchors was needed; they remain valid starting from today.

## Work package detail (mapped to the anchors)

### WP1 (now – Oct 12): Report tracking + storage baseline
- Fix `.gitignore` per `next_session_handoff.md`'s exact procedure; commit `results/reports/`.
- **Acceptance**: `git ls-files results/reports` non-empty; `git check-ignore -v` on a sample path returns nothing.
- **Already done this audit**: the storage baseline itself (`resource_and_storage_audit.md`) — 10GB free confirmed, no further measurement needed until just before any compute-heavy step.

### WP2 (Oct 12 – Oct 16): Resistance-score correction
- Fix DEF-001 at all three sites (ANNOT-004/005/006); add the regression test described in `test_and_reproducibility_audit.md`'s missing-test item 1; re-run the VIM-removal, threshold-sensitivity, and pseudobulk-DE analyses; diff old vs. new numbers.
- Bundle in the cheap fixes with the same deadline: GRN-009 (field-name mismatch), GRN-010 (stale docstring), DATA-005/REG-006 (DepMap provenance doc).
- **Acceptance**: 217+/217 tests still pass (plus new regression tests); a short addendum documents any numeric changes from the fix; none of the three re-run analyses flip their headline conclusion (if one does, that is itself an important, reportable finding, not a reason to hide the rerun).
- **Stop condition**: if ANNOT-006's fix changes which cluster is selected as the pseudobulk DE focal cluster, stop and treat this as a significant finding requiring its own short writeup before proceeding to WP3.

### WP3 (Oct 16 – Oct 26): GRN pruning + initial reproducibility
- GRN-004: implement top-K-per-target pruning with documented K and rationale; preserve the unpruned network file.
- GRN-005: re-run Gate D once more at the same 2,141-cell pilot scale (not larger — disk constraint), confirm edge-set/importance correlation >0.9 against the existing run.
- Bundle: REPRO-002 through 005, 007 (dependency manifest, seeds, stale docs, path hardcoding), STAT-005/006 (harden silent excepts), DATA-004 (explicit treatment_class table), DEF-031 (README rewrite).
- **Resources**: pruning is pure post-processing (minutes, <1GB temp); the rerun costs ~51 minutes compute, negligible disk. Re-check `df -h` immediately before the rerun per the storage audit's stopping conditions.
- **Acceptance**: pruned network has a non-uniform out-degree distribution; two full-scale runs correlate >0.9; `candidate_analysis.json` re-scored on the pruned network.
- **Stop condition**: if pruning reveals no meaningfully differentiated structure even after the fix, this is a negative finding about the current gene/cell scope — proceed to WP4 with HES6 as the sole retained candidate rather than re-attempting pruning indefinitely.

### WP4 (Oct 26 – Nov 7): Confounder + stability assessment
- GRN-007 (cell cycle, sequencing depth, batch/PDX-source confounders beyond dissociation-stress), GRN-008 (reduced bootstrap, 5-10 resamples).
- REG-003 (DepMap-subtype-vs-PDX-cohort-subtype cross-reference).
- ANNOT-008/009/010 (VIM/subtype caveat, priority_score reconciliation, SCLC-Y marker re-check).
- TRAJ-005 (automate or explicitly label the phase4 report's provenance).
- **Acceptance**: a confounder table for the top 5-10 pruned-network candidates; a stability metric (% of resamples retaining each candidate in the top 15); a DepMap/PDX subtype-overlap table; `priority_score` either revised or its override explicitly documented.
- **Stop condition**: if HES6 fails stability testing (present in <50% of resamples), downgrade it explicitly — do not keep it as the headline candidate by default.

### WP5 (Nov 7 – Nov 9): Phase 6 go/no-go decision
- REG-005: write the minimum-evidence rule (see "Phase 6 decision rule" below) using WP4's actual outputs.
- PERT-001: make and document the decision.
- **This is a 2-day window by design** — the decision should be fast once WP4's evidence exists; it is a judgment call against a pre-committed rule, not new analysis.
- **Decision authorized to proceed (GO) only if, per the supplied Phase 6 decision rule**: (1) Goal A passes — true today, pending WP2's fixes landing cleanly; (2) Goal B has sufficiently credible evidence — assessed directly from WP3/WP4's pruned, confounder-tested, stability-tested network plus REG-003's representativeness check; (3) perturbation data and method are available — **currently false** (no LINCS/CMap data exists, DEF-019); (4) storage/compute are feasible — assessed fresh against whatever the disk margin is by Nov 9; (5) the work fits before the Dec 10 freeze with adequate validation/reporting time — assessed against the actual state of WP1-WP4 by Nov 7.
- **Given condition (3) is false today and no new-data download is in scope (DEF-028's disk constraint), the default, expected outcome of this gate is NO-GO for the LINCS/CTP path specifically.** A narrower, DepMap-only-data version of Goal C (PERT-002/003, reusing signatures already computed in Phase 3/4, no new download) remains possible to authorize separately and should be the actual subject of this decision, not an all-or-nothing LINCS call.

### WP6 (Nov 9 – Nov 23): Core validation completion / optional reversal analysis
- REG-004 (apply the non-circular candidate-vs-marker framework to the pruned network's actual output).
- **If WP5 authorized the minimal PERT-002/003 path**: build the resistant-vs-reference signature and the reversal/distance score, explicitly labeled descriptive, not predictive.
- **If WP5 did not authorize it (expected default)**: confirm PERT-002/003/004/005/006 remain `CUT_FROM_SCOPE` with the decision memo written.
- **Acceptance**: either a working, tested, clearly-labeled minimal reversal analysis, or a dated cut decision — not a silent default into existing.

### WP7 (Nov 23 – Dec 9): Final analysis outputs and report draft
- DOC-002 (statistics appendix consolidating all sensitivity/robustness results, post-fix), DOC-003 (regenerate all headline figures), DOC-004 (limitations section).
- DOC-005 **draft** (not final) by Dec 9.
- **Acceptance**: every number in the draft traces to a specific artifact path; limitations section covers every item still open in `scientific_risk_register.md` and `defect_register.md` at this date.

### — FREEZE: Dec 10 — no new exploratory analysis, new data, or new methods past this date.

### WP8 (Dec 10 – Dec 20): Reproducibility + primary documentation complete
- PKG-001 (fresh reproducibility spot-check: test suite + regenerate one headline number from `annotated.h5ad` + current code).
- DOC-005 finalized (not just drafted).
- DOC-006 (non-board presentation materials) if the specific competition requires them — confirm this requirement separately; this audit's scope explicitly excludes the board itself.
- **Acceptance**: test suite passes; the regenerated number matches the reported value; final report text is complete (not placeholder).

### WP9 (Dec 20 – Dec 27): Final claims audit
- PKG-002: every claim in the final report checked against `phase_status_matrix.md` / `scientific_validity_matrix.md` — no claim should exceed what those documents support.
- PKG-003: archival/version-control check (git status clean, `results/reports/` tracked, environment setup documented and usable from a fresh clone).
- **This window also serves as schedule buffer** — if WP2-WP7 ran long, this is where the overrun gets absorbed, by compressing the claims-audit process, not by skipping it.

### WP10 (Dec 27 – Dec 31): Final freeze and packaging
- PKG-004: no content changes after Dec 29 except typo/formatting.
- Final submission packaging.

## Decision gates (full detail)

**Gate A — Repository & data integrity.**
*Evidence required*: 217+/217 tests pass; h5ad dimensions match reports; `results/reports/` tracked in git.
*Status*: tests pass (confirmed); dimensions match (confirmed); git-tracking — fails today, closes at WP1 (Oct 12).
*If it fails past Oct 12*: this is a 1-hour fix; failing to close it on schedule is a process problem, not a technical blocker — escalate by just doing it, no real contingency needed.
*Can the project finish without it*: no — but it's trivially cheap to pass, so this should never actually be the thing that sinks the schedule.

**Gate B — GRN feasibility.**
*Evidence required*: a GRN run completes within measured resource limits and produces interpretable (non-degenerate, i.e. pruned and differentiated) output.
*Status*: the *un*pruned run already passed at pilot scale (real, executed, 221,831 edges). The *pruned* version is WP3's deliverable.
*If GRN-004's pruning fails to produce a differentiated network*: fall back to reporting the pruning attempt as a negative/incomplete finding and proceed with HES6 alone, foregrounding the confound-quantification methodology itself as the contribution (per the contingency in the prior audit cycle).
*Can the project finish without a full-scale (25K-cell) rerun*: yes — explicitly out of scope for this deadline; the pilot scale is what the resource budget supports.

**Gate C — Network & regulator credibility.**
*Evidence required*: pruned network with non-uniform out-degree; stability-tested, confounder-tested candidate ranking.
*Status*: fails today (DEF-006); closes at WP3 (pruning) + WP4 (confounders/stability), target Nov 7.
*If it fails after WP3/WP4's attempt*: narrow the claim to "HES6 survives confound-and-DepMap scrutiny; broader network topology is not yet reliable" — publishable and honest.
*Impact on schedule*: this is the single largest-effort item on the critical path (GRN-004 + GRN-007 + GRN-008 ≈ 24-45 hours); a failure here consumes the most schedule contingency of any single gate.

**Gate D — Orthogonal/independent validation.**
*Evidence required*: candidates tested against DepMap (or another justified source) without circularity, on a cohort confirmed representative of the study population.
*Status*: the non-circular DepMap test already passed (HES6, KLF6, FOS). The representativeness check (REG-003) is WP4's addition, target Nov 7.
*If REG-003 finds DepMap's SCLC lines are not representative of this PDX cohort's subtypes*: state this explicitly as a limitation; do not discard the DepMap result, but qualify it more heavily in the final report.
*Can the project finish without external cohort validation beyond DepMap*: yes, with appropriate hedging — this was already the plan.

**Gate E — Computational reprogramming.**
*Evidence required*: a defensible resistant-vs-sensitive signature and reversal/distance score, OR an explicit, dated decision that this scope is cut.
*Status*: does not exist today; WP5 (Nov 9) makes the decision, WP6 (by Nov 23) either builds the minimal version or confirms the cut.
*Expected outcome given current evidence (no LINCS data, 10GB disk)*: cut, or at most a DepMap-only minimal descriptive version — not the full LINCS-based reprogramming analysis envisioned in the original README.
*Impact on schedule*: cutting frees ~10-20 hours that becomes the primary schedule buffer for Gates B/C overruns.

**Gate F — Scientific completion.**
*Evidence required*: results, limitations, code, figures, and statistical evidence reproducible and assembled into a final report by Dec 31.
*Status*: pending WP7-WP10.
*If behind schedule approaching Dec 20*: cut, in order: (1) Goal C entirely if not already cut, (2) GRN-008's stability testing scope (keep dissociation-stress confounder only, already done), (3) GRN-005's second reproducibility rerun (document the gap as a limitation instead), (4) DOC-006 (non-board materials) if not competition-required. Never cut: REPRO-001, the test suite, or PKG-002's final claims audit.

## Phase 6 decision rule (as specified, applied literally)

Authorize Goal C (beyond the formal cut) only if **all five** hold at the Nov 9 decision point:
1. Goal A passes — assess against `phase_status_matrix.md`'s Phase 1-4 rows as they stand after WP2's fixes.
2. Goal B has sufficiently credible evidence to justify candidate prioritization — assess against WP3/WP4's pruned, confounder-tested, stability-tested network plus REG-003's representativeness result, using REG-005's pre-committed evidence rule.
3. The perturbation data and method are available — **as of this audit, condition 3 is false** (no LINCS/CMap data, `perturbation.py` is empty); it would only become true if the student explicitly authorizes and completes a new, size-bounded data acquisition before Nov 9, which this audit does not recommend given the 10GB disk constraint.
4. Storage and compute requirements are feasible — re-check `df -h` fresh at the Nov 9 decision point, not from this audit's Oct 10 snapshot.
5. The work fits before the Dec 10 freeze with adequate validation/reporting time — assess the actual WP1-WP4 completion date against Nov 9; if WP1-WP4 ran late, this condition fails by construction regardless of the others.

**Given condition 3's current state, the realistic decision space at Nov 9 is binary between "formally cut all of Goal C" and "authorize only the minimal, no-new-data, DepMap/Phase-3/4-signature-reuse version (PERT-002/003)."** The full LINCS-based reprogramming vision in the original README is not a live option under this plan unless the disk/time picture changes materially before Nov 9.

## Contingencies (explicit, unchanged in substance from the prior cycle, restated against the new anchors)

- **GRN pruning/rerun fails or yields no robust candidates**: retain HES6 alone; foreground the rigor/falsification methodology (artifact detection, confound quantification, honest ASCL1 negative finding) as the project's main contribution.
- **External validation unavailable/inconclusive**: DepMap-only validation, explicitly flagged as single-source; REG-003's representativeness finding (whatever it is) gets reported either way.
- **Reprogramming/reversal scores weak or inconsistent (if WP6 attempts the minimal version)**: report as exploratory/descriptive only, or cut outright — never as predictive or validated.
- **Schedule slips past Dec 10 (freeze date missed)**: this is itself the trigger for the Gate F cut-order above — do not extend the freeze date; cut scope instead.
- **Schedule slips past Dec 20**: compress WP9's claims-audit process but do not skip it; this is the last place contingency exists before the Dec 27/Dec 31 anchors become immovable.
