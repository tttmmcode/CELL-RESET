# Phase 4 Completion Report — GRN Confounder Analysis, Network Robustness, and Scientific Validity

> **DepMap attributions below superseded 2026-11-24 (DEF-035)**: HES6's padj=1.3e-5 belonged to SOX4; ASCL1's padj=0.67 "honest negative finding" is reversed (ASCL1 padj=6.4e-3, significant, post-fix). Rank-stability figures (seed, cell-cycle, confound-exclusion) are unaffected. See `defect_register.md` DEF-035.

Date: 2026-10-11. CELL-RESET v8.0.

## Stage 1 closeout verification (added 2026-10-11, independent re-check before committing)

Before closing out this report, every specific claim in it was independently re-verified against the raw JSON this session, not re-asserted from memory:

- HES6 ranks 12 (baseline) → 6 (regulator exclusion, broad) → 6 (narrow) → 10 (target exclusion): **confirmed exactly** by direct re-read of `phase4_confounder_results.json`.
- FOS/JUN/JUNB importance loss on stress-target exclusion: **confirmed exactly** — FOS −31.8%, JUNB −27.8%, JUN −27.1% (reported as "27-32%"); YBX1 −12.2%, SOX4 −15.3% (reported as "12-15%").
- YBX1 overtakes FOS for rank 1 under stress-target exclusion: **confirmed** (YBX1 variant rank = 1).
- `pytest tests/grn/ -q` re-run fresh this check: **55 passed** (matches the report).
- No causal, validated-regulator, or "stress explains everything" claim found anywhere in the report on re-read.
- GRN-007 (re-scoped) vs. GRN-011 (split-out remainder) do not overlap or duplicate: GRN-007's acceptance criteria now describes only the dissociation-stress ranking-level check actually performed; GRN-011 names only cell cycle/depth/batch/PDX-source, none of which GRN-007's resolution text touches.
- The stress-target exclusion variants are labeled post-hoc (no refit) in `confounder_analysis.py`'s module docstring, `phase4_grn_confounder_report.md` §"what this analysis does not establish", and `phase4_analysis_plan.md`'s mechanism table — consistently, not just once.

No discrepancy found between this report's claims and the underlying evidence. No duplicate report was created for this closeout — this verification is appended here rather than as a new file.

## 1. Executive summary

Phase 4 quantified the dissociation-stress confound already flagged (but not previously measured) at the GRN regulator-ranking level, and attempted an independent model-fit stability check. The confound analysis (GRN-007) succeeded, using post-hoc edge-table exclusion rather than a model refit, and produced a genuinely informative result: FOS/JUN/JUNB's top ranking is **partially, not wholly**, attributable to the confound (27–32% importance loss vs. 12–15% for non-stress comparators on target exclusion), and HES6's rank is moderately sensitive to the regulator pool's composition but never collapses. The stability analysis (GRN-008) was **not completed** — two further `MemoryError` attempts were avoided this session because current-session memory measurements (525MB, then 1.78GB free) were already below the levels that failed twice in Phase 3 (1.2GB, 3.1GB). This is reported as a resource-blocked limitation, not hidden or forced via a weaker substitute. No causal, validated-regulator, or reprogramming claim is made anywhere in this phase's output.

## 2. Starting-state verification

- Branch: `main`. HEAD at phase start: `f859d88`, exactly as expected.
- Working tree: clean except the pre-existing, out-of-scope `notebooks/results/` (inspected: `Logs/cellreset_20260625_230026.log`, `Logs/cellreset_20260625_230816.log`, `Reports/cellreset_report.json` — unchanged, not touched).
- Disk: 14GB free / 237GB (95% used).
- Free system memory: **525MB** at phase start — see §10.
- All required prior reports read: `next_session_handoff.md`, `phase_status_matrix.md`, `scientific_risk_register.md`, `defect_register.md`, `scientific_validity_matrix.md`, `resource_and_storage_audit.md`, `dependency_graph.md`, both Phase 3 GRN reports (`phase3_grn_pruning_report_2026-10-11.md`, `grn_pruning_report_2026-10-11.json`).
- No discrepancy found between expected and actual repository state.

## 3. Research questions and prespecified hypotheses

Recorded in `phase4_analysis_plan.md` before any result was inspected: (a) is the pruned-network regulator ranking's dependence on dissociation-stress genes quantifiable, and is it total or partial; (b) does HES6's rank survive stress-gene exclusion from either the regulator or target side; (c) is independent model-fit stability establishable within this session's resources. A material-change threshold (>5 rank positions or Spearman ρ<0.7) was fixed in advance, before any variant was run.

## 4. Data and computational methods

- Input: `results/reports/grn/grn_network_edges.csv` (221,831 edges, unmodified original) and `grn_network_edges_pruned_top20.csv` (Phase 3's K=20 pruned network, unmodified).
- New reusable modules: `cellreset/grn/ranking_comparison.py` (`full_regulator_ranking`, `compare_rankings`, `regulator_detail`) and `cellreset/grn/confounder_analysis.py` (`exclude_regulators`, `exclude_targets`, `STRESS_GENE_SET_BROAD`/`STRESS_GENE_SET_NARROW`).
- Method: post-hoc exclusion of specified genes from the already-fitted edge table, followed by re-applying the existing, already-tested `prune_top_k_per_target` (K=20, unchanged). No `ExtraTreesRegressor` refit was performed by this phase's own analysis (GRN-007); one was attempted but not completed for GRN-008 (see §10).
- Software versions and seeds: unchanged from Phase 3 (pandas/numpy/scikit-learn versions recorded in `pruning.py`'s metadata contract, reused here); no new randomness introduced (`compare_rankings`/exclusion functions are deterministic).

## 5. Baseline reproduction

`grn_network_edges_pruned_top20.csv` was reloaded directly (not re-derived) and its full ranking recomputed via `full_regulator_ranking`. Result: top-3 = FOS, JUNB, JUN (matches Phase 3's report exactly); HES6 rank 12, summed importance 0.442, 78 targets (matches Phase 3's report exactly). **Baseline reproduces cleanly, no discrepancy.**

## 6. Stress-confounder sensitivity results

See `phase4_grn_confounder_report.md` for full detail. Summary:

| Variant | Top-30 Spearman ρ (common universe) | HES6 rank | Material change (>5 ranks or ρ<0.7)? |
|---|---:|---:|---|
| Regulator exclusion, broad (8 genes removed) | 0.957 | 12→6 | **Yes** (rank), explained as mechanical |
| Regulator exclusion, narrow (6 genes removed) | 0.964 | 12→6 | **Yes** (rank), explained as mechanical |
| Target exclusion, broad (19 genes removed) | 0.989 | 12→10 | No |

FOS/JUN/JUNB lose 27–32% of summed importance under target exclusion; YBX1 (non-stress) overtakes FOS for rank 1 under this variant. Every top-30 regulator that drops out under regulator exclusion is, without exception, one of the excluded genes itself — zero indirect/collateral drops.

## 7. Network-stability results

**Not completed.** GRN-008 is formally `BLOCKED`. See §10 for resource evidence and `phase4_grn_stability_report.md` for the full writeup and future-session plan (dataset-level resampling across the 24 distinct `dataset_name` values in the Gate B cell scope).

## 8. Candidate-level evidence assessment

Full table: `phase4_candidate_evidence_table.md` / `.csv`. HES6 remains `discovery_stage_candidate` — non-circular FDR-significant DepMap essentiality (padj=1.3×10⁻⁵), not a stress-confound gene, rank stable in the 6th–12th range across all tested variants. FOS/KLF6 are `confound_flagged`/`deprioritized_as_resistance_candidate` (DepMap-significant but stress-panel genes, now with quantified network-centrality sensitivity to that same confound). JUN/JUNB are `deprioritized` (DepMap non-significant, stress-flagged). ASCL1's DepMap non-significance (padj=0.67) is preserved as an honest negative finding. YBX1 is newly flagged `exploratory` as the gene that overtakes FOS once stress-gene targets are removed, with no independent support of its own.

## 9. Statistical and computational validation

- 26 new tests: `tests/grn/test_ranking_comparison.py` (14 tests: ordering, tie-breaking, duplicate-row handling, empty/degenerate input, no-mutation, reproducibility, common-universe construction, explicit-denominator overlap, invalid-parameter rejection, missing-gene handling) and `tests/grn/test_confounder_analysis.py` (12 tests: stress-set construction/subset invariant, exclusion correctness, no-op handling for absent genes, no-mutation, reproducibility, missing-column rejection).
- `pytest tests/grn/ -q --no-header` → **55 passed** (29 pre-existing + 26 new), exit code 0.
- `pytest tests/ -q --no-header` (full suite, run in isolation) → **267 passed, 0 failed, 18 warnings, 229.67s (0:03:49)**, exit code 0 (241 pre-existing + 26 new).
- No test was skipped or marked xfail.

## 10. Resource limitations and failed attempts

| Measurement | Value | Context |
|---|---|---|
| Free system memory, phase start | 525MB | Below Phase 3's two failure points (1.2GB, 3.1GB) |
| Free system memory, mid-phase recheck | 1.78GB | Still below 3.1GB |
| Free disk space | 14GB/237GB | Not the binding constraint this phase |

**Decision**: GRN-008's model-fit stability check was not attempted this phase. Launching it would very likely repeat Phase 3's two `MemoryError` failures (which occurred at higher free-memory levels than observed this phase), and the task's own governing rules direct against forcing a failing analysis or substituting a cheaper, non-equivalent procedure and presenting it as such. This is the single largest open limitation carried out of this phase.

## 11. Threats to validity and alternative explanations

- Phase 4A's exclusion analyses test ranking-INPUT sensitivity (which genes are counted), not model-FITTING sensitivity (whether other genes' importances would differ had stress genes never been offered as features). This distinction is stated in every relevant report and is the primary limitation of the confounder analysis.
- Both stress-gene-set definitions (broad, narrow) are literature/specification-sourced, not independently re-derived from this project's own expression data; a data-driven alternative was considered and rejected as circularity-prone (see `phase4_analysis_plan.md`).
- The target-exclusion variant changes the estimand (centrality over a 142- vs. 161-gene target universe) — reported as a different question, not a flaw, but a reader must not treat its numbers as directly comparable to the regulator-exclusion variants' numbers without this caveat.
- HES6's rank-6 result under regulator exclusion could be misread as "HES6 looks stronger without stress genes" if the mechanical explanation (competitor removal freeing per-target slots) is dropped from any downstream summary — this report states that explanation explicitly wherever the number appears, precisely to prevent that misreading.

## 12. Conclusions supported by the evidence

- The dissociation-stress confound affecting the GRN's top regulators is real but partial, now quantified (27–32% vs. 12–15% importance-loss comparison).
- HES6 remains a defensible discovery-stage candidate; its rank is sensitive to the regulator-candidate pool's composition in a mechanically-explainable way, and stable under the (non-tautological) target-exclusion test.
- FOS/JUN/JUNB's network centrality is not purely an artifact of being prediction-correlated with other stress genes — they remain top-4 even with every stress-gene target removed.
- GRN-008 (independent model-fit reproducibility) remains genuinely unverified; this is a documented, resource-driven limitation, not a methodological gap in what was attempted.

## 13. Conclusions NOT supported by the evidence

- That any regulator in this network, including HES6, is validated, causal, or a "master regulator."
- That the GRN ranking is stable under independent refitting — this was not tested.
- That the dissociation-stress confound has been fully removed or resolved — it has been quantified and found partial, not eliminated.
- That Cluster 7's resistance score is robust to VIM removal — unchanged from Phase 2's correction, explicitly retained, not touched by this phase.
- That this analysis demonstrates anything about chemoresistance specifically, as opposed to general transcriptional network centrality.

## 14. Outstanding defects and decisions

- `GRN-008` — `BLOCKED`. Needs either a future successful attempt (several GB free memory confirmed, dataset-level resampling) or a formal, documented project-level acceptance of permanent infeasibility.
- `GRN-011` (new, split from the original `GRN-007` scope) — `NOT_STARTED`: cell cycle, sequencing depth, batch, and PDX-source confounders remain untested at the GRN-ranking level.
- `REG-003`, `REG-004`, `REG-005` — unchanged status, still blocked/unverified pending the above.
- `defect_register.md`'s DEF-028 — extended with this session's memory measurements, confirming the resource-volatility pattern persists across sessions.

## 15. Phase 5 prerequisites

Per `phase4_go_no_go.md`: Phase 5 candidate-prioritization groundwork is conditionally justified, contingent on (1) resolving or formally accepting GRN-008's blocked status, (2) completing REG-003 (DepMap-vs-PDX subtype representativeness), and (3) carrying forward this phase's exact candidate distinctions (not collapsing HES6/FOS/KLF6/JUN/JUNB/ASCL1/YBX1 into a single undifferentiated ranked list). Phase 6 should be deferred to its own scheduled decision gate (2026-11-09), neither accelerated nor cut by this phase's findings.

---

## Exact files changed this phase

**Modified** (10): `cellreset/grn/__init__.py`, `results/reports/audit/{audit_evidence_index,defect_register,feature_registry.csv,master_completion_checklist,next_session_handoff,phase_status_matrix,resource_and_storage_audit,scientific_risk_register,scientific_validity_matrix}.md`

**New** (9, 1 directory): `cellreset/grn/{confounder_analysis,ranking_comparison}.py`, `scripts/run_grn_confounder_analysis.py`, `tests/grn/{test_confounder_analysis,test_ranking_comparison}.py`, `results/reports/phase4_grn_robustness_2026-10-11/` (this directory: `phase4_analysis_plan.md`, `phase4_grn_confounder_report.md`, `phase4_grn_stability_report.md`, `phase4_candidate_evidence_table.{md,csv}`, `phase4_go_no_go.md`, `phase4_completion_report.md`, `phase4_confounder_results.json`)

**Unrelated, pre-existing, untouched**: `notebooks/results/` (untracked, out of scope).

## Commit status

**Not committed.** Per this phase's explicit instruction, changes are left staged-for-review rather than auto-committed. `git status`/`git diff --stat` at the end of this phase match the file list above exactly.

## Tests run and exact results

`pytest tests/grn/ -q` → 55 passed. `pytest tests/ -q` → 267 passed, 0 failed, exit code 0, 229.67s.

## Acceptance-criteria checklist (from the Phase 4 task specification)

- [x] Repository state and inputs verified
- [x] Baseline GRN and rankings reproduced (no discrepancy)
- [x] Confounder-analysis plan recorded before sensitivity results were interpreted
- [x] Stress-associated gene set and rationale documented (both broad and narrow, with provenance)
- [x] At least one scientifically valid stress-confounder sensitivity comparison completed (three were)
- [x] Ranking changes quantified with interpretable metrics (Spearman ρ, explicit-denominator top-N overlap, per-candidate rank/score detail)
- [x] HES6 and leading candidates reassessed without overstating evidence
- [x] GRN-008 stability analysis formally marked blocked with resource evidence and an alternative plan (not completed — correctly not claimed as such)
- [x] Tests added for new analysis logic and relevant tests pass (26 new, 267/267 full suite)
- [x] Original outputs preserved (verified: no mutation tests pass; original CSVs untouched)
- [x] Required reports and machine-readable artifacts created (6 markdown + 1 CSV + 1 JSON)
- [x] Scientific validity matrix, defect register, and handoff updated
- [x] VIM-removal caveat for Cluster 7 retained (untouched by this phase, explicitly re-stated in §13)
- [x] No causal, lineage, experimental-validation, or demonstrated-reprogramming claims made
- [x] Phase 5 prerequisites and explicit go/no-go decisions documented (`phase4_go_no_go.md`)
