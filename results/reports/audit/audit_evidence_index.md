# Audit Evidence Index — CELL-RESET v8.0 (Revised, Cycle 2)

Audit date: 2026-10-10. This revises and extends the prior cycle's evidence index with this cycle's additional direct checks and the resulting deeper feature/defect decomposition. The prior cycle's six background-agent verification passes (Phase 1-2, Phase 3, Phase 4, Phase 5, Phase 6, Technical audit) remain the evidentiary backbone for this cycle's `master_completion_checklist.md`, `feature_registry.csv`, and `defect_register.md` — they were not re-run, since nothing in the repository changed between the two cycles (confirmed: `git log` shows no new commits since the prior cycle; working tree was clean at the start of this cycle).

## This cycle's additional direct commands (new this cycle, not repeated from cycle 1)

```
date                                          → Sat Oct 10 16:49:37 CDT 2026 (confirms audit date, no recalculation needed)
find . -maxdepth 1 -iname "AGENTS.md" ...     → no AGENTS.md/CONTRIBUTING.md found; only .claude/scheduled_tasks.lock, .claude/settings.local.json
git branch -a; git tag                        → only `main` (+ remotes/origin/main); no tags
git status                                     → clean, matches cycle 1
find notebooks/data notebooks/results -type f → notebooks/results/Logs/cellreset_20260625_230026.log, _230816.log, notebooks/results/Reports/cellreset_report.json (stale v5.1-era, 6KB); notebooks/data/ empty (0 bytes)
grep -rn "resistance_score.*\.mean()\|groupby.*resistance_score" cellreset/   → found the DEF-001 pattern in 3 buggy sites (circularity.py:119, sensitivity.py:90, validation/pipeline.py:82) and 2 correct sites (discovery.py:125, trajectory/pipeline.py:75-76) — THIS IS THE KEY NEW FINDING OF CYCLE 2
grep -rln "is_malignant" cellreset/            → confirmed consistent usage across annotation/validation/trajectory/grn modules (.py and .pyc both listed; .py files are the real evidence)
Read cellreset/trajectory/pipeline.py:55-87    → confirmed malignant_obs pre-filter exists BEFORE the groupby at this site (correct, not buggy)
Read cellreset/validation/pipeline.py:65-94    → confirmed adata.obs.groupby (NOT malignant_obs) at line 82 (buggy, newly identified)
Read cellreset/annotation/resistance.py:165-189 → confirmed the paired naive-vs-treated cell_line comparison IS malignant-filtered correctly (malignant_obs = adata.obs.loc[is_malignant] at line 165) — not a bug, but a previously under-credited partial mitigation for the "no matched pre/post comparison" claim
```

## What was NOT re-verified this cycle (relied on cycle 1's agent findings, cross-checked for internal consistency only)

- The exact numeric values in `cluster5_vs_cluster7.json`, `candidate_analysis.json`, `trajectory_report.json`, `grn_network_edges.csv` — these were directly verified in cycle 1 by dedicated background agents with file:line citations; this cycle reused those findings rather than re-reading the same large JSON/CSV files, since the repository had not changed.
- The test suite was not re-run this cycle (it was run fresh in cycle 1, 217 passed, 0 failed, exit code 0, and no code changed since).
- Disk space was not re-measured this cycle within the same session as cycle 1's measurement (10GB free) — both cycles occurred close together in time; a fresh `df -h` immediately before any compute-heavy operation remains required per the storage audit's stopping conditions, regardless of either cycle's snapshot.

## Research-question verification (new this cycle)

Directly re-read `README.md`'s "❓ Research Question" section this cycle to check it against the audit prompt's quoted version. Confirmed they differ (see `scientific_validity_matrix.md`'s "Research question verification" section for the exact quote and analysis) — not silently reconciled, both versions are evaluated against the evidence.

## Full list of this cycle's deliverables and what each one covers

| File | Covers | New vs. cycle 1 |
|---|---|---|
| `master_completion_checklist.md` | Level 0-4 hierarchical feature inventory, 75 features across 11 subsystems | New this cycle |
| `feature_registry.csv` | Machine-readable, one row per feature: status/priority/effort/date/blockers/acceptance | New this cycle |
| `defect_register.md` | 31 confirmed defects with severity/evidence/repro/root-cause/fix/test/effort/deadline | New this cycle (includes 1 newly-discovered defect instance: DEF-001's 3rd site in `validation/pipeline.py:82`) |
| `scientific_validity_matrix.md` | Per-claim classification (directly supported / caveated / exploratory / unsupported / contradicted) for Goals A/B/C | New this cycle; supersedes cycle 1's `scientific_risk_register.md` as the primary claim-by-claim reference (that file is retained, not deleted, as a risk-oriented companion view) |
| `test_and_reproducibility_audit.md` | Test execution results, per-test-file scientific-logic-vs-shape-only classification, missing-test list, reproducibility infra findings | New this cycle; the underlying test run (217 passed) is cycle 1's, re-cited here with deeper per-file analysis |
| `resource_and_storage_audit.md` | Full directory/file-size breakdown, canonical-vs-regenerable classification, compute forecast with stopping conditions | New this cycle; the underlying `df -h`/size measurements are cycle 1's, re-organized here with the canonical-vs-regenerable framing the new prompt specifically requested |
| `dependency_graph.md` | Explicit predecessor/successor table, parallelizable work, critical path, percentage-complete calculation | New this cycle |
| `remaining_work_estimate.md` | Hour estimates by subsystem/goal/severity, best-case vs. conservative, confidence levels | New this cycle |
| `deadline_execution_plan.md` | Calendar-dated plan using this cycle's specific supplied anchors (Oct 12/16/26, Nov 7/9/23, Dec 9/10/20/27/31) | **Revised/overwritten this cycle** — cycle 1's version used self-chosen dates; this cycle uses the anchors supplied in the new prompt |
| `definition_of_done.md` | Pass/fail checks across scientific/technical/analytical/documentation/delivery completeness | New this cycle |
| `next_session_handoff.md` | Top action (unchanged: git-tracking fix) + revised second action (DEF-001's 3rd, more consequential site) | **Revised this cycle** |
| `audit_evidence_index.md` | This document | **Revised this cycle** |

Retained unchanged from cycle 1 (not superseded, still valid, not re-verified this cycle since nothing changed): `full_project_audit.md`, `phase_status_matrix.md`, `scientific_risk_register.md`.

## Items that could not be checked (unchanged from cycle 1, still open)

- A fresh, full end-to-end reproduction from `data/raw/` was not executed (disk margin too thin to risk without authorization).
- DepMap data provenance (exact release version) remains undocumented.
- Peak memory during the Phase 5 GRN run remains unprofiled.
- The exact cause of the system-wide disk-space decline (not attributable to this project's own ~22GB footprint) remains uninvestigated — outside this project's scope to remediate directly.
- Whether the `.gitignore` negation fix works cleanly on the first attempt is untested (no files were modified during either audit cycle).

## Evidence paths for this cycle's one new substantive finding (DEF-001's third site)

- `cellreset/validation/pipeline.py:75` (`malignant = _minimal_adata_for_pseudobulk(adata, adata.obs["is_malignant"].to_numpy())`) — shows the module clearly has access to a malignant-filtered variable (`malignant`) elsewhere in the same function.
- `cellreset/validation/pipeline.py:82` (`focal_cluster = str(adata.obs.groupby("leiden", observed=True)["resistance_score"].mean().idxmax())`) — shows the focal-cluster selection one line below uses the unfiltered `adata.obs` instead, not the `malignant` variable already in scope — this is the bug, and its proximity to the correct variable makes it a clear oversight rather than an intentional design choice.
- `cellreset/validation/pipeline.py:89` (`by_cluster_pb.obs["is_focal"] = (by_cluster_pb.obs["leiden"] == focal_cluster)...`) — confirms `focal_cluster` (computed from the buggy line 82) is what actually drives the labeled pseudobulk DE comparison, establishing the consequence chain.
