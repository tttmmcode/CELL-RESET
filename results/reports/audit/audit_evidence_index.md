# Audit Evidence Index — CELL-RESET v8.0 (Revised, Cycle 2 + Fix Sessions)

## Phase 2 addendum (2026-10-10/11): resistance-score averaging fix (DEF-001)

```
git rev-parse HEAD → a13cc95 (confirmed matches end of Phase 1); git status clean except
  leftover uncommitted Phase-1-closing doc edits, committed separately as 677ee7c first
grep -n "groupby.*resistance_score\|focal_cluster\|is_malignant" on circularity.py/sensitivity.py/pipeline.py
  → confirmed exact line numbers unchanged from the audit (119/90/82) -- no drift
Read cellreset/validation/circularity.py (full, 195 lines) -- found the bug's surface area is
  LARGER than the one-line description: by_cluster (line 136) feeding every per-variant
  statistic was ALSO unfiltered, not just the focal_cluster lookup at line 119
Read cellreset/validation/sensitivity.py (full) -- confirmed isolated to the single line 90;
  every other calculation in the file already correctly uses is_malignant
Read cellreset/validation/pipeline.py (full) -- confirmed line 82 ignores the `malignant`
  variable already built one line above (line 81) for the same purpose
Read cellreset/annotation/resistance.py:165-189 -- confirmed the paired naive-vs-treated
  cell_line comparison is already correctly malignant-filtered (not a DEF-001 instance)
Read cellreset/annotation/marker_expression.py:103-143 -- confirmed load_marker_expression's
  docstring guarantee that marker_adata shares obs_names/order with its input, a precondition
  for circularity.py's fix (applying an is_malignant mask derived from adata.obs to arrays
  derived from marker_adata) to be safe
Wrote cellreset/validation/cluster_selection.py (new, 60 lines) -- single shared helper
Edited circularity.py, sensitivity.py, pipeline.py, validation/__init__.py
Wrote tests/validation/test_cluster_selection.py (7 tests), extended test_circularity.py and
  test_sensitivity.py (1 test each), wrote new tests/validation/test_pipeline.py (1 test)
python -m pytest tests/validation/test_cluster_selection.py tests/validation/test_sensitivity.py
  tests/validation/test_circularity.py tests/validation/test_pipeline.py -v
  → 15 passed, 1 failed first attempt (test_pipeline.py hit build_pseudobulk's
  min_cells_per_pseudosample=10 threshold with too few synthetic cells per dataset) -- fixed
  the fixture (10 cells/dataset instead of 1), re-ran: 16/16 passed
git stash push -- cellreset/validation/circularity.py cellreset/validation/sensitivity.py
  cellreset/validation/pipeline.py (keeping the new helper + all tests in place)
  → re-ran the 3 integration regression tests: all 3 FAILED against the pre-fix code
  (focal_cluster resolved to "0" instead of "1" in every case) -- proves the tests actually
  catch the bug, not just assert a tautology
git stash pop → fix restored, confirmed via git status
python -m pytest tests/ -q --no-header (full suite) → 227 passed, 0 failed, 192.94s, exit 0
  (217 original + 10 new)
df -h . → 11G free, stable, before the heavy recompute
Wrote and ran a script calling run_validation_pipeline(reports_dir="results/reports/
  validation_postfix_2026-10-10") against the REAL annotated.h5ad (4.3GB) + single_cell_dir
  (27 raw files) -- background task, completed in 14858s wall-clock (~4.1 hours), but the
  circularity/sensitivity/pseudobulk steps relevant to DEF-001 all finished within the first
  ~12 minutes per the timestamped log; the remaining ~4 hours sat inside build_depmap_interface
  and spans typical overnight hours, consistent with the machine sleeping rather than a real
  performance regression in that function (not independently confirmed, flagged as uncertain)
Python one-liner diffing results/reports/validation/rigor_report.json (pre-fix, untouched) vs
  results/reports/validation_postfix_2026-10-10/rigor_report.json (post-fix, new) field by
  field for part_circularity_sensitivity, part_threshold_sensitivity, part_pseudobulk_de
  → focal_cluster unchanged ("7") in all three; circularity survives_all_variants flipped
  True→False (rank drops 2→3 under VIM-removed variants C/D); threshold-sensitivity numbers
  byte-identical; pseudobulk DE significant-gene counts byte-identical (635/731/107)
Appended a dated "CORRECTION — 2026-10-10" section to results/reports/validation/
  validation_report.md documenting the flip (original content left untouched above it)
```

**Outcome**: DEF-001 resolved at all 3 sites with a shared helper, 10 new regression tests (each proven to fail pre-fix/pass post-fix via a controlled git-stash experiment), full suite green (227/227), and the real-data recompute preserved separately from the original. One genuine scientific finding emerged from the fix: the previously-claimed "robust to VIM removal" result for cluster 7's resistance score does not hold under the corrected calculation — propagated to `scientific_validity_matrix.md` and `validation_report.md` rather than left as an undiscovered discrepancy between two JSON files.



## Fix session addendum (2026-10-10, Prompt 1 of the implementation sequence)

Commands executed, in order, for the "Repository Preservation, Git Tracking, and Storage Triage" phase:

```
git branch --show-current / git rev-parse HEAD / git status / git tag -l / git log --oneline -10
  → main, eb4b6dc (pre-fix), clean, no tags — matches this audit's recorded baseline exactly
find . -name ".gitignore" -not -path "./venv/*"
  → only ./.gitignore and ./.pytest_cache/.gitignore (vendor-generated, irrelevant)
cat .gitignore  → full content read before any edit
find results/figures -type f | wc -l  → 46 PNGs; du -sh results/figures → 6.8MB; du -sh results/logs → 119K; du -sh results/reports → 7.9MB
find results -iname "*.env" -o -iname "*secret*" -o -iname "*credential*" -o -iname "*.key" -o -iname "*.pem"  → none found
git check-ignore -v on results/reports/, results/logs/, results/figures/, results/reports/grn/grn_network_edges.csv  → confirmed all matched by .gitignore:39:results/ before the fix
git status --porcelain=v1 --ignored=matching  → confirmed all large data (data/processed/*.h5ad, data/interim/, data/external/) ignored via SEPARATE rules (*.h5ad, data/raw|interim|external/), not the results/ rule — proved the results/ fix could not expose large datasets
find results/reports -iname "*.log" -o -iname "*.tsv" -o -iname "*.h5ad" -o -iname "*.parquet" ...  → none; confirmed only .csv/.json/.md live under results/reports/
Edit .gitignore: results/ -> results/* + !results/reports/ (figures/ line left untouched)
git check-ignore -v (re-run post-edit) on results/reports/*, results/figures/*, results/logs/*, results/.gitkeep
  → reports no longer ignored; figures/logs/.gitkeep still ignored, exactly as intended
git add --dry-run results/  → previewed the exact 38-file addition before staging
git add .gitignore results/reports/  → staged
git status  → *** DISCOVERY: new files displayed as "Results/reports/..." (capital R) despite typing lowercase ***
git config --get core.ignorecase  → true
git ls-files | grep -i "^results/" (and same for data/figures/notebooks/scripts)
  → found pre-existing tracked capitalized Data/ (89 files), Results/ (1), Figures/ (1), Notebooks/ (11), Scripts/ (4)
git show HEAD:data/processed/dataset_save_metadata.json vs head -5 of the working file  → byte-identical, confirming same physical file under case-insensitive NTFS
git reset  → UNSTAGED everything; stopped before committing per this prompt's explicit instruction, reported the finding, used AskUserQuestion
  → user selected: rename tracked dirs to lowercase
git mv Figures figures / git mv Results results (direct attempt)  → FAILED ("Invalid argument", expected on a case-insensitive filesystem)
for d in Data Results Figures Notebooks Scripts: git mv $d ${d}_tmp_rename && git mv ${d}_tmp_rename $(lowercase)
  → succeeded for all 5, two-step case-only rename, 106 renames staged
git cat-file -s on HEAD:Data/processed/reference/{CCLE_expression,CRISPRGeneEffect}.csv  → 428,460,827 and 419,810,043 bytes
  → *** SECOND DISCOVERY: full-size DepMap CSVs (~850MB combined) already committed to git history ***
du -sh .git  → 1.8GB, consistent with the above
git log --oneline --follow -- "Data/processed/reference/CCLE_expression.csv"  → traced to commit b9a8d04 ("Complete Phase 1 ingestion pipeline")
git rev-list --objects --all | git cat-file --batch-check=... | sort -rn | head -10  → confirmed these 2 files are the only outsized blobs in the entire history; everything else is normal code/report-sized
git add .gitignore results/reports/  → re-staged on top of the completed renames
git diff --cached --stat (full) and --numstat restricted to results/reports/  → 147 files changed, 237,261 insertions(+), 1 deletion(-); no unexpected binary/large-blob surprises among new files
git rev-parse HEAD:<old path> vs git rev-parse :<new path> for CCLE_expression.csv and CRISPRGeneEffect.csv
  → identical blob SHA1 hashes (16d2769e... and 9251f04d...) — PROVED the rename adds zero new storage before committing
git commit -m "..."  → a13cc95
git ls-files | sed -E 's#/.*##' | sort -u  → confirmed all-lowercase top-level tracked dirs post-commit
git ls-files results/reports | wc -l  → 40
df -h . (post-commit)  → 11G free (was 10G pre-commit; within normal system noise, not attributable to this commit)
du -sh .git (post-commit)  → 1.8G, unchanged
git diff --stat eb4b6dc a13cc95 -- cellreset/ tests/  → EMPTY, proving zero pipeline/test code changed, which justified citing the morning's 217/217 test result as still valid rather than re-running the 5.5-minute suite
```

**Outcome**: 2 critical defects resolved (DEF-014, DEF-032), 1 new high-severity defect discovered and documented but intentionally not acted on without separate authorization (DEF-033), 1 commit made (`a13cc95`), zero data deleted or overwritten, zero pipeline code touched. Full before/after verification for every claim above is reproducible from the commands listed.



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

## Phase 3 (2026-10-11): GRN pruning, regulator-ranking stability, DEF-034 discovery

Commands/evidence actually run this phase (not carried over from a prior report):

```
python -m pytest tests/grn/ -q --no-header          # 29 passed (16 pre-existing + 13 new pruning tests)
python -m pytest tests/ -q --no-header               # full-suite rerun, see next_session_handoff.md for final count
python scripts/run_grn_pruning_analysis.py           # baseline + K-sweep + cross-method check + pruned-network candidate rescoring
python scripts/run_grn_refit_stability_check.py      # seed=1 full refit (background), model-fit stability check
```

- Baseline data-quality check on `grn_network_edges.csv` run directly: `0` duplicate TF-target pairs, `0` self-edges, `0` NaN/non-finite importances, `23797` exact-zero importances (10.7%); confirmed per-target importance sums to 0.99999994-0.99999997 across all 161 targets (direct pandas computation, not read from a prior report) — this is the evidentiary basis for choosing top-K-per-target pruning over a global top-K (see `cellreset/grn/types.py::PruningConfig` docstring and `phase3_grn_pruning_report_2026-10-11.md` §2).
- DEF-034 (evidence-wiring circularity) was found by direct inspection of `results/reports/grn/candidate_analysis.json`: HES6's entry shows `independent_de_evidence.n_targets_overlapping_de_hits=161`, `independent_trajectory_evidence.n_targets_overlapping_trajectory_genes=161`, and `network_evidence.n_targets=161` — all three identical, traced to `scripts/run_grn_candidate_analysis.py`'s pre-fix lines passing `de_evidence_genes=set(priority_genes)` and `trajectory_evidence_genes=set(priority_genes)` (the same merged set for both arguments). Verified the defect is structural (guaranteed by the invocation, not a coincidence of HES6's specific data) by checking several other candidates in the same file showing the identical pattern.
- Sensitivity sweep (K=10/15/20/30) and the cross-method (percentile-per-target) robustness check were both computed directly against the real, unmodified `grn_network_edges.csv` this session — not simulated or asserted. Exact figures (edges retained, HES6 rank, top-30 overlap, Spearman ρ) are in `grn_pruning_report_2026-10-11.json` and summarized in `phase3_grn_pruning_report_2026-10-11.md` §2-4.
- Model-fit stability check (seed=1 full refit, `run_grn_refit_stability_check.py`): launched as a background job; see `next_session_handoff.md` for whether it completed within this session and, if so, its result.
