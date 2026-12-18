# Audit Evidence Index — CELL-RESET v8.0 (Revised, Cycle 2 + Fix Sessions)

> **Note (2026-12-18):** early HES6-DepMap evidence entries below predate DEF-035 (2026-11-24, see `defect_register.md`) — HES6's reported DepMap significance was SOX4's real data. See the "Deadline sprint" section further down for the corrected account.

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

## Phase 4 (2026-10-11): GRN dissociation-stress confounder analysis, stability resource-blocking

Commands/evidence actually run this phase:

```
powershell Get-CimInstance Win32_OperatingSystem | Select FreePhysicalMemory   # 525MB at phase start, 1.78GB mid-phase
python -c "..." # confirmed 8/19 broad-set and 6/8 narrow-set stress genes are actual regulators (TFs) in grn_network_edges.csv;
                # all 19 broad-set genes are targets (161-gene panel)
python scripts/run_grn_confounder_analysis.py   # 3 variants, post-hoc on the saved edge CSV, <1 minute runtime
python -m pytest tests/grn/ -q                   # 55 passed (29 pre-existing + 26 new)
python -m pytest tests/ -q                       # 267 passed, 0 failed, 229.67s (0:03:49), exit code 0
```

- Confirmed directly (not assumed) which stress-panel genes are actually regulators vs. targets in the real network before designing the exclusion variants: 8 of 19 broad-set genes are TFs (ATF3, EGR1, FOS, FOSB, JUN, JUNB, KLF4, KLF6); all 19 are targets. This determined that "regulator exclusion" on the narrow set would only remove 6 genes (HSPA1A/HSPA1B are never TFs in this network) — stated explicitly in the confounder report rather than silently assumed to match the requested set size.
- HES6 rank-change figures (12→6/6/10) and FOS/JUN/JUNB importance-loss figures (27-32% vs. 12-15%) were read directly from `phase4_confounder_results.json`, not asserted from memory.
- The "every top-30 dropout under regulator exclusion is itself an excluded gene" claim was verified by direct set comparison (`top_n_dropped_from_a_to_b` lists cross-checked against the excluded-gene lists), not assumed from the mechanism alone.
- GRN-008's BLOCKED determination rests on three independent measurements across two sessions (Phase 3: 1.2GB, 3.1GB free, both failed; Phase 4: 525MB, 1.78GB free, neither attempted) — not a single data point.

## Phase 5 (2026-10-12): GRN-011, GRN-008 completed, REG-003 exact-test addendum, Phase 4 commit review

Commands/evidence actually run this session:

```
powershell Get-CimInstance Win32_OperatingSystem | Select FreePhysicalMemory   # 10+ readings, 423MB-2.56GB, volatile on a <1-minute timescale (new observation)
python scripts/run_grn011_confounder_analysis.py        # sections 1/2/3-step1/4, <1 minute runtime, no refit
python scripts/run_grn011_dominant_dataset_refit.py      # genuine refit, 1,519 cells, n_jobs=1, 1319.3s, exit 0, no MemoryError
python -m pytest tests/grn/ -q                            # 91 passed
python -m pytest tests/ -q                                # 303 passed, 0 failed, 237.43s, exit code 0
```

- Independently re-verified (not trusted from the prior session's own report text) GRN-008's Pearson r=0.981, Spearman ρ=0.9994/0.895, and HES6 rank 12→12 directly against `grn008_stability_results.json`'s raw numbers — all exact.
- Independently re-verified REG-003's χ²=12.87, p=0.0049 directly against `reg003_depmap_subtype_representativeness.json` — exact. Then checked the chi-square test's own assumption (expected cell counts ≥5, Cochran's rule) and found 3/4 expected counts below 5 — a real validity gap, not previously checked. Added `exact_multinomial_gof_pvalue` (Monte Carlo, 500,000 simulations, `random_state=0`) and confirmed the finding holds (exact p=0.0074).
- Found and corrected a genuine stale claim: `phase4_candidate_evidence_table.csv`'s ASCL1 row said "not in pruned top-30," contradicted directly by Phase 4A's own `phase4_confounder_results.json::baseline_top_30` (ASCL1 at rank 7) generated the same session — corrected with a dated addendum, not a silent edit.
- GRN-011's dominant-dataset-excluded ranking comparison (top-30 ρ=0.566, HES6 12→18, YBX1 4→13, ASCL1 7→30) was computed directly from the real refit output (`grn_network_edges_dominant_dataset_excluded.csv`), re-pruned with the same K=20 as every other comparison this project has made, not simulated or asserted.
- Found and fixed a pre-existing checkbox/status-label mismatch in `master_completion_checklist.md` (TRAJ-006 labeled `CUT_FROM_SCOPE` but checkbox unchecked) via the same direct-recount discipline used 2026-10-11; corrected the Total row from a stale 34/40 (itself already wrong before this session) to a verified 35/4/39 (=78).

## Phase 5 completion (2026-10-12): REG-004, REG-005, Phase 6 gate (PERT-001)

Commands/evidence actually run this session:

```
python scripts/run_reg004_reg005_scoring.py   # real top-30, no refit (rankings rebuilt from already-saved CSVs)
python -m pytest tests/grn/ -q                 # 121 passed (91 prior + 16 REG-004 + 14 REG-005)
```

- REG-004's discovery-tier evidence was sourced from `grn_pruning_report_2026-10-11.json`'s DEF-034-fixed rescoring, NOT the stale `candidate_analysis.json` (confirmed directly: `candidate_analysis.json`'s FOS entry still shows the pre-fix 160/160/160 DE/trajectory/n_targets pattern that DEF-034 describes; the pruning report's FOS entry shows the corrected, discriminating 15/32/126).
- All stability/sensitivity rankings used by REG-004 (seed, cell-cycle-exclusion, dominant-dataset-exclusion) were recomputed fresh for the FULL top-30 directly from already-saved CSVs (`grn_network_edges.csv`, `_seed1.csv`, `_dominant_dataset_excluded.csv`) using the same already-tested `exclude_targets`/`prune_top_k_per_target`/`full_regulator_ranking` functions — no new model fit was run; the prior session's named-candidate-only comparisons (7-12 genes) are superseded for REG-004's purposes by this full-30 recomputation, not replaced in their own original reports.
- REG-005's rule was applied by the script, not hand-computed; its per-clause JSON output was then independently spot-checked by hand for HES6/FOS/YBX1/ASCL1/KLF6/SOX4/ZNF706/INSM1 against the raw DepMap/stability numbers before being trusted.
- A numeric error was caught and corrected during report drafting: an initial hand-estimate of "18 of 30 candidates composition-sensitive" was verified against the actual CSV and found to be wrong (actual: 22/30) — corrected before the final report was written, not left in.
- PERT-001's NO-GO decision is a direct, literal application of `deadline_execution_plan.md`'s own pre-existing 5-condition rule to REG-005's actual output — not a new rule invented for this session.

## Final scientific results audit and report preparation (2026-10-12)

No code changes, no model refits, no registry-status changes. Purely a re-verification pass against existing artifacts plus two new report files. Commands actually run this session:

```
git log -1 --oneline; git status --short; git diff --stat   # confirmed HEAD 9c6bd65, only notebooks/results/ untracked, empty diff, matching expected state
```

- Every quantitative value cited in `phase5_final_audit_2026-10-12/claim_to_evidence_ledger.md` was re-read directly from its raw CSV/JSON source this session (not recalled from a prior session's narrative report): `reg004_reg005_candidate_table.csv` (all 30 rows), `grn008_stability_results.json`, `grn011_confounder_results.json`, `grn011_dominant_dataset_ranking_comparison.json`, `reg003_depmap_subtype_representativeness.json`.
- Independently recounted the "22 of 30 candidates composition-sensitive" figure directly from `reg004_reg005_candidate_table.csv`'s `composition_sensitivity_material_change` column (22 True values) — matches the prior session's own corrected count exactly.
- Independently re-derived the "12 of 15 DepMap-tested candidates not significant" and "3 significant (FOS, HES6, KLF6)" breakdown directly from the same CSV's `depmap_significant` column for ranks 1-15 — not previously stated this explicitly anywhere, now documented.
- Checked `phase6_gate_assessment.md`'s prerequisite table against `deadline_execution_plan.md` lines 130-139's literal rule text verbatim — condition wording matches exactly, no paraphrase drift found.
- Checked three literature citations used in source code (van den Brink et al. 2017 *Nat Methods*; Huynh-Thu et al. 2010 *PLoS ONE*; Lambert et al. 2018 *Cell* 172(4):650-665) against established bibliographic knowledge — all three check out (correct journal, year, title); none altered.
- Searched the full repository for any claim about SCLC relapse rates — none found anywhere in code, reports, or README. Flagged in the ledger (CLM-20) as a gap to fill carefully (with a specific cohort citation), not an error to fix now.
- Flagged (CLM-21) that the README's four-subtype SCLC terminology (ASCL1/NEUROD1/POU2F3/YAP1) lacks an attached citation in the README itself — standard field terminology, not fabricated by this project, but not yet traceable to a specific reference from the README text alone.
- No defect requiring a code or threshold change was found this session — unlike the two prior sessions, which each found and fixed at least one genuine error (ASCL1's stale rank claim; the REG-005 test bug). This absence is reported directly rather than manufacturing a finding.
- Did not re-run the test suite: no source code was modified this session, so the prior session's fresh result at this same commit (`9c6bd65`, 333 passed, 0 failed, 244.65s) remains current and was not stale-cited without noting its origin.
- Produced `results/reports/phase5_final_audit_2026-10-12/claim_to_evidence_ledger.md` (22 claims, each traced to source) and `.../final_report_results_draft.md` (an 8-section judge-readable results narrative, explicitly labeled DRAFT and not a completion of DOC-005, which remains `NOT_STARTED` pending DOC-002/003/004).

## Deadline sprint toward 2026-11-28 (2026-11-21)

Commands/evidence actually run this session:

```
python -m pytest tests/ -q                                            # 334 passed (baseline, before this session's fixes)
python -m pytest tests/grn tests/ingestion tests/validation -q        # 211 passed (targeted, after GRN-009/010/REPRO-002 fixes)
python scripts/run_grn_candidate_analysis.py                           # re-run after GRN-009 rename; diffed old vs new candidate_analysis.json byte-for-byte except the new sclc_mean_is_essential_by_absolute_threshold field
python scripts/run_reg004_reg005_scoring.py                            # re-run twice this session (once after the baseline-reproduction check was added, once after GRN-009's fix); both times byte-identical to prior output except timestamp
python -m pytest tests/validation/test_cluster_comparison.py -q       # 6 passed (4 original + 2 new STAT-005 regression tests)
python -m pytest tests/ingestion/test_validate.py -q                   # 16 passed (14 original + 2 new STAT-006 regression tests)
python -m pytest tests/ingestion/ -q                                   # 61 passed (after REPRO-007's path-normalization fix)
scripts/run_grn_determinism_check.py (GRN-005)                         # launched in background, same-seed re-run; two memory readings (948MB, 1.59GB) taken before launch, both within the band GRN-008's successful serial refit already survived
```

- Independently verified, by direct code read, that GRN-009's field-name mismatch was a **live latent bug**, not cosmetic: `depmap_validation.py`'s current code wrote `sclc_more_essential_than_pan_cancer_direction`, while `reg004_scoring.py`/`reg005_decision_rule.py` read `sclc_selectively_essential_direction` from the same dict — confirmed this would raise `KeyError` on any fresh re-run, by checking it actually was the saved JSON's key (already correct, from an older code version) that let the pipeline work at all until now.
- Confirmed via direct Python import test (`cellreset.preprocessing.__file__` resolving to the real subpackage's `__init__.py`) that the flat `cellreset/preprocessing.py` zero-byte file was unreachable/fully shadowed before deleting it — not assumed from the registry's prior claim alone.
- Confirmed via direct code read (`resistance.py:158-162`) that `treatment_class` genuinely is constructed by string-parsing `dataset_name` — DATA-004 marked `FAILED` (not falsely `COMPLETE_VERIFIED`) with this specific evidence, consistent with R13's standing concern.
- Two citations verified via a real two-stage web-fetch agent search (first attempt hit Nature.com login walls on both candidate DOIs; second attempt via PubMed succeeded): Rudin et al. 2019 (PMID 30926931, confirmed) and SCLC-specific 5-year survival (~9%, SEER via ACS, confirmed, distinct from the all-lung-cancer 29.5% figure that must not be substituted for it). The abstract's "relapse within 2 years" remains unconfirmed after two genuine search attempts — flagged, not fabricated, as this session's single most important open item.
- `project_structure.txt` regenerated as a curated, hand-written, dated overview rather than a raw `tree` dump (which would have required including `data/`/`results/`/`venv/`'s thousands of files to be a literal "regeneration," judged not worth doing for a documentation-only file).
- **A third citation-verification attempt** (web-fetch agent, verbatim-text read of Gong & Salgia 2018, *J Oncol Pract* 14(6):359-366, PMID 29894664) closed CLM-20b: no source screened across all three attempts uses a 2-year relapse cutoff for SCLC; the real literature standard is 3-/6-month cutoffs. This is now a resolved "searched and genuinely unsupported" finding, not an open gap — `claim_to_evidence_ledger.md` and `DOC-005_final_report.md` both updated to cite the real figures in body text while leaving the student's abstract wording untouched per their explicit instruction. `DATA-005`/`REG-006` (DepMap portal release-version/download-date provenance) were checked and found genuinely unrecorded anywhere in the repository (`sample_info_metadata.json`/`CRISPRGeneEffect_metadata.json` lack this field, no download README exists) — left `NOT_STARTED` rather than inventing a release version, since only the student would know which DepMap portal release they actually downloaded.
