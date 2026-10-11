# Next Session Handoff — CELL-RESET v8.0 (Post Prompt-1 Fix Session)

Updated: 2026-10-10, immediately after commit `a13cc95`.

## What just got done (this session)

1. **REPRO-001 / DEF-014 resolved**: `.gitignore` narrowed (`results/` → `results/* + !results/reports/`); `results/reports/` (40 files, including all 12 audit deliverables) committed to git.
2. **REPRO-009 / DEF-032 resolved (newly discovered this session)**: git had been tracking a capitalized `Data/`/`Results/`/`Figures/`/`Notebooks/`/`Scripts/` skeleton since the first commit, aliased to the real lowercase working directories only because this machine's filesystem is case-insensitive — a severe, previously invisible cross-platform reproducibility break. Fixed via verified-zero-content-change case-only renames.
3. **DEF-033 discovered, NOT fixed (by design)**: ~850MB of DepMap CSVs are already baked into git history (commit `b9a8d04`). Fixing this requires a history rewrite — explicitly out of scope without separate authorization. Flagged as `REPRO-010`, `BLOCKED`.

All three are documented with full evidence in `defect_register.md` and `audit_evidence_index.md`. Commit `a13cc95` is the only commit made this session; nothing was pushed to any remote; no data was deleted or overwritten; no Python/pipeline code was touched (verified via `git diff --stat eb4b6dc a13cc95 -- cellreset/ tests/` = empty).

## The single highest-value next action

**Fix the resistance-score averaging bug (DEF-001) at all three sites, per the user's own "Prompt 2."** This is features `ANNOT-004`, `ANNOT-005`, `ANNOT-006`.

## Why this is next

Prompt 1's explicit gate ("Stop before Phase 2") has been satisfied: the repository is verified, audit reports are now safely tracked, storage has been measured (11GB free, stable), and no compute-heavy work was started. Prompt 2 depends on nothing else — the three buggy call sites are already precisely located:

- `cellreset/validation/circularity.py:119`
- `cellreset/validation/sensitivity.py:90`
- `cellreset/validation/pipeline.py:82` (the most consequential — it selects the focal cluster for the actual pseudobulk DE comparison, not just an internal robustness check)

All three currently compute `adata.obs.groupby("leiden", observed=True)["resistance_score"].mean().idxmax()` — unfiltered by `is_malignant`, in contrast to the already-correct `cellreset/annotation/discovery.py:125` and `cellreset/trajectory/pipeline.py:75-76`.

## Exact procedure

1. **Trace the intended definition first** (per Prompt 2 §1): read `discovery.py:95-126`'s inline comment (added in commit `961b247`) documenting the real-data numbers that motivated the original fix (cluster 7: 0.79 SD all-cells vs. 0.31 SD malignant-only) — this is the authoritative statement of the intended estimand (malignant-cell-only mean resistance score). Do not re-derive it from scratch.
2. Fix all three sites: change `adata.obs.groupby(...)` to `adata.obs[adata.obs["is_malignant"]].groupby(...)` (or reuse an existing malignant-filtered variable already in scope — e.g. `validation/pipeline.py:75` already computes `malignant = _minimal_adata_for_pseudobulk(adata, adata.obs["is_malignant"].to_numpy())` one line earlier; prefer using that variable's underlying mask over `adata.obs` directly rather than introducing a second, redundant filter expression).
3. Add regression tests per Prompt 2 §3 — at minimum, one synthetic fixture per fixed module where the all-cells mean and the malignant-only mean would select *different* clusters as the argmax, asserting the malignant-only one wins. Model on `tests/annotation/test_discovery.py::test_mean_resistance_score_excludes_non_malignant_cells`.
4. Run the new + full test suite (expect 217 + 3 new = 220 passing, 0 failed).
5. Recompute the affected analyses (VIM-removal circularity test, threshold-sensitivity sweep, pseudobulk DE suite) — **write corrected outputs to new, clearly-named files; do not overwrite `rigor_report.json`/`validation_report.md`/the existing pseudobulk report in place**, so the old-vs-new comparison Prompt 2 §4 asks for remains possible.
6. Compare old vs. new: check specifically whether `validation/pipeline.py`'s fix changes which cluster is selected as the pseudobulk focal cluster (it currently selects cluster 7 under both the buggy and fixed definition, per this audit's analysis — but this must be *confirmed freshly after the actual fix*, not assumed from the audit's prediction).
7. Update `defect_register.md` (mark DEF-001 resolved or partially resolved per outcome), `feature_registry.csv` (ANNOT-004/005/006 → `COMPLETE_VERIFIED` or `TESTING`), `master_completion_checklist.md`, `scientific_validity_matrix.md` (if any claim's evidence changed), and this handoff file.

## Prerequisites

None beyond what's already done — storage is stable (11GB free, no compute-heavy operation needed for this fix), the test suite runs in ~5.5 minutes which is safe to repeat.

## Expected outputs

3 modified source files, 3+ new test functions, 2-3 new report output files (named distinctly from the originals), an updated defect register entry, updated feature/checklist statuses.

## Success criteria

All existing tests + new regression tests pass (220/220 expected); the fix is verified to actually change behavior in at least the synthetic test case (i.e., the new tests fail against the pre-fix code and pass against the post-fix code — this should be checked, not assumed); old-vs-new comparison for the three recomputed analyses is documented either way (same conclusion or changed conclusion).

## Failure criteria and fallback

If fixing `validation/pipeline.py:82` changes the pseudobulk DE focal-cluster selection away from cluster 7, **stop and report this as a significant finding** before updating any downstream document — this would mean the project's headline differential-expression result was computed on the wrong cluster, which is a materially different situation from a cosmetic statistics correction and needs its own write-up before proceeding to Prompt 3 (GRN pruning).

## Everything after this

Per the user's own prompt sequence: Prompt 3 (GRN pruning/reproducibility) depends on Prompt 2 completing cleanly; Prompt 4 (confounder/robustness) depends on Prompt 3; Prompt 5 (Nov 9 Phase 6 go/no-go) depends on Prompt 4; Prompts 6-8 (report, final audit, submission readiness) follow in order through Dec 31. See `deadline_execution_plan.md` for the full calendar mapping — it already aligns with this exact sequence.
