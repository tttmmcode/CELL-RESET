# GRN-011 Results — Confounders Beyond Dissociation-Stress

Date: 2026-10-12. Plan: `grn011_analysis_plan.md` (written before any result below was inspected). Raw output: `grn011_confounder_results.json` (Sections 1/2/3-step1/4), `grn011_dominant_dataset_refit_summary.json` + `grn_network_edges_dominant_dataset_excluded.csv` (Section 3 step 2, the contingent bounded refit).

## 1 — Cell-cycle-associated expression: no detectable sensitivity

**Structural finding, fixed before any ranking comparison**: 0/5 `CELL_CYCLE_MARKERS` (MKI67, PCNA, TOP2A, CCNB1, MCM2) are in the 1,378-TF regulator panel; all 5 are in the 161-gene target panel (via `priority_targets.py`'s own `CELL_CYCLE_MARKERS` source). **Regulator-exclusion is therefore not applicable** for this confounder — a different situation from GRN-007's stress-gene set, which had members in both pools.

**Target-exclusion result**: removing the 5 cell-cycle markers from the target panel and re-pruning (same K=20) left the ranking **essentially identical** to the Phase 3 baseline: top-30 Spearman ρ=0.989, top-30 overlap 30/30 (100%), top-10 overlap 10/10. Every tracked candidate's rank is **exactly unchanged**: HES6 12→12, FOS 1→1, JUNB 2→2, JUN 3→3, YBX1 4→4, ASCL1 7→7, KLF6 13→13. No candidate crosses the pre-declared material-change threshold (>5 rank positions or top-30 ρ<0.7) — not close to it, in either direction.

**Interpretation**: the pruned network's regulator ranking shows no detectable sensitivity to whether these 5 proliferation markers are counted as predictable targets. This is a cleaner (less ambiguous) result than GRN-007's stress-gene finding, likely because cell-cycle markers are a much smaller fraction of the 161-gene target panel and are not simultaneously present in the regulator pool (unlike several stress genes, which are both top regulators AND targets).

**What this does and does not show**: as with GRN-007, this is a ranking-input sensitivity test on the already-fitted edge table, not a model-refitting test. It cannot show whether the OTHER regulators' underlying fitted importances would differ had the tree ensemble never seen these 5 genes as targets.

## 2 — Sequencing depth / library complexity: a new, previously undocumented finding

**Context**: the GRN input matrix is already library-size-normalized (median-size-factor + log1p, from raw counts, applied in `gene_panel.py` before any model fitting) — this analysis tests only a *residual* association after that existing adjustment, not a raw/unadjusted one.

**Method**: Spearman correlation between each of the top-30 regulators' own normalized expression (rebuilt fresh for the same 2,141 cells, Gate A+B only, no Gate D refit) and each cell's `total_counts` and `complexity`. Threshold fixed in advance: |ρ|≥0.3 = "residually depth/complexity-associated."

**Result: 13 of the top 30 regulators (43%) are flagged**, including four of this project's named candidates:

| Candidate | total_counts ρ | complexity ρ | Flagged? |
|---|---:|---:|---|
| HES6 | 0.417 | −0.352 | **Yes (both)** |
| FOS | −0.307 | 0.317 | **Yes (both)** |
| KLF6 | 0.332 | −0.283 | **Yes (total_counts)** |
| YBX1 | 0.293 | −0.318 | **Yes (complexity)** |
| JUN | −0.083 | 0.156 | No |
| JUNB | −0.197 | 0.223 | No |
| ASCL1 | 0.097 | −0.033 | No |

Full 30-regulator list, exact values, and the remaining 9 flagged non-candidate regulators (ATF4, ELF3, HMGA1, HOXB2, INSM1, JUND, TFDP1, ZNF706, plus KLF4) are in `grn011_confounder_results.json`.

**This is a genuinely new finding, not previously documented anywhere in this project**: HES6, in particular, shows the single strongest depth correlation of any tracked candidate (ρ=0.417), despite having already passed both GRN-007 (stress-exclusion) and GRN-008 (independent model-fit stability) without any flag. GRN-011 is the first axis to raise a technical-confound concern specifically about HES6.

**What this can and cannot show**: this is a technical-artifact *characterization* of individual genes' own expression, categorically different in kind from the ranking-sensitivity tests in Sections 1, 3, and 4 — it says nothing directly about network rank, and is not merged into any other score. It cannot show whether the network's FITTED structure is itself depth-confounded (that would require regressing out depth and refitting — not attempted this session, a disclosed limitation, not a negative result). A high residual correlation also does not, by itself, mean a candidate's biology is "just" a depth artifact — only that this one specific technical explanation has not been ruled out for it.

## 3 — Batch (`dataset_name`) effects

### Step 1 — composition characterization

The 2,141-cell GRN pilot scope spans 24 distinct `dataset_name` values. One dataset, `GSM4104147_SC39.LB17019.matrix`, contributes **622/2,141 cells (29.1%)** — above the pre-declared 25% "composition-dominant" threshold. This dominance is **not an artifact of this project's sampling design**: the same underlying cell line (SC39) contributes an almost identical share (34.1%, 38,658/113,382 cells) of the full malignant-cell pool the scope was drawn from — it is a property of the source cohort, not something `cell_scope.py`'s stratification introduced or could have avoided while still preserving cluster/treatment diversity.

### Step 2 — bounded genuine refit: a major, genuine finding

The single bounded refit (same seed, same gene panel, `GSM4104147_SC39.LB17019.matrix`'s 622 cells excluded, 1,519 cells remaining, `n_jobs=1`) completed successfully in 1,319.3s (22.0 min) — no resource failure. Raw output: `grn_network_edges_dominant_dataset_excluded.csv` (221,831 edges, same TF×target structure as baseline), `grn011_dominant_dataset_refit_summary.json`, `grn011_dominant_dataset_ranking_comparison.json`.

Re-pruned at the same K=20 and compared against the Phase 3 baseline pruned ranking:

- **Top-30 Spearman ρ = 0.566**, top-10 overlap 5/10, top-30 overlap 21/30. **This crosses the pre-declared material-change threshold (ρ<0.7) decisively** — far more than any other sensitivity test run across GRN-007, GRN-008, or GRN-011 Sections 1/2.
- Dropped out of the top-30 entirely: ATF4, DLX5, HMGA1, HMGN3, HOXB2, SOX11, SOX4, TFDP1, ZNF706.
- Newly entered the top-30: EHF, IRF1, KLF13, MAFF, MXD3, MYBL2, NHLH1, TBPL2, TFAP2B.

**Per-candidate rank, baseline (2,141 cells) vs. dominant-dataset-excluded (1,519 cells)**:

| Candidate | Baseline rank | Dominant-excluded rank | Δ | Crosses >5-position threshold? |
|---|---:|---:|---:|---|
| **HES6** | 12 | **18** | +6 | **Yes** |
| FOS | 1 | 2 | +1 | No |
| JUN | 3 | 3 | 0 | No |
| JUNB | 2 | 4 | +2 | No |
| **YBX1** | 4 | **13** | +9 | **Yes** |
| **ASCL1** | 7 | **30** | +23 | **Yes** — nearly drops out of the top-30 entirely |
| KLF6 | 13 | 9 | −4 | No (rank *improves*) |

**This is the single most consequential finding in GRN-011, and must not be softened**: HES6, YBX1, and ASCL1 all show substantial rank sensitivity to the removal of the single largest contributing sample. HES6's rank moves by 6 positions (12→18), crossing the same material-change threshold used consistently since GRN-007. This is a **new axis of sensitivity GRN-008 did not and could not detect** — GRN-008 tested a different random seed on the *same* 2,141 cells and found HES6 essentially perfectly stable (rank 12→12, pruned Spearman ρ=0.895 for the *whole* ranking). GRN-011 Section 3 tests the *same* seed on a *different* (smaller, differently-composed) set of cells and finds a materially larger shift (ρ=0.566 for the whole ranking). **Seed-stability and composition/batch-stability are different kinds of evidence that answer different questions, exactly as this project's standing discipline requires they be kept separate — they must never be merged into one "robustness score."** A candidate can be stable under one and sensitive under the other, as HES6 now demonstrably is.

**A real, disclosed limitation of this one test**: removing the dominant dataset changed BOTH composition AND cell count (2,141→1,519, a 29% reduction) at the same time — these two effects are confounded in this single test and cannot be separated without a further, more expensive experiment (e.g., a composition-matched random 1,519-cell subsample as a control for the pure sample-size effect). This is not attempted this session (an additional genuine refit, not budgeted for or decided in advance). **What can be said with the evidence in hand**: GRN-008's seed-only perturbation, which does NOT change the cell count or composition, produced a dense/pruned pair of Spearman ρ of 0.9994/0.895 — i.e., pure model-fitting noise alone, at the full 2,141-cell count, is quite small. The dominant-dataset-exclusion ρ of 0.566 is far below even the lower (pruned, K=20) end of that noise band, which is suggestive (not proof) that composition change, not merely the cell-count reduction, is doing real work here — but this comparison is not a formal test of that separation and is stated as a reasoned inference, not a verified decomposition.

**What this does and does not show**: this is a genuine model-refit test (unlike Sections 1 and the GRN-007 exclusion mechanism, which only filter an already-fitted edge table) — it directly tests whether the fitted network structure itself, not just the ranking-aggregation step, depends on this one sample's presence. It is a single bounded test (one dataset excluded, not an exhaustive 24-way leave-one-out sweep) and does not establish how every other dataset's removal would behave — the 23 non-dominant datasets remain untested, a disclosed, resource-driven scope limitation (an exhaustive sweep was estimated at ≈17 hours of serial compute and judged infeasible this session; see `grn011_analysis_plan.md`).

## 4 — PDX-source / cohort-composition

Chi-square goodness-of-fit, scope (2,141 cells) vs. the full 113,382-cell malignant pool:

| Axis | χ² | p-value | Significant at p<0.01? |
|---|---:|---:|---|
| `cell_line` (10 categories) | 30.87 | 0.00031 | **Yes** |
| `source_hint` (2 categories: GSE138267 vs GSE164404) | 0.30 | 0.581 | No |

**`cell_line` composition differs significantly between the scope and the pool** it was drawn from (expected, given `build_grn_cell_scope` stratifies by leiden cluster × `dataset_name` × `treatment_class`, not by `cell_line` directly — this is a disclosed, by-design property, not a sampling defect; see `grn011_analysis_plan.md`, Section 4). **`source_hint` composition is well-preserved** (95.6% GSE138267 / 4.4% GSE164404 in-scope vs. 95.3%/4.7% in the pool — the two numbers are close enough that this axis shows no detectable skew from sampling, though the underlying cohort itself is already heavily dominated by one study, a pre-existing data property this finding does not change).

Expected-cell-count check (per the same validity discipline applied to REG-003 in this session): the `cell_line` comparison's smallest expected count is `n_scope_SC55-3 ≈ 2141 × (364/113382) ≈ 6.9` — all expected counts exceed 5, so the chi-square approximation is reliable here (unlike REG-003's 26-line comparison); no exact test is required for this result.

## Summary across all four axes

| Axis | Mechanism | Any candidate crosses the material-change threshold? |
|---|---|---|
| Cell-cycle | Target-exclusion (ranking input) | No — ranking unchanged for every candidate |
| Sequencing depth/complexity | Residual expression correlation (characterization) | N/A (not a ranking test) — but HES6, FOS, KLF6, YBX1 flagged as residually associated |
| Batch (`dataset_name`) | Composition + bounded genuine refit | Composition: dominant (29.1%, a cohort property, not a sampling defect). **Refit: yes — top-30 ρ=0.566, decisively below threshold. HES6 (+6), YBX1 (+9), and ASCL1 (+23) all cross the material-change threshold.** |
| PDX-source/cohort (`cell_line`, `source_hint`) | Composition chi-square | `cell_line`: yes, by sampling design (disclosed). `source_hint`: no. |

**Headline finding**: of the four confounder axes tested, **batch/sample composition (Section 3) is by far the most consequential** — more than GRN-007's dissociation-stress test, and the only axis GRN-008 could not have detected (seed-only perturbation vs. composition change are different questions). HES6 is stable under seed resampling (GRN-008) and under cell-cycle/stress-target exclusion (GRN-007, Section 1), but **sensitive to the removal of the single dominant sample** (Section 3). This must be carried forward as a named, specific caveat on HES6 (and more severely on YBX1 and ASCL1) in any candidate table or future REG-005 rule — not averaged away or omitted because other axes looked stable.

**No claim of causal validation, biological confirmation, or cross-dataset reproducibility is made anywhere in this report.** GRN-011 characterizes sensitivity and composition exactly as GRN-007 did; it does not and cannot establish that any candidate is a validated regulator. The composition-sensitivity finding is a reason for additional caution, not a disqualification — it has not been tested against the other 23 datasets, and a composition-matched cell-count control was not run.
