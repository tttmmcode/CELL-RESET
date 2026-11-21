# Statistics Appendix (DOC-002)

Consolidates every sensitivity/robustness test run anywhere in this project, with effect sizes and uncertainty (not just a pass/fail or a bare p-value), each cross-referenced to the exact script/report that produced it. Companion to `final_report_results_draft.md`, which cites this appendix rather than repeating these tables. Every number below was re-read directly from its source JSON this session (2026-11-21), not recalled from memory of an earlier description.

## 1. Phase 3 — Cell-state/circularity robustness (cluster 7)

Source: `results/reports/validation_postfix_2026-10-10/rigor_report.json::part_circularity_sensitivity`, produced by `cellreset.validation.circularity`.

### 1.1 VIM-removal circularity test (4 variants)

| Variant | Resistance-score rank (cluster 7) | Resistance score | SCLC-Y rank (cluster 7) | SCLC-Y score | Resistance-rank ρ vs. baseline | SCLC-Y-rank ρ vs. baseline |
|---|---:|---:|---:|---:|---:|---:|
| A — original (baseline) | 1st | 0.3147 | 1st | 0.2318 | 1.000 | 1.000 |
| B — VIM removed from SCLC-Y panel only | 1st | 0.3147 | **10th** | −0.0194 | 1.000 | **−0.236** |
| C — VIM removed from EMT/plasticity panel only | **3rd** | 0.0822 | 1st | 0.2318 | 0.952 | 1.000 |
| D — VIM removed from both | **3rd** | 0.0822 | **10th** | −0.0194 | 0.952 | **−0.236** |

**Effect size interpretation**: the resistance-score rank is moderately sensitive (1st→3rd, ρ=0.952 — a real but small drop) to VIM removal from the EMT panel specifically. The SCLC-Y subtype-identity rank is severely sensitive (1st→10th, ρ=−0.236 — a near-total, sign-reversing rank disruption) to VIM removal from the SCLC-Y panel. These are two different claims about cluster 7 responding very differently to the same perturbation — never merged into one "robust/not robust" verdict (ANNOT-008).

### 1.2 Threshold-perturbation sweeps (±20%, ±10% around each baseline)

Source: `rigor_report.json::part_threshold_sensitivity`.

| Parameter | Baseline | Sweep range tested | Effect-size range | Agreement with baseline (at ±20%) |
|---|---:|---|---|---:|
| `celltype.malignant_score_threshold` | 0.10 | 0.08–0.12 | n_malignant 113,152–114,852 (of 121,227 total cells) | 98.8%–100% |
| `subtype.hybrid_margin` | 0.05 | 0.04–0.06 | hybrid fraction of malignant cells: 1.05%–1.71% | n/a (monotonic, no reversal) |
| `resistance.resistant_percentile` | 0.75 | 0.60–0.90 | cluster 7's enrichment ratio (vs. its own malignant-fraction baseline): 1.58×–2.85× | n/a (monotonic increase with percentile) |

**Effect size interpretation**: all three parameters move cluster 7's statistics monotonically and smoothly across the tested range — no threshold choice near the baseline produces a qualitatively different conclusion. This is the strongest-surviving robustness check of the four Phase 3 ran (the others being VIM-removal, malignant-only restriction, and leave-one-sample-out).

### 1.3 Leave-one-sample-out (dataset-level, the valid resampling unit)

Source: `results/reports/cluster_comparison/cluster5_vs_cluster7.json::leave_one_sample_out`.

| Cluster | Baseline mean resistance score (malignant-only) | n datasets leave-one-out tested | Max |Δ| (absolute) | Max |Δ| (% of baseline) |
|---|---:|---:|---:|---:|
| 5 | 0.0559 | 24 | 0.0267 | **47.8%** |
| 7 | 0.3147 | 23 | 0.1211 | **38.5%** |

**Effect size interpretation**: cluster 5's baseline score is near zero, so even a small absolute change (0.027) is a large relative swing (47.8%) — a direct consequence of dividing by a small baseline, not evidence that cluster 5 is "less stable" in an absolute sense. Cluster 7's larger absolute baseline (0.315) means its 38.5% maximum relative swing is a genuinely larger absolute change (0.121). Neither cluster's ranking is driven by a single dominant sample (no single leave-one-out exclusion flips either cluster's qualitative story), but the relative-percentage comparison between the two clusters should not be read at face value without this denominator caveat.

## 2. Phase 4 — GRN-007 dissociation-stress confounder (ranking-input sensitivity, no refit)

Source: `results/reports/phase4_grn_robustness_2026-10-11/phase4_grn_confounder_report.md`, raw `phase4_confounder_results.json`.

| Variant | Top-30 Spearman ρ (common universe) | Top-10 overlap | Top-30 overlap |
|---|---:|---:|---:|
| Regulator exclusion, broad (8 genes) | 0.957 | 5/10 | 22/30 |
| Regulator exclusion, narrow (6 genes) | 0.964 | 5/10 | 24/30 |
| Target exclusion, broad (19 genes) | 0.989 | 8/10 | 28/30 |

| Regulator | Baseline rank | Target-excl. rank | Baseline importance | Target-excl. importance | % change |
|---|---:|---:|---:|---:|---:|
| FOS | 1 | 2 | 1.189 | 0.810 | **−32%** |
| JUNB | 2 | 3 | 1.072 | 0.774 | **−28%** |
| JUN | 3 | 4 | 1.038 | 0.757 | **−27%** |
| YBX1 (non-stress comparator) | 4 | 1 | 0.931 | 0.817 | −12% |
| SOX4 (non-stress comparator) | 5 | 5 | 0.830 | 0.703 | −15% |

**Effect size interpretation**: FOS/JUNB/JUN lose roughly double the relative importance (27–32%) that non-stress comparators lose (12–15%) when stress-gene targets are removed — a real, quantified, partial confound. None of the three drop below rank 4, so the confound does not fully explain their centrality either.

## 3. Phase 4 — GRN-008 genuine model-refit stability (different seed, same cells)

Source: `results/reports/phase4_grn_robustness_2026-10-11/grn008_stability_results.json`.

| Comparison | Effect size |
|---|---:|
| Edge-level importance, seed=0 vs. seed=1 (221,831 common pairs) | Pearson r = **0.9807** (p<10⁻³⁰⁰) |
| Full ranking, dense network (1,378 regulators), top-30 | Spearman ρ = **0.99940** |
| Full ranking, pruned K=20 network (583 common regulators), top-30 | Spearman ρ = **0.8954** (p≈2.4×10⁻²⁰⁶) |
| Top-30 overlap, dense | 30/30 |
| Top-30 overlap, pruned K=20 | 27/30 (dropped: MEF2C, NR4A1, ZEB2; entered: HES1, NKX2-1, XBP1) |
| HES6 rank, dense | 13 (seed0) → 12 (seed1) |
| HES6 rank, pruned K=20 | 12 → 12 (identical) |

## 4. Phase 5 — GRN-011 confounder/composition tests

Source: `results/reports/phase5_grn011_2026-10-12/grn011_confounder_results.json`, `grn011_dominant_dataset_ranking_comparison.json`.

| Axis | Top-30 Spearman ρ | Top-10 overlap | Top-30 overlap | Effect on tracked candidates |
|---|---:|---:|---:|---|
| Cell-cycle target exclusion (§1) | 0.9891 | 10/10 | 30/30 | Every tracked candidate's rank exactly unchanged (HES6, FOS, JUNB, JUN, YBX1, ASCL1, KLF6 all Δ=0) |
| Dominant-dataset exclusion, genuine refit (§3) | **0.5663** (p≈2.0×10⁻³⁸) | 5/10 | 21/30 | HES6 Δ=+6 (12→18), YBX1 Δ=+9 (4→13), ASCL1 Δ=+23 (7→30) — all cross the 5-position material-change threshold; 22/30 candidates overall exceed it |

### 4.1 Sequencing depth/library-complexity residual association (§2) — characterization, not a ranking test

| Candidate | Spearman ρ vs. total_counts | Spearman ρ vs. complexity | Flagged (|ρ|≥0.3)? |
|---|---:|---:|---|
| HES6 | 0.417 | −0.352 | Yes (both) |
| FOS | −0.307 | 0.317 | Yes (both) |
| KLF6 | 0.332 | −0.283 | Yes (total_counts) |
| YBX1 | 0.293 | −0.318 | Yes (complexity) |

13 of 30 top candidates (43%) flagged on at least one covariate; full per-regulator table in the source JSON.

### 4.2 PDX-source/cohort composition (§4)

| Axis | χ² | p-value | Significant at p<0.01? | Expected-count validity |
|---|---:|---:|---|---|
| `cell_line` (10 categories, scope vs. full malignant pool) | 30.87 | 0.00031 | Yes | All expected counts >5, asymptotic test reliable |
| `source_hint` (2 categories) | 0.30 | 0.581 | No | — |

## 5. REG-003 — DepMap cohort-representativeness

Source: `results/reports/reg003_depmap_subtype_representativeness_2026-10-11/`.

| Test | Statistic | p-value | Note |
|---|---:|---:|---|
| Asymptotic χ² (26-line CRISPR-tested cohort vs. PDX cohort) | 12.87 | 0.0049 | 3 of 4 expected cell counts <5 (Cochran's rule) — approximation flagged unreliable |
| Monte Carlo exact multinomial GOF (500,000 simulations, `random_state=0`) | 12.87 (same statistic) | **0.0074** | Corrected, methodologically appropriate test; qualitative conclusion (p<0.01) unchanged from the asymptotic result |
| All-77-line cohort vs. PDX cohort (asymptotic only) | 7.64 | 0.054 | Borderline, not re-tested exactly (conservative direction) |

## 6. REG-004/REG-005 — candidate decision-rule outcome

Source: `results/reports/phase5_grn011_2026-10-12/reg004_reg005_candidate_evidence.json` (re-generated 2026-11-21 after the GRN-009 field-name fix; byte-identical to the prior run except timestamp).

- **0 of 30 candidates** satisfy all five criteria (`{"DOES_NOT_MEET_CRITERIA": 30}`).
- 3 candidates (HES6, FOS, KLF6) fail on exactly one criterion each; 27 fail on two or more.
- HES6: 4/5 criteria pass; fails only dominant-dataset composition stability (Δ=+6, exceeds the ±5 threshold).

## Methodological note on the material-change threshold

Every ranking-comparison test above (GRN-007/008/011) uses the same pre-declared threshold, fixed before any of these comparisons were run: **a rank shift exceeding ±5 positions, or a whole-ranking Spearman ρ below 0.7, counts as a material change.** `MATERIAL_CHANGE_RANK_THRESHOLD = 5` (`cellreset/grn/reg004_scoring.py`). This threshold was never adjusted after seeing any individual result.
