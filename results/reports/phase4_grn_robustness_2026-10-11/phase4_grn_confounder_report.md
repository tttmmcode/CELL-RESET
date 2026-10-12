# Phase 4A — GRN Dissociation-Stress Confounder Report (GRN-007)

Date: 2026-10-11. Plan fixed in advance: `phase4_analysis_plan.md`. Raw results: `phase4_confounder_results.json` (produced by `scripts/run_grn_confounder_analysis.py`, which performs no model refit — see that script's and `confounder_analysis.py`'s docstrings).

## Baseline reproduction

Reloaded `results/reports/grn/grn_network_edges_pruned_top20.csv` (Phase 3's K=20 pruned network) directly, rather than re-pruning from scratch, as a reproduction check. Full ranking (648 regulators) computed via the new, tested `full_regulator_ranking` function. Top-3 regulators: FOS (1), JUNB (2), JUN (3) — matches Phase 3's report exactly. HES6: rank 12, summed importance 0.442, 78 targets — also matches Phase 3 exactly. **Baseline reproduces cleanly.**

## Comparisons run

All three variants exclude genes from the original, unmodified `grn_network_edges.csv` (221,831 edges) and re-apply the same top-K-per-target (K=20) pruning used for baseline — no parameter changed except which genes were excluded, and from which side (regulator vs. target).

| Variant | Genes requested | Genes actually present (and excluded) | Edges after exclusion + pruning | Top-30 Spearman ρ (common universe) | Top-10 overlap | Top-30 overlap |
|---|---|---|---|---:|---:|---:|
| Regulator exclusion, broad (Set A, 19 genes) | 19 | 8 (ATF3, EGR1, FOS, FOSB, JUN, JUNB, KLF4, KLF6) | 3,220 | 0.957 | 5/10 | 22/30 |
| Regulator exclusion, narrow (Set B, 8 genes) | 8 | 6 (FOS, JUN, JUNB, FOSB, EGR1, ATF3 — HSPA1A/HSPA1B are not regulators in this network) | 3,220 | 0.964 | 5/10 | 24/30 |
| Target exclusion, broad (Set A, 19 genes) | 19 | 19 (all present as targets) | 2,840 | 0.989 | 8/10 | 28/30 |

**Important precision on the top-30 overlap counts**: for both regulator-exclusion variants, **every single top-30 regulator that "dropped out" is one of the excluded genes itself** — zero non-excluded regulators lost top-30 membership as an indirect/collateral effect. (Broad: dropped = {ATF3, EGR1, FOS, FOSB, JUN, JUNB, KLF4, KLF6} — exactly the 8 excluded regulators. Narrow: dropped = {ATF3, EGR1, FOS, FOSB, JUN, JUNB} — exactly the 6 excluded regulators.) So the "22/30" and "24/30" overlap fractions understate how stable the *non-stress* portion of the ranking actually is — read correctly, they say "removing the stress genes removes exactly the stress genes from the list, and nothing else drops out," which is a stronger and more precise statement than the raw fraction alone conveys.

For target exclusion, the 2 top-30 dropouts (INSM1, NR4A1) are **not** excluded genes themselves (none of the 19 excluded genes were themselves top-30 regulators at baseline in a way that would trivially explain this) — this is a genuine, if small, indirect reshuffling effect, distinct in kind from the regulator-exclusion variants' purely mechanical dropouts.

## Candidate-level results

### HES6

| | Baseline | Regulator-excl. broad | Regulator-excl. narrow | Target-excl. broad |
|---|---:|---:|---:|---:|
| Rank | 12 | **6** | **6** | **10** |
| Summed importance | 0.442 | 0.542 | 0.531 | 0.406 |
| n_targets | 78 | 102 | 99 | 72 |

**Interpretation, stated precisely (per the plan's material-change threshold, >5 rank positions or ρ<0.7):**
- HES6's rank change under regulator exclusion (12→6, a 6-position improvement) exceeds the predeclared material-change threshold. **This is a mechanical consequence of removing six-to-eight dominant competitors from a fixed per-target top-20 slot allocation — when FOS/JUN/JUNB/etc. are excluded from a target's top-20 candidate pool, the next-best regulators (HES6 among them, for some targets) take their place.** This is not new evidence that HES6 is a stronger or more biologically important regulator; it is a statement about how ranking math responds to a smaller competitor pool. The underlying `ExtraTreesRegressor` fit is unchanged — HES6's actual feature importance values were never recomputed.
- HES6's rank change under target exclusion (12→10, a 2-position improvement) is **below** the material-change threshold — stable under this perturbation. Its absolute summed importance and target count both *decreased* (it lost its edges to the 19 removed stress-gene targets, same as everyone else), but its relative rank improved slightly because several other regulators lost proportionally more of their importance from those same removed targets than HES6 did.
- **Across all three variants, HES6 never drops out of a reasonable "notable candidate" range (6th–12th of several hundred regulators) and never catastrophically collapses.** It also never becomes implausibly dominant (e.g., rank 1). Both directions of a potential confound story — "HES6 is only prominent because of stress genes" and "HES6 is secretly more important than it looks" — are equally unsupported by this data; the honest statement is that its measured rank is somewhat sensitive to the regulator-candidate pool's composition, in the mechanically-expected direction.

### FOS / JUN / JUNB (and other stress-panel regulators)

The most informative result of this phase is from the **target-exclusion** variant (the one that does not remove these genes from the ranking directly, so their rank change is not a tautology):

| | Baseline rank | Target-excl. rank | Baseline summed importance | Target-excl. summed importance | Change |
|---|---:|---:|---:|---:|---:|
| FOS | 1 | 2 | 1.189 | 0.810 | **−32%** |
| JUNB | 2 | 3 | 1.072 | 0.774 | **−28%** |
| JUN | 3 | 4 | 1.038 | 0.757 | **−27%** |
| YBX1 (non-stress comparator) | 4 | **1** | 0.931 | 0.817 | −12% |
| SOX4 (non-stress comparator) | 5 | 5 | 0.830 | 0.703 | −15% |
| EGR1 | 9 | 11 | 0.550 | 0.350 | −36% |
| ATF3 | 10 | 12 | 0.538 | 0.321 | −40% |
| FOSB | 18 | 28 | 0.255 | 0.088 | −65% |
| KLF4 | 20 | 27 | 0.225 | 0.098 | −57% |
| KLF6 | 13 | 16 | 0.412 | 0.237 | −42% |

**Interpretation**: when the stress-gene targets are removed from the network entirely, FOS/JUNB/JUN each lose 27–32% of their summed importance — substantially more than the two non-stress comparators (YBX1 −12%, SOX4 −15%). **YBX1 overtakes FOS for rank 1.** This is genuine, non-tautological evidence that a material fraction of FOS/JUN/JUNB's network centrality comes specifically from their value in predicting *other dissociation-stress genes' expression* — consistent with, and quantifying for the first time, the confound this project had already qualitatively flagged (27% of top-centrality regulators being stress genes). **It does not fully explain their ranking away**: FOS/JUNB/JUN remain ranks 2–4 even with every stress-gene target removed, so some of their centrality reflects predicting non-stress targets too. The correct statement is "FOS/JUN/JUNB's top ranking is partially, not wholly, attributable to the dissociation-stress confound" — neither "it's all an artifact" nor "it's not a confound at all" is supported.

## Separated conclusions (per the task's required distinctions)

- **HES6 is consistently ranked in a notable range (6th–12th) across all tested variants.** Supported.
- **HES6's exact rank depends on whether stress-associated regulators are counted as competitors** (12→6 when they're excluded). Supported, and explained as a mechanical ranking-math effect, not new biological evidence.
- **HES6 is biologically plausible as a neuroendocrine-lineage-associated factor.** Carried forward from prior reports (DepMap essentiality, non-dissociation-stress gene); not re-tested this phase.
- **HES6 has evidence specifically linking it to chemotherapy resistance, as opposed to general SCLC biology.** Not supported by anything produced in this phase or prior phases — no such test has been run.
- **HES6 has experimentally demonstrated causal effects.** Not supported. No wet-lab or perturbation data exists anywhere in this project.
- **FOS/JUN/JUNB's top ranking is partially driven by predicting other stress genes' expression.** Supported, quantified for the first time this phase (27–32% importance loss on target exclusion, versus 12–15% for non-stress comparators).
- **FOS/JUN/JUNB's ranking is NOT entirely a dissociation-stress artifact.** Also supported — they remain top-4 even with all stress-gene targets removed.

## What this analysis does not establish

- Whether the OTHER (non-excluded) regulators' fitted importance VALUES (not just their relative rank after the fact) would differ had stress genes never been offered to the `ExtraTreesRegressor` as candidate features during fitting. That requires a refit, which was not performed this phase (resource-blocked; see `phase4_grn_stability_report.md` and `phase4_analysis_plan.md`).
- Any claim about chemoresistance specifically, as opposed to general transcriptional centrality in this dataset.
- Any claim stronger than "discovery-stage candidate" for HES6 or any other regulator.

## Tests and validation

- New modules: `cellreset/grn/ranking_comparison.py` (`full_regulator_ranking`, `compare_rankings`, `regulator_detail`), `cellreset/grn/confounder_analysis.py` (`exclude_regulators`, `exclude_targets`, the two stress-gene-set constants).
- 26 new tests (`tests/grn/test_ranking_comparison.py`, `tests/grn/test_confounder_analysis.py`): ranking construction and ordering, deterministic tie-breaking, duplicate-row handling, empty/degenerate input, missing-gene handling, no-input-mutation checks, reproducibility across repeated calls, common-universe construction, explicit-denominator top-K overlap, rejection of invalid parameters.
- `pytest tests/grn/ -q` → **55 passed** (29 pre-existing + 26 new).
- The original `grn_network_edges.csv` and `grn_network_edges_pruned_top20.csv` were read but never modified by this phase's code (verified: `exclude_regulators`/`exclude_targets` tests explicitly assert no input mutation).
