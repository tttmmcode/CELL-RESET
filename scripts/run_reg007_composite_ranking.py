"""
CELL-RESET v8.0
================

REG-007: composite evidence-ranking score for the same 30 candidates
REG-004/REG-005 already fully evidenced -- see
results/reports/phase5_grn011_2026-10-12/reg007_methodology.md for the
full rationale, written and committed BEFORE this script was run.

Does NOT modify, re-run, or supersede REG-005's decision-rule result
(0/30 pass remains the Phase 6 gate's own finding). This produces a
SEPARATE, continuous ranking across the same evidence, for the "ranked
list of candidate regulators" deliverable, using fixed, equal (0.20
each) weights decided before this script was run:

  1. Tree-ensemble network centrality (GRN-004)
  2. Correlation-network centrality (GRN-012, orthogonal cross-check)
  3. DepMap essentiality strength (-log10(padj) if significant + right
     direction; 0 -- neutral, not a penalty -- otherwise)
  4. Seed-fit stability (GRN-008)
  5. Composition stability (GRN-011)

Dissociation-stress-gene membership (GRN-007) is reported as a
separate flag, not folded into the numeric score.

Usage: python scripts/run_reg007_composite_ranking.py
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from cellreset.constants import RESULTS_DIR

CANDIDATE_TABLE = RESULTS_DIR / "reports" / "phase5_grn011_2026-10-12" / "reg004_reg005_candidate_table.csv"
CORRELATION_RANKING = RESULTS_DIR / "reports" / "grn012_correlation_crosscheck_2026-11-22" / "grn012_correlation_tf_ranking.csv"
# REG-008 (2026-11-24) extended DepMap testing to all 30 candidates (REG-004's
# own table only ever covered ranks 1-15, REG-002's original scope) -- this
# table is the correct, complete DepMap source for all 30 and takes
# precedence over CANDIDATE_TABLE's depmap_* columns for ranks 16-30.
DEPMAP_FULL30 = RESULTS_DIR / "reports" / "phase5_grn011_2026-10-12" / "reg008_depmap_full30_table.csv"
OUT_DIR = RESULTS_DIR / "reports" / "phase5_grn011_2026-10-12"


def depmap_status(row: pd.Series) -> str:
    if not row["depmap_available"]:
        return "not_tested"
    if row["depmap_significant"] and row["depmap_direction_favors_essentiality"]:
        return "significant_favors_essentiality"
    if row["depmap_significant"] and not row["depmap_direction_favors_essentiality"]:
        return "significant_wrong_direction"
    return "tested_not_significant"


def main() -> None:
    cand = pd.read_csv(CANDIDATE_TABLE)
    corr = pd.read_csv(CORRELATION_RANKING)
    depmap30 = pd.read_csv(DEPMAP_FULL30).set_index("candidate")

    # Overwrite depmap_* columns from the complete REG-008 30-candidate
    # source (same BH-FDR correction scope for every candidate; CANDIDATE_TABLE's
    # own depmap_* columns only ever covered ranks 1-15 and are superseded here).
    cand = cand.set_index("candidate")
    cand["depmap_available"] = depmap30["depmap_available"]
    cand["depmap_padj"] = depmap30["pvalue_fdr_adjusted"]
    cand["depmap_significant"] = depmap30["significant_after_fdr_correction"]
    cand["depmap_direction_favors_essentiality"] = depmap30["sclc_selectively_essential_direction"]
    cand = cand.reset_index()

    n = len(cand)
    merged = cand.merge(corr[["TF", "correlation_rank", "summed_abs_spearman_r"]], left_on="candidate", right_on="TF", how="left")

    # 1. Tree-ensemble centrality: rank 1 (best) -> 1.0, rank n (worst of this set) -> 0.0
    merged["score_tree_centrality"] = 1 - (merged["pruned_rank"] - 1) / (n - 1)

    # 2. Correlation centrality: normalized against the FULL ranked universe (1274 TFs), not just this 30,
    #    since the correlation method was run over all TFs, not just the top-30 -- a fairer scale.
    n_corr_universe = int(corr["correlation_rank"].max())
    merged["score_correlation_centrality"] = 1 - (merged["correlation_rank"] - 1) / (n_corr_universe - 1)
    missing_corr = merged["correlation_rank"].isna()
    if missing_corr.any():
        merged.loc[missing_corr, "score_correlation_centrality"] = np.nan  # a TF with zero variance in this scope -- disclosed, not silently zeroed

    # 3. DepMap essentiality strength
    merged["depmap_status"] = merged.apply(depmap_status, axis=1)
    merged["score_depmap"] = 0.0
    sig_mask = merged["depmap_status"] == "significant_favors_essentiality"
    merged.loc[sig_mask, "score_depmap"] = -np.log10(merged.loc[sig_mask, "depmap_padj"].clip(lower=1e-300))
    # normalize within this set's own observed range so no single axis dominates purely from scale
    if sig_mask.any():
        max_val = merged.loc[sig_mask, "score_depmap"].max()
        merged.loc[sig_mask, "score_depmap"] = merged.loc[sig_mask, "score_depmap"] / max_val

    # 4. Seed-fit stability: smaller |delta| -> closer to 1. Scale by this set's own observed max |delta| (avoids an arbitrary fixed denominator).
    max_seed_delta = merged["seed_stability_delta"].abs().max()
    merged["score_seed_stability"] = 1 - (merged["seed_stability_delta"].abs() / max_seed_delta if max_seed_delta > 0 else 0)

    # 5. Composition stability: smaller |delta| -> closer to 1. Same self-scaled approach.
    max_comp_delta = merged["composition_sensitivity_delta"].abs().max()
    merged["score_composition_stability"] = 1 - (merged["composition_sensitivity_delta"].abs() / max_comp_delta)

    score_cols = ["score_tree_centrality", "score_correlation_centrality", "score_depmap", "score_seed_stability", "score_composition_stability"]
    # Equal weights (0.20 each), fixed in reg007_methodology.md before this script ran.
    # A candidate missing the correlation score (zero-variance TF in this scope) is scored on the
    # remaining 4 axes, reweighted to still sum to 1 -- disclosed via `correlation_score_available`, not silently dropped.
    merged["correlation_score_available"] = merged["score_correlation_centrality"].notna()
    weights = pd.Series({c: 0.20 for c in score_cols})

    def composite(row: pd.Series) -> float:
        avail = {c: row[c] for c in score_cols if pd.notna(row[c])}
        w = weights[list(avail.keys())]
        w = w / w.sum()
        return float(sum(avail[c] * w[c] for c in avail))

    merged["composite_score"] = merged.apply(composite, axis=1)
    merged = merged.sort_values("composite_score", ascending=False).reset_index(drop=True)
    merged["composite_rank"] = merged.index + 1

    out_cols = [
        "composite_rank", "candidate", "composite_score",
        "pruned_rank", "correlation_rank", "correlation_score_available",
        "depmap_status", "depmap_padj",
        "seed_stability_delta", "composition_sensitivity_delta", "composition_sensitivity_material_change",
        "is_dissociation_stress_gene", "depth_or_complexity_flagged",
        "reg005_status", "failing_or_unavailable_clauses",
    ]
    out = merged[out_cols]
    out.to_csv(OUT_DIR / "reg007_composite_ranked_candidates.csv", index=False)

    summary = {
        "method": "REG-007 composite evidence-ranking score (continuous, NOT a replacement for REG-005's binary decision rule)",
        "weights": {c: 0.20 for c in score_cols},
        "n_candidates_ranked": int(len(out)),
        "n_candidates_with_correlation_score": int(merged["correlation_score_available"].sum()),
        "reg005_official_result_unchanged": "0/30 candidates pass all 5 REG-005 clauses -- this ranking does not alter that finding",
        "top_5": out.head(5).to_dict("records"),
    }
    with open(OUT_DIR / "reg007_composite_ranking_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, default=str)

    print(out.to_string(index=False))
    print()
    print(json.dumps(summary["top_5"], indent=2, default=str))


if __name__ == "__main__":
    main()
