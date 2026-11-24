"""
CELL-RESET v8.0
================

REG-008: extends DepMap CRISPR-essentiality validation from the
original top-15 candidates (REG-002's scope, scripts/run_grn_candidate_
analysis.py line 68: `candidates[:15]`) to the full top-30 pruned
-network candidate list used throughout REG-004/REG-005/REG-007.

This resolves two already-disclosed limitations directly:
  - "DepMap evidence covers only 15 of the 30 top candidates ... never
    defaulted to a pass or fail" -- now covers all 30.
  - "Multiple-testing correction (BH-FDR) was applied across exactly
    the 15 candidates REG-002 tested together -- has not been re-
    derived for any future, larger candidate set" -- re-derived here,
    correctly, across all 30 together in one BH-FDR pass (not 15+15
    bolted together, which would be an invalid multiple-testing
    correction).

No new data is downloaded -- DepMap's CRISPRGeneEffect.csv is already
in data/processed/reference/. This is a pure statistical-test
extension (no model fitting), safe to run with no special resource
precautions.

Usage: python scripts/run_reg008_depmap_full30.py
"""

from __future__ import annotations

import json

import pandas as pd

from cellreset.constants import RESULTS_DIR
from cellreset.grn.depmap_validation import validate_candidates_against_depmap

CANDIDATE_TABLE = RESULTS_DIR / "reports" / "phase5_grn011_2026-10-12" / "reg004_reg005_candidate_table.csv"
OUT_DIR = RESULTS_DIR / "reports" / "phase5_grn011_2026-10-12"


def main() -> None:
    cand = pd.read_csv(CANDIDATE_TABLE).sort_values("pruned_rank")
    all_30 = cand["candidate"].tolist()
    previously_tested = cand[cand["depmap_available"]]["candidate"].tolist()
    newly_tested = cand[~cand["depmap_available"]]["candidate"].tolist()
    print(f"Previously tested (REG-002, top 15): {previously_tested}")
    print(f"Newly tested this run (ranks 16-30): {newly_tested}")

    result = validate_candidates_against_depmap(all_30)

    with open(OUT_DIR / "reg008_depmap_full30_validation.json", "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2, default=str)

    per_gene = result["per_gene"]
    rows = []
    for gene in all_30:
        g = per_gene.get(gene, {})
        rows.append({
            "candidate": gene,
            "pruned_rank": int(cand[cand["candidate"] == gene]["pruned_rank"].iloc[0]),
            "previously_tested_in_REG-002": gene in previously_tested,
            "depmap_available": bool(g),
            "pvalue_fdr_adjusted": g.get("pvalue_fdr_adjusted"),
            "significant_after_fdr_correction": g.get("significant_after_fdr_correction"),
            "sclc_selectively_essential_direction": g.get("sclc_selectively_essential_direction"),
        })
    table = pd.DataFrame(rows)
    table.to_csv(OUT_DIR / "reg008_depmap_full30_table.csv", index=False)

    print(table.to_string(index=False))
    print()
    print(f"n_candidates_with_crispr_data: {result['n_candidates_with_crispr_data']}/30")
    n_sig = sum(1 for r in rows if r["significant_after_fdr_correction"])
    print(f"n_significant_after_fdr (all 30 together): {n_sig}")
    n_sig_new = sum(1 for r in rows if not r["previously_tested_in_REG-002"] and r["significant_after_fdr_correction"])
    print(f"n_significant among the 15 newly-tested (ranks 16-30): {n_sig_new}")

    # Check whether the original 15's significance calls changed under the larger correction
    changed = []
    for gene in previously_tested:
        new_sig = per_gene.get(gene, {}).get("significant_after_fdr_correction")
        row = cand[cand["candidate"] == gene].iloc[0]
        old_sig = bool(row["depmap_significant"])
        if new_sig != old_sig:
            changed.append((gene, old_sig, new_sig))
    print(f"Original top-15 significance calls that changed under the 30-candidate correction: {changed}")


if __name__ == "__main__":
    main()
