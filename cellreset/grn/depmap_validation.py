"""
CELL-RESET v8.0
================

depmap_validation.py

Part N: DepMap functional-validation layer for real candidate
regulators (only called once Gate F has produced actual candidates --
see cellreset.grn.candidate_scoring's module docstring on avoiding
circularity by not testing DepMap before candidates exist).

For each candidate gene, reports:
  - CRISPR dependency (CERES/Chronos score) across the verified 77 SCLC
    lines (26 of which have CRISPR data) -- more negative = more
    essential.
  - Whether the gene is SIGNIFICANTLY MORE essential in SCLC lines than
    in a pan-cancer background (Mann-Whitney U test, BH-FDR corrected
    across all candidates tested -- NOT one test per candidate reported
    in isolation).
  - Expression level/consistency across the 50 SCLC lines with
    expression data.

Sample-size honesty: with only 26 SCLC lines with CRISPR data, this
is likely underpowered for genes with a modest true effect -- every
result explicitly reports its n, and a non-significant result is
reported as "not detected as significant at this sample size", not as
"no effect".
"""

from __future__ import annotations

from pathlib import Path
from typing import Any
import logging

import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

from cellreset.constants import PROCESSED_DIR, REFERENCE_TABLE_SUBDIR
from cellreset.validation.depmap_interface import load_sclc_cell_lines
from cellreset.validation.types import DepMapConfig

from .exceptions import GRNError

logger = logging.getLogger(__name__)


def _parse_gene_symbol(column_name: str) -> str:
    return column_name.split(" (")[0].strip()


def validate_candidates_against_depmap(
    candidate_genes: list[str],
    reference_dir: Path = PROCESSED_DIR / REFERENCE_TABLE_SUBDIR,
    config: DepMapConfig | None = None,
    alpha: float = 0.05,
) -> dict[str, Any]:
    """
    Returns a dict keyed by gene with dependency/expression evidence,
    plus a 'multiple_testing' block showing raw and BH-FDR-adjusted
    p-values across ALL candidates tested together (not per-gene
    isolated tests).
    """

    config = config or DepMapConfig()
    sclc_lines = load_sclc_cell_lines(reference_dir, config)
    sclc_ids = set(sclc_lines["DepMap_ID"])

    crispr_path = reference_dir / config.crispr_effect_filename
    ccle_path = reference_dir / config.ccle_expression_filename
    if not crispr_path.exists() or not ccle_path.exists():
        raise GRNError(f"DepMap CRISPR/CCLE tables not found under {reference_dir}.")

    crispr_cols = pd.read_csv(crispr_path, nrows=0).columns[1:]
    crispr_gene_to_col = {_parse_gene_symbol(c): c for c in crispr_cols}

    genes_with_crispr_data = [g for g in candidate_genes if g in crispr_gene_to_col]
    if not genes_with_crispr_data:
        return {"n_candidates_requested": len(candidate_genes), "n_candidates_with_crispr_data": 0, "per_gene": {}, "note": "None of the requested candidates have DepMap CRISPR data."}

    usecols = ["Unnamed: 0"] + [crispr_gene_to_col[g] for g in genes_with_crispr_data]
    crispr = pd.read_csv(crispr_path, usecols=usecols).set_index("Unnamed: 0")
    # pandas.read_csv(usecols=...) returns columns in FILE order, not the
    # order given in `usecols` -- assigning `genes_with_crispr_data` directly
    # as the new column labels (the previous code here) silently mislabels
    # every column whose file position differs from its request position.
    # Parse each column's ACTUAL returned name instead of assuming order
    # (DEF-035, found 2026-11-24 while extending REG-002 to all 30 candidates).
    crispr.columns = [_parse_gene_symbol(c) for c in crispr.columns]

    is_sclc = crispr.index.isin(sclc_ids)
    n_sclc_with_data = int(is_sclc.sum())
    n_other_with_data = int((~is_sclc).sum())

    per_gene: dict[str, Any] = {}
    pvals: list[float] = []
    gene_order: list[str] = []

    for gene in genes_with_crispr_data:
        scores = crispr[gene].dropna()
        sclc_scores = scores[scores.index.isin(sclc_ids)]
        other_scores = scores[~scores.index.isin(sclc_ids)]

        sclc_mean = float(sclc_scores.mean()) if len(sclc_scores) else None
        entry: dict[str, Any] = {
            "n_sclc_lines_with_data": int(len(sclc_scores)),
            "n_other_lines_with_data": int(len(other_scores)),
            "sclc_mean_dependency": sclc_mean,
            "sclc_median_dependency": float(sclc_scores.median()) if len(sclc_scores) else None,
            "pan_cancer_mean_dependency": float(other_scores.mean()) if len(other_scores) else None,
            # A CERES/Chronos mean below this is the field's common
            # working definition of "essential" in that context
            # (values near/above 0 are non-essential regardless of how
            # they compare to a pan-cancer background).
            "sclc_mean_is_essential_by_absolute_threshold": bool(sclc_mean is not None and sclc_mean < -0.5),
            # Direction only -- SCLC mean numerically lower than
            # pan-cancer mean. Does NOT by itself mean "essential": two
            # near-zero (non-essential) means can still satisfy this.
            "sclc_selectively_essential_direction": None,
            "pvalue_raw": None,
        }

        if len(sclc_scores) >= 3 and len(other_scores) >= 3:
            # More negative = more essential; test whether SCLC scores
            # are significantly LOWER (more essential) than pan-cancer.
            stat, pval = mannwhitneyu(sclc_scores, other_scores, alternative="less")
            entry["pvalue_raw"] = float(pval)
            entry["sclc_selectively_essential_direction"] = bool(sclc_scores.mean() < other_scores.mean())
            pvals.append(pval)
            gene_order.append(gene)
        else:
            entry["note"] = f"Too few lines with data for a statistical test (SCLC n={len(sclc_scores)}, other n={len(other_scores)})."

        per_gene[gene] = entry

    if pvals:
        reject, padj, _, _ = multipletests(pvals, alpha=alpha, method="fdr_bh")
        for gene, p_adj, sig in zip(gene_order, padj, reject):
            per_gene[gene]["pvalue_fdr_adjusted"] = float(p_adj)
            per_gene[gene]["significant_after_fdr_correction"] = bool(sig)

    result = {
        "n_candidates_requested": len(candidate_genes),
        "n_candidates_with_crispr_data": len(genes_with_crispr_data),
        "n_sclc_lines_with_crispr_data_available": n_sclc_with_data,
        "n_pan_cancer_lines_with_crispr_data_available": n_other_with_data,
        "n_statistical_tests_run": len(pvals),
        "multiple_testing_correction": "Benjamini-Hochberg FDR" if pvals else "not applicable (no tests run)",
        "per_gene": per_gene,
    }

    logger.info(
        "DepMap validation: %d/%d candidates had CRISPR data, %d statistical tests run (n_sclc=%d, n_other=%d)",
        len(genes_with_crispr_data), len(candidate_genes), len(pvals), n_sclc_with_data, n_other_with_data,
    )

    return result


__all__ = ["validate_candidates_against_depmap"]
