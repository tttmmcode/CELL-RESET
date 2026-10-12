"""
CELL-RESET v8.0
================

grn011_confounders.py

GRN-011: confounder characterization for the pruned-network candidate
ranking, covering the three axes that do NOT reduce to the already
-implemented gene-set exclusion mechanism (`confounder_analysis.py`,
reused directly -- not duplicated here -- for GRN-011's cell-cycle
target-exclusion test, the one axis that DOES fit that mechanism):

  - sequencing depth / library complexity (regulator_depth_correlation)
  - dataset_name composition / dominance (dataset_composition)
  - cell_line / source_hint composition vs. the malignant cell pool
    (categorical_composition_chisquare)

See `results/reports/phase5_grn011_2026-10-12/grn011_analysis_plan.md`
for why each axis is designed this way, and what is characterization
-only versus a genuine (contingent) model refit.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import chisquare, spearmanr


def regulator_depth_correlation(
    regulator_expression: pd.DataFrame,
    covariates: dict[str, np.ndarray],
    threshold: float = 0.3,
) -> dict[str, Any]:
    """
    `regulator_expression`: cells x regulators matrix (columns = gene
    names; already library-size-normalized log1p expression -- see
    `gene_panel.py`. This function does not normalize anything itself,
    it only correlates what it is given).

    `covariates`: name -> per-cell array, same cell order/length as
    `regulator_expression`'s rows (e.g. {"total_counts": ..., "complexity": ...}).

    Returns, per regulator x covariate, the Spearman rho and whether
    |rho| >= threshold ("residually depth-associated" -- the threshold
    is fixed in advance in grn011_analysis_plan.md, not tuned here).
    Raises ValueError on a covariate length mismatch rather than
    silently truncating or broadcasting.
    """

    n_cells = regulator_expression.shape[0]
    if n_cells == 0:
        raise ValueError("regulator_expression must not be empty.")
    for name, values in covariates.items():
        if len(values) != n_cells:
            raise ValueError(f"covariate '{name}' has length {len(values)}, expected {n_cells}")

    results: dict[str, Any] = {}
    for gene in regulator_expression.columns:
        gene_expr = regulator_expression[gene].to_numpy()
        per_covariate = {}
        for cov_name, cov_values in covariates.items():
            corr = spearmanr(gene_expr, cov_values).correlation
            rho = float(corr) if not np.isnan(corr) else None
            per_covariate[cov_name] = {
                "spearman_rho": rho,
                "residually_depth_associated": bool(rho is not None and abs(rho) >= threshold),
            }
        results[gene] = per_covariate

    flagged = sorted(
        gene for gene, covs in results.items() if any(c["residually_depth_associated"] for c in covs.values())
    )

    return {
        "threshold_abs_rho": threshold,
        "n_cells": n_cells,
        "n_regulators_tested": len(results),
        "per_regulator": results,
        "flagged_regulators": flagged,
    }


def dataset_composition(dataset_names: pd.Series, dominance_threshold: float = 0.25) -> dict[str, Any]:
    """
    Per-`dataset_name` cell counts/shares within a GRN cell scope.

    `dominance_threshold` (fixed in advance, a stated judgment call):
    a single dataset contributing more than this share of scope cells
    is flagged "composition-dominant" -- a descriptive flag about the
    scope's composition, not evidence of a defect in the sampling
    design (see cell_scope.py's stratification, which does not target
    dataset-level proportionality).
    """

    if len(dataset_names) == 0:
        raise ValueError("dataset_names must not be empty.")

    counts = dataset_names.astype(str).value_counts()
    n_total = int(counts.sum())
    shares = (counts / n_total).to_dict()

    top_dataset = counts.index[0]
    top_share = float(shares[top_dataset])

    return {
        "n_total_cells": n_total,
        "n_distinct_datasets": int(counts.size),
        "counts_per_dataset": {k: int(v) for k, v in counts.items()},
        "shares_per_dataset": {k: float(v) for k, v in shares.items()},
        "dominance_threshold": dominance_threshold,
        "most_dominant_dataset": str(top_dataset),
        "most_dominant_dataset_share": top_share,
        "is_composition_dominant": bool(top_share > dominance_threshold),
    }


def categorical_composition_chisquare(
    scope_calls: pd.Series, pool_counts: dict[str, int], categories: tuple[str, ...] | None = None,
) -> dict[str, Any]:
    """
    Chi-square goodness-of-fit: does the scope's categorical
    composition (e.g. `cell_line` or `source_hint`) match the pool it
    was drawn from? `pool_counts` is treated as the expected/reference
    distribution.

    Mirrors `depmap_subtype_check.compare_subtype_distributions`'s
    chi-square logic, implemented separately here (not imported under
    a REG-003-specific name) because GRN-011 compares a sample scope
    against the SAME-source pool it was drawn from, not two
    independent cohorts -- a different comparison, even though the
    statistic is identical.

    Raises ValueError for an empty `scope_calls`, an empty
    `pool_counts`, or zero overlapping categories.
    """

    if len(scope_calls) == 0:
        raise ValueError("scope_calls must not be empty.")
    if not pool_counts:
        raise ValueError("pool_counts must not be empty.")

    categories = categories or tuple(sorted(pool_counts))
    scope_counts_all = scope_calls.astype(str).value_counts().to_dict()

    common = [c for c in categories if c in pool_counts]
    if not common:
        raise ValueError(f"None of {categories} present in pool_counts.")

    scope_observed = np.array([scope_counts_all.get(c, 0) for c in common], dtype=float)
    pool_reference = np.array([pool_counts.get(c, 0) for c in common], dtype=float)

    n_scope = int(scope_observed.sum())
    n_pool = int(pool_reference.sum())

    result: dict[str, Any] = {
        "categories_compared": common,
        "scope_observed_counts": {c: int(v) for c, v in zip(common, scope_observed)},
        "pool_reference_counts": {c: int(v) for c, v in zip(common, pool_reference)},
        "n_scope_cells_in_compared_categories": n_scope,
        "n_pool_cells_in_compared_categories": n_pool,
    }

    if n_scope == 0 or n_pool == 0:
        result["chi2_statistic"] = None
        result["chi2_pvalue"] = None
        result["warning"] = "Zero observations in compared categories on one side -- chi-square test not computable."
        return result

    expected = pool_reference / n_pool * n_scope
    chi2, pvalue = chisquare(scope_observed, f_exp=expected)
    result["chi2_statistic"] = float(chi2)
    result["chi2_pvalue"] = float(pvalue)
    return result


__all__ = ["regulator_depth_correlation", "dataset_composition", "categorical_composition_chisquare"]
