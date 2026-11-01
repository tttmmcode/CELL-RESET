"""
CELL-RESET v8.0
================

depmap_subtype_check.py

REG-003: cross-references the DepMap SCLC cell lines' molecular
subtype distribution against the PDX cohort's own subtype distribution
-- the representativeness question raised in `scientific_risk_register
.md`'s R15: "DepMap validation could be testing a different population
than the one scored in Phase 3."

A documented conflict in REG-003's literal acceptance criteria
----------------------------------------------------------------
The registry's acceptance criteria calls for "DepMap line subtype
labels (SCLC-A/N/P/Y if available)". Verified directly against
`sample_info.csv`: DepMap's own `lineage_sub_subtype` and
`lineage_molecular_subtype` columns are NaN for all 77 of its SCLC
lines (not just the 26 with CRISPR data) -- DepMap does not supply
this label at all in the data this project ingested. The criteria's
own "(if available)" hedge anticipated this possibility.

Resolution implemented here (not a silent redefinition): since DepMap
doesn't supply the label, this module DERIVES an analogous one, using
the SAME marker panels this project already trusts for the PDX cohort
(`cellreset.annotation.types.SCLC_SUBTYPE_MARKERS`), applied to each
DepMap line's own CCLE bulk expression. The implementation is
necessarily different from the PDX cohort's per-CELL `score_genes`-
based call (`cellreset/annotation/subtype.py`) -- `score_genes` assumes
a single-cell background-gene-binning design with many cells per
sample, which does not apply to one bulk expression vector per cell
line. Here, each marker panel's genes are z-scored ACROSS THE LINE
COHORT (not within one sample), then averaged per panel, then the
highest-scoring panel is called as that line's dominant subtype. This
is a standard, simple, bulk-appropriate analogue -- documented as an
analogue, not claimed to be methodologically identical to the PDX
cohort's per-cell call.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import chisquare

from .exceptions import DepMapSubtypeCheckError

# Cochran's rule: the chi-square asymptotic approximation is considered
# unreliable when any expected cell count falls below this threshold
# (the standard convention; see Cochran 1954, Biometrics). Below this,
# `exact_multinomial_gof_pvalue` should be used instead of/alongside
# `compare_subtype_distributions`'s `chi2_pvalue`.
MIN_RELIABLE_EXPECTED_COUNT = 5.0


def score_cell_line_subtypes(
    ccle_expression: pd.DataFrame, marker_panels: dict[str, tuple[str, ...]], id_column: str = "DepMap_ID",
) -> pd.DataFrame:
    """
    `ccle_expression` must have `id_column` plus one column per marker
    gene (any naming -- gene symbols are matched via a case-sensitive
    exact match against columns already stripped of any "(entrez_id)"
    suffix, i.e. callers should pass already-cleaned column names).

    Returns one row per cell line: a `score_<SUBTYPE>` column per
    panel (mean z-score across that panel's genes present in the
    data), plus `dominant_subtype` (the panel with the highest score;
    ties broken by panel-name alphabetical order for determinism) and
    `n_panels_with_no_data` (panels for which zero marker genes were
    found, scored as NaN, never allowed to "win" the argmax).

    Raises `DepMapSubtypeCheckError` for missing `id_column` or an
    empty `marker_panels`. Does not mutate `ccle_expression`.
    """

    if id_column not in ccle_expression.columns:
        raise DepMapSubtypeCheckError(f"'{id_column}' not found in ccle_expression.")
    if not marker_panels:
        raise DepMapSubtypeCheckError("marker_panels must not be empty.")

    expr = ccle_expression.set_index(id_column)
    scores = pd.DataFrame(index=expr.index)

    for subtype, genes in marker_panels.items():
        available = [g for g in genes if g in expr.columns]
        if not available:
            scores[f"score_{subtype}"] = np.nan
            continue
        panel_expr = expr[available]
        # z-score across the cell-line cohort (axis=0), per gene, then average across the panel's genes.
        z = (panel_expr - panel_expr.mean(axis=0)) / panel_expr.std(axis=0, ddof=0).replace(0, np.nan)
        scores[f"score_{subtype}"] = z.mean(axis=1)

    score_cols = [f"score_{s}" for s in sorted(marker_panels)]
    scores["n_panels_with_no_data"] = scores[score_cols].isna().sum(axis=1).astype(int)
    valid_mask = scores[score_cols].notna().any(axis=1)

    def _argmax_row(row: pd.Series) -> Any:
        if row.isna().all():
            return "no_data"
        # Alphabetical tie-break: sort by (-value, subtype_name), take first.
        ranked = sorted(((v, name) for name, v in row.items() if pd.notna(v)), key=lambda t: (-t[0], t[1]))
        return ranked[0][1].removeprefix("score_")

    scores["dominant_subtype"] = scores[score_cols].apply(_argmax_row, axis=1)
    scores.loc[~valid_mask, "dominant_subtype"] = "no_data"

    return scores.reset_index()


def compare_subtype_distributions(
    depmap_calls: pd.Series, pdx_counts: dict[str, int], categories: tuple[str, ...] | None = None,
) -> dict[str, Any]:
    """
    Chi-square goodness-of-fit comparison of the DepMap lines' called
    subtype distribution against the PDX cohort's own subtype
    distribution (treated as the reference/expected proportions).

    `categories` restricts the comparison to a fixed, explicit set of
    labels present in BOTH distributions (default: the 4 clean
    single-subtype calls, SCLC-A/N/P/Y) -- hybrid/ambiguous/no-data
    labels are excluded from the statistical test, and the exact
    number excluded from each side is reported, not silently dropped.

    Raises `DepMapSubtypeCheckError` for an empty `depmap_calls`, an
    empty `pdx_counts`, or zero overlapping categories.
    """

    if len(depmap_calls) == 0:
        raise DepMapSubtypeCheckError("depmap_calls must not be empty.")
    if not pdx_counts:
        raise DepMapSubtypeCheckError("pdx_counts must not be empty.")

    categories = categories or ("SCLC-A", "SCLC-N", "SCLC-P", "SCLC-Y")
    depmap_counts_all = depmap_calls.value_counts().to_dict()

    common = [c for c in categories if c in pdx_counts]
    if not common:
        raise DepMapSubtypeCheckError(f"None of {categories} present in pdx_counts.")

    depmap_observed = np.array([depmap_counts_all.get(c, 0) for c in common], dtype=float)
    pdx_reference = np.array([pdx_counts.get(c, 0) for c in common], dtype=float)

    n_depmap_in_categories = int(depmap_observed.sum())
    n_depmap_excluded = int(len(depmap_calls) - n_depmap_in_categories)
    n_pdx_in_categories = int(pdx_reference.sum())
    n_pdx_excluded = int(sum(pdx_counts.values()) - n_pdx_in_categories)

    result: dict[str, Any] = {
        "categories_compared": common,
        "depmap_observed_counts": {c: int(v) for c, v in zip(common, depmap_observed)},
        "depmap_observed_proportions": {c: float(v / n_depmap_in_categories) if n_depmap_in_categories else None for c, v in zip(common, depmap_observed)},
        "pdx_reference_counts": {c: int(v) for c, v in zip(common, pdx_reference)},
        "pdx_reference_proportions": {c: float(v / n_pdx_in_categories) if n_pdx_in_categories else None for c, v in zip(common, pdx_reference)},
        "n_depmap_lines_in_compared_categories": n_depmap_in_categories,
        "n_depmap_lines_excluded_other_label": n_depmap_excluded,
        "n_pdx_cells_in_compared_categories": n_pdx_in_categories,
        "n_pdx_cells_excluded_other_label": n_pdx_excluded,
    }

    if n_depmap_in_categories == 0 or n_pdx_in_categories == 0:
        result["chi2_statistic"] = None
        result["chi2_pvalue"] = None
        result["warning"] = "Zero observations in compared categories on one side -- chi-square test not computable."
        return result

    expected = pdx_reference / n_pdx_in_categories * n_depmap_in_categories
    chi2, pvalue = chisquare(depmap_observed, f_exp=expected)
    result["chi2_statistic"] = float(chi2)
    result["chi2_pvalue"] = float(pvalue)
    result["expected_counts"] = {c: float(v) for c, v in zip(common, expected)}
    result["min_expected_count"] = float(expected.min())
    result["chi2_approximation_reliable"] = bool(expected.min() >= MIN_RELIABLE_EXPECTED_COUNT)
    if not result["chi2_approximation_reliable"]:
        result["reliability_warning"] = (
            f"Minimum expected cell count ({expected.min():.2f}) is below the standard "
            f"Cochran's-rule threshold ({MIN_RELIABLE_EXPECTED_COUNT}) -- the chi-square "
            "asymptotic p-value above may not be accurate. Use exact_multinomial_gof_pvalue "
            "for a simulation-based exact p-value instead of/alongside chi2_pvalue."
        )
    return result


def exact_multinomial_gof_pvalue(
    observed_counts: dict[str, int],
    reference_proportions: dict[str, float],
    n_simulations: int = 100_000,
    random_state: int = 0,
) -> dict[str, Any]:
    """
    Monte Carlo exact multinomial goodness-of-fit p-value -- for use
    when `compare_subtype_distributions`'s chi-square approximation is
    flagged unreliable (`chi2_approximation_reliable=False`, i.e. a
    small sample spread across categories with a skewed reference
    distribution, as happens for the 26-line DepMap CRISPR subset
    compared against the PDX cohort's SCLC-A-dominated proportions).

    Simulates `n_simulations` draws of size `sum(observed_counts)`
    from the multinomial distribution implied by
    `reference_proportions` (restricted + renormalized to the same
    category set as `observed_counts`), computes each draw's Pearson
    chi-square statistic against the same expected counts used by
    `compare_subtype_distributions`, and returns the fraction of
    simulated statistics >= the actually-observed statistic -- the
    exact (up to simulation error) one-sided GOF p-value, with no
    reliance on the chi-square distribution's asymptotic validity.

    Raises `DepMapSubtypeCheckError` for empty inputs or a category
    mismatch between the two dicts.
    """

    if not observed_counts:
        raise DepMapSubtypeCheckError("observed_counts must not be empty.")
    if not reference_proportions:
        raise DepMapSubtypeCheckError("reference_proportions must not be empty.")
    if set(observed_counts) != set(reference_proportions):
        raise DepMapSubtypeCheckError(
            f"Category mismatch: observed_counts has {sorted(observed_counts)}, "
            f"reference_proportions has {sorted(reference_proportions)}."
        )

    categories = sorted(observed_counts)
    observed = np.array([observed_counts[c] for c in categories], dtype=float)
    n = int(observed.sum())
    if n == 0:
        raise DepMapSubtypeCheckError("observed_counts sum to zero.")

    raw_probs = np.array([reference_proportions[c] for c in categories], dtype=float)
    if raw_probs.sum() <= 0:
        raise DepMapSubtypeCheckError("reference_proportions must sum to a positive value.")
    probs = raw_probs / raw_probs.sum()  # renormalize to the compared category set

    expected = probs * n
    observed_chi2 = float(np.sum((observed - expected) ** 2 / expected))

    rng = np.random.default_rng(random_state)
    simulated_draws = rng.multinomial(n, probs, size=n_simulations)
    simulated_chi2 = np.sum((simulated_draws - expected) ** 2 / expected, axis=1)

    exact_pvalue = float(np.mean(simulated_chi2 >= observed_chi2))

    return {
        "categories": categories,
        "observed_counts": {c: int(v) for c, v in zip(categories, observed)},
        "expected_counts": {c: float(v) for c, v in zip(categories, expected)},
        "observed_chi2_statistic": observed_chi2,
        "n_simulations": n_simulations,
        "random_state": random_state,
        "exact_pvalue": exact_pvalue,
    }


__all__ = [
    "DepMapSubtypeCheckError", "score_cell_line_subtypes", "compare_subtype_distributions",
    "exact_multinomial_gof_pvalue", "MIN_RELIABLE_EXPECTED_COUNT",
]
