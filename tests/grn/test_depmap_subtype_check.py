import numpy as np
import pandas as pd
import pytest

from cellreset.grn.depmap_subtype_check import (
    DepMapSubtypeCheckError, compare_subtype_distributions, exact_multinomial_gof_pvalue, score_cell_line_subtypes,
)

_PANELS = {"SCLC-A": ("ASCL1", "DLL3"), "SCLC-N": ("NEUROD1",)}


def test_score_cell_line_subtypes_calls_correct_dominant_subtype():
    # 4 lines: two clearly high on the SCLC-A panel, two clearly high on SCLC-N.
    df = pd.DataFrame({
        "DepMap_ID": ["L1", "L2", "L3", "L4"],
        "ASCL1": [10.0, 9.0, 0.1, 0.2],
        "DLL3": [8.0, 7.0, 0.1, 0.3],
        "NEUROD1": [0.1, 0.2, 9.0, 10.0],
    })

    result = score_cell_line_subtypes(df, _PANELS)

    assert list(result.loc[result["DepMap_ID"].isin(["L1", "L2"]), "dominant_subtype"]) == ["SCLC-A", "SCLC-A"]
    assert list(result.loc[result["DepMap_ID"].isin(["L3", "L4"]), "dominant_subtype"]) == ["SCLC-N", "SCLC-N"]


def test_score_cell_line_subtypes_handles_missing_marker_genes():
    df = pd.DataFrame({"DepMap_ID": ["L1", "L2"], "ASCL1": [5.0, 1.0]})  # DLL3, NEUROD1 absent entirely

    result = score_cell_line_subtypes(df, _PANELS)

    assert "score_SCLC-N" in result.columns
    assert result["score_SCLC-N"].isna().all()
    # SCLC-N panel has zero available genes -- must never win the argmax.
    assert (result["dominant_subtype"] != "SCLC-N").all()


def test_score_cell_line_subtypes_marks_no_data_when_all_panels_missing():
    df = pd.DataFrame({"DepMap_ID": ["L1"], "UNRELATED_GENE": [5.0]})

    result = score_cell_line_subtypes(df, _PANELS)

    assert result["dominant_subtype"].iloc[0] == "no_data"
    # Both panels (SCLC-A, SCLC-N) have zero available marker genes for this input.
    assert result["n_panels_with_no_data"].iloc[0] == 2


def test_score_cell_line_subtypes_reports_n_panels_with_no_data_per_row():
    # DLL3/NEUROD1 absent entirely -> SCLC-N has zero available genes for every row.
    df = pd.DataFrame({"DepMap_ID": ["L1", "L2"], "ASCL1": [5.0, 1.0]})

    result = score_cell_line_subtypes(df, _PANELS)

    assert "n_panels_with_no_data" in result.columns
    assert list(result["n_panels_with_no_data"]) == [1, 1]


def test_score_cell_line_subtypes_rejects_missing_id_column():
    df = pd.DataFrame({"ASCL1": [1.0]})

    with pytest.raises(DepMapSubtypeCheckError):
        score_cell_line_subtypes(df, _PANELS)


def test_score_cell_line_subtypes_rejects_empty_marker_panels():
    df = pd.DataFrame({"DepMap_ID": ["L1"], "ASCL1": [1.0]})

    with pytest.raises(DepMapSubtypeCheckError):
        score_cell_line_subtypes(df, {})


def test_score_cell_line_subtypes_does_not_mutate_input():
    df = pd.DataFrame({"DepMap_ID": ["L1", "L2"], "ASCL1": [5.0, 1.0], "DLL3": [4.0, 1.0], "NEUROD1": [0.1, 9.0]})
    original = df.copy()

    score_cell_line_subtypes(df, _PANELS)

    pd.testing.assert_frame_equal(df, original)


def test_score_cell_line_subtypes_is_reproducible():
    df = pd.DataFrame({"DepMap_ID": ["L1", "L2"], "ASCL1": [5.0, 1.0], "DLL3": [4.0, 1.0], "NEUROD1": [0.1, 9.0]})

    r1 = score_cell_line_subtypes(df, _PANELS)
    r2 = score_cell_line_subtypes(df, _PANELS)

    pd.testing.assert_frame_equal(r1, r2)


def test_compare_subtype_distributions_computes_chi2_and_reports_excluded_counts():
    depmap_calls = pd.Series(["SCLC-A"] * 10 + ["SCLC-N"] * 5 + ["no_data"] * 2)
    pdx_counts = {"SCLC-A": 1000, "SCLC-N": 1000, "ambiguous_non_NE": 500}

    result = compare_subtype_distributions(depmap_calls, pdx_counts)

    assert result["categories_compared"] == ["SCLC-A", "SCLC-N"]
    assert result["n_depmap_lines_in_compared_categories"] == 15
    assert result["n_depmap_lines_excluded_other_label"] == 2
    assert result["n_pdx_cells_in_compared_categories"] == 2000
    assert result["n_pdx_cells_excluded_other_label"] == 500
    assert result["chi2_pvalue"] is not None


def test_compare_subtype_distributions_perfect_match_gives_high_pvalue():
    depmap_calls = pd.Series(["SCLC-A"] * 50 + ["SCLC-N"] * 50)
    pdx_counts = {"SCLC-A": 5000, "SCLC-N": 5000}

    result = compare_subtype_distributions(depmap_calls, pdx_counts)

    assert result["chi2_pvalue"] > 0.9


def test_compare_subtype_distributions_rejects_empty_inputs():
    with pytest.raises(DepMapSubtypeCheckError):
        compare_subtype_distributions(pd.Series([], dtype=object), {"SCLC-A": 1})
    with pytest.raises(DepMapSubtypeCheckError):
        compare_subtype_distributions(pd.Series(["SCLC-A"]), {})


def test_compare_subtype_distributions_rejects_no_overlapping_categories():
    depmap_calls = pd.Series(["SCLC-A"])

    with pytest.raises(DepMapSubtypeCheckError):
        compare_subtype_distributions(depmap_calls, {"ambiguous_non_NE": 10}, categories=("SCLC-A",))


def test_compare_subtype_distributions_handles_zero_in_compared_categories():
    depmap_calls = pd.Series(["no_data"] * 5)
    pdx_counts = {"SCLC-A": 1000}

    result = compare_subtype_distributions(depmap_calls, pdx_counts, categories=("SCLC-A",))

    assert result["chi2_pvalue"] is None
    assert "warning" in result


def test_compare_subtype_distributions_flags_unreliable_approximation_for_small_skewed_sample():
    # Mirrors REG-003's real 26-line-vs-PDX-cohort shape: a small sample (n=23)
    # compared against a reference distribution dominated by one category --
    # 3/4 expected cell counts fall below the Cochran's-rule threshold of 5.
    depmap_calls = pd.Series(["SCLC-A"] * 8 + ["SCLC-N"] * 8 + ["SCLC-P"] * 3 + ["SCLC-Y"] * 4)
    pdx_counts = {"SCLC-A": 33960, "SCLC-N": 6713, "SCLC-P": 6078, "SCLC-Y": 5587}

    result = compare_subtype_distributions(depmap_calls, pdx_counts)

    assert result["chi2_approximation_reliable"] is False
    assert result["min_expected_count"] < 5.0
    assert "reliability_warning" in result


def test_compare_subtype_distributions_does_not_flag_large_well_spread_sample():
    depmap_calls = pd.Series(["SCLC-A"] * 50 + ["SCLC-N"] * 50)
    pdx_counts = {"SCLC-A": 500, "SCLC-N": 500}

    result = compare_subtype_distributions(depmap_calls, pdx_counts)

    assert result["chi2_approximation_reliable"] is True
    assert "reliability_warning" not in result


# --- exact_multinomial_gof_pvalue ---

def test_exact_multinomial_gof_pvalue_matches_chi2_direction_for_a_clear_mismatch():
    # A sample that is obviously skewed away from the reference should get a small p-value.
    observed = {"A": 0, "B": 0, "C": 20}
    reference = {"A": 0.34, "B": 0.33, "C": 0.33}

    result = exact_multinomial_gof_pvalue(observed, reference, n_simulations=20_000, random_state=0)

    assert result["exact_pvalue"] < 0.01
    assert result["observed_chi2_statistic"] > 0


def test_exact_multinomial_gof_pvalue_gives_large_pvalue_for_a_perfect_match():
    observed = {"A": 250, "B": 250}
    reference = {"A": 0.5, "B": 0.5}

    result = exact_multinomial_gof_pvalue(observed, reference, n_simulations=20_000, random_state=0)

    assert result["exact_pvalue"] > 0.5


def test_exact_multinomial_gof_pvalue_is_deterministic_for_a_fixed_random_state():
    observed = {"A": 8, "B": 8, "C": 3, "D": 4}
    reference = {"A": 0.65, "B": 0.13, "C": 0.12, "D": 0.10}

    r1 = exact_multinomial_gof_pvalue(observed, reference, n_simulations=5_000, random_state=42)
    r2 = exact_multinomial_gof_pvalue(observed, reference, n_simulations=5_000, random_state=42)

    assert r1["exact_pvalue"] == r2["exact_pvalue"]


def test_exact_multinomial_gof_pvalue_rejects_category_mismatch():
    with pytest.raises(DepMapSubtypeCheckError, match="mismatch"):
        exact_multinomial_gof_pvalue({"A": 5}, {"B": 1.0})


def test_exact_multinomial_gof_pvalue_rejects_empty_inputs():
    with pytest.raises(DepMapSubtypeCheckError):
        exact_multinomial_gof_pvalue({}, {"A": 1.0})
    with pytest.raises(DepMapSubtypeCheckError):
        exact_multinomial_gof_pvalue({"A": 5}, {})


def test_exact_multinomial_gof_pvalue_renormalizes_unnormalized_reference_proportions():
    # reference given as raw counts (not proportions) -- should be renormalized internally.
    observed = {"A": 50, "B": 50}
    reference = {"A": 1000.0, "B": 1000.0}  # sums to 2000, not 1 -- must be renormalized, not misread as probs

    result = exact_multinomial_gof_pvalue(observed, reference, n_simulations=5_000, random_state=0)

    assert result["expected_counts"]["A"] == pytest.approx(50.0)
    assert result["expected_counts"]["B"] == pytest.approx(50.0)
