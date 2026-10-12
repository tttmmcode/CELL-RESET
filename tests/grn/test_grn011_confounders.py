import numpy as np
import pandas as pd
import pytest

from cellreset.grn.grn011_confounders import (
    categorical_composition_chisquare, dataset_composition, regulator_depth_correlation,
)


# --- regulator_depth_correlation ---

def test_regulator_depth_correlation_flags_perfectly_correlated_gene():
    n = 50
    depth = np.arange(n, dtype=float)
    expr = pd.DataFrame({"GENE_A": depth, "GENE_B": np.random.RandomState(0).permutation(n).astype(float)})

    result = regulator_depth_correlation(expr, {"total_counts": depth}, threshold=0.3)

    assert result["per_regulator"]["GENE_A"]["total_counts"]["spearman_rho"] == pytest.approx(1.0)
    assert result["per_regulator"]["GENE_A"]["total_counts"]["residually_depth_associated"] is True
    assert "GENE_A" in result["flagged_regulators"]


def test_regulator_depth_correlation_rejects_mismatched_covariate_length():
    expr = pd.DataFrame({"GENE_A": [1.0, 2.0, 3.0]})
    with pytest.raises(ValueError, match="length"):
        regulator_depth_correlation(expr, {"total_counts": np.array([1.0, 2.0])})


def test_regulator_depth_correlation_rejects_empty_expression():
    expr = pd.DataFrame({"GENE_A": []})
    with pytest.raises(ValueError, match="empty"):
        regulator_depth_correlation(expr, {"total_counts": np.array([])})


def test_regulator_depth_correlation_handles_constant_gene_without_crashing():
    expr = pd.DataFrame({"GENE_A": [1.0, 1.0, 1.0, 1.0]})
    result = regulator_depth_correlation(expr, {"total_counts": np.array([1.0, 2.0, 3.0, 4.0])})
    assert result["per_regulator"]["GENE_A"]["total_counts"]["spearman_rho"] is None
    assert result["per_regulator"]["GENE_A"]["total_counts"]["residually_depth_associated"] is False
    assert result["flagged_regulators"] == []


def test_regulator_depth_correlation_reports_multiple_covariates_independently():
    expr = pd.DataFrame({"GENE_A": [1.0, 2.0, 3.0, 4.0]})
    covariates = {"total_counts": np.array([4.0, 3.0, 2.0, 1.0]), "complexity": np.array([1.0, 2.0, 3.0, 4.0])}
    result = regulator_depth_correlation(expr, covariates, threshold=0.5)
    assert result["per_regulator"]["GENE_A"]["total_counts"]["spearman_rho"] == pytest.approx(-1.0)
    assert result["per_regulator"]["GENE_A"]["complexity"]["spearman_rho"] == pytest.approx(1.0)


# --- dataset_composition ---

def test_dataset_composition_flags_dominant_dataset_above_threshold():
    datasets = pd.Series(["A"] * 30 + ["B"] * 10 + ["C"] * 10)
    result = dataset_composition(datasets, dominance_threshold=0.25)
    assert result["most_dominant_dataset"] == "A"
    assert result["most_dominant_dataset_share"] == pytest.approx(0.6)
    assert result["is_composition_dominant"] is True
    assert result["n_distinct_datasets"] == 3


def test_dataset_composition_does_not_flag_evenly_split_datasets():
    datasets = pd.Series(["A"] * 10 + ["B"] * 10 + ["C"] * 10 + ["D"] * 10)
    result = dataset_composition(datasets, dominance_threshold=0.25)
    assert result["is_composition_dominant"] is False


def test_dataset_composition_rejects_empty_input():
    with pytest.raises(ValueError, match="empty"):
        dataset_composition(pd.Series([], dtype=str))


# --- categorical_composition_chisquare ---

def test_categorical_composition_chisquare_matches_proportional_pool():
    scope = pd.Series(["X"] * 20 + ["Y"] * 20)
    pool = {"X": 1000, "Y": 1000}
    result = categorical_composition_chisquare(scope, pool)
    assert result["chi2_pvalue"] > 0.9  # proportions match exactly -> near-zero chi2, high p


def test_categorical_composition_chisquare_detects_skewed_scope():
    scope = pd.Series(["X"] * 95 + ["Y"] * 5)
    pool = {"X": 500, "Y": 500}
    result = categorical_composition_chisquare(scope, pool)
    assert result["chi2_pvalue"] < 0.01


def test_categorical_composition_chisquare_rejects_empty_scope():
    with pytest.raises(ValueError, match="empty"):
        categorical_composition_chisquare(pd.Series([], dtype=str), {"X": 1})


def test_categorical_composition_chisquare_rejects_empty_pool():
    with pytest.raises(ValueError, match="empty"):
        categorical_composition_chisquare(pd.Series(["X"]), {})


def test_categorical_composition_chisquare_rejects_zero_category_overlap():
    with pytest.raises(ValueError, match="None of"):
        categorical_composition_chisquare(pd.Series(["X"]), {"Y": 10}, categories=("X",))


def test_categorical_composition_chisquare_reports_zero_observation_edge_case():
    scope = pd.Series(["Z"] * 10)  # no overlap with categories restricted below, but category itself non-empty
    pool = {"X": 10}
    result = categorical_composition_chisquare(scope, pool, categories=("X",))
    assert result["chi2_statistic"] is None
    assert "warning" in result
