import numpy as np
import pandas as pd
import anndata as ad

from cellreset.validation.sensitivity import run_threshold_sensitivity, sweep_malignant_threshold, sweep_resistance_percentile
from cellreset.validation.types import SensitivityConfig

from .conftest import annotated_fixture  # noqa: F401


def test_sweep_malignant_threshold_is_monotonic_non_increasing(annotated_fixture):
    result = sweep_malignant_threshold(annotated_fixture["adata"], SensitivityConfig())
    counts = [r["n_malignant"] for r in result["sweep"]]  # sweep is ordered by increasing threshold
    assert all(counts[i] >= counts[i + 1] for i in range(len(counts) - 1))
    # Baseline (perturbation_fraction == 0.0) must match Phase 3's actual is_malignant count.
    baseline_row = next(r for r in result["sweep"] if r["perturbation_fraction"] == 0.0)
    assert baseline_row["agreement_with_baseline"] == 1.0


def test_sweep_resistance_percentile_is_monotonic_non_increasing(annotated_fixture):
    result = sweep_resistance_percentile(annotated_fixture["adata"], SensitivityConfig())
    n_resistant = [r["n_resistant_like"] for r in result["sweep"]]
    assert all(n_resistant[i] >= n_resistant[i + 1] for i in range(len(n_resistant) - 1))


def test_run_threshold_sensitivity_returns_all_three_sweeps(annotated_fixture):
    result = run_threshold_sensitivity(annotated_fixture["adata"], SensitivityConfig())
    assert set(result.keys()) >= {"malignant_threshold", "resistance_percentile", "hybrid_margin"}
    assert result["malignant_count_range"][0] <= result["malignant_count_range"][1]


def test_sweep_resistance_percentile_focal_cluster_is_malignant_only_argmax():
    """
    DEF-001 regression: sweep_resistance_percentile's focal_cluster was
    selected via adata.obs.groupby("leiden")["resistance_score"].mean()
    .idxmax() -- an all-cells mean. Cluster "0" below is mostly
    non-malignant with an inflated resistance_score (all-cells mean
    0.74); cluster "1" is fully malignant with a lower but correct
    mean (0.5). The pre-fix code picks "0"; the fix must pick "1".
    """
    n = 20
    leiden = ["0"] * 10 + ["1"] * 10
    is_malignant = [True, True] + [False] * 8 + [True] * 10
    resistance_score = [0.1, 0.1] + [0.9] * 8 + [0.5] * 10
    score_malignant_ne = [0.5] * n  # unused by this sweep but required by SensitivityConfig's sibling sweeps' schema checks
    ptprc_expression = [0.0] * n

    obs = pd.DataFrame({
        "leiden": pd.Categorical(leiden),
        "is_malignant": is_malignant,
        "resistance_score": resistance_score,
        "score_malignant_ne": score_malignant_ne,
        "ptprc_expression": ptprc_expression,
    })
    obs.index = [f"cell{i}" for i in range(n)]
    adata = ad.AnnData(X=np.zeros((n, 1), dtype=np.float32), obs=obs)

    result = sweep_resistance_percentile(adata, SensitivityConfig())
    assert result["focal_cluster"] == "1"
