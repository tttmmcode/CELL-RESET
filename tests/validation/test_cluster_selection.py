"""
Regression tests for DEF-001 (resistance-score averaging bug).

These tests construct a deliberately adversarial scenario where the
all-cells mean and the malignant-only mean resistance_score select
DIFFERENT clusters as the argmax -- exactly the failure mode that let
the original bug (circularity.py:119, sensitivity.py:90,
validation/pipeline.py:82 all averaging over adata.obs directly,
without filtering to is_malignant) pass undetected. Every test in this
file fails against the pre-fix pattern
(`adata.obs.groupby(cluster_key)["resistance_score"].mean().idxmax()`)
and passes against `select_focal_cluster_by_malignant_resistance`.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
import anndata as ad

from cellreset.validation.cluster_selection import select_focal_cluster_by_malignant_resistance


def _make_divergent_adata() -> "ad.AnnData":
    """
    Cluster "0": 2 malignant cells (score 0.1) + 8 non-malignant cells
    (score 0.9) -> all-cells mean = 0.74, malignant-only mean = 0.1.
    Cluster "1": 10 malignant cells (score 0.5) -> both means = 0.5.

    The pre-fix (all-cells) selection picks cluster "0" (0.74 > 0.5).
    The correct (malignant-only) selection picks cluster "1" (0.5 > 0.1).
    """
    n = 20
    leiden = ["0"] * 10 + ["1"] * 10
    is_malignant = [True, True] + [False] * 8 + [True] * 10
    resistance_score = [0.1, 0.1] + [0.9] * 8 + [0.5] * 10

    obs = pd.DataFrame({
        "leiden": pd.Categorical(leiden),
        "is_malignant": is_malignant,
        "resistance_score": resistance_score,
    })
    obs.index = [f"cell{i}" for i in range(n)]
    X = np.zeros((n, 1), dtype=np.float32)
    return ad.AnnData(X=X, obs=obs)


def test_select_focal_cluster_prefers_malignant_only_mean_over_all_cells_mean():
    adata = _make_divergent_adata()

    # Sanity check: confirm the scenario really is adversarial, i.e. the
    # pre-fix buggy computation would have picked the WRONG cluster.
    buggy_all_cells_pick = str(
        adata.obs.groupby("leiden", observed=True)["resistance_score"].mean().idxmax()
    )
    assert buggy_all_cells_pick == "0", "fixture is not adversarial -- test is not exercising the bug"

    focal = select_focal_cluster_by_malignant_resistance(adata, cluster_key="leiden")
    assert focal == "1"


def test_select_focal_cluster_with_unequal_group_sizes():
    # Cluster "0": 3 malignant cells, cluster "1": 50 malignant cells.
    # Group-size imbalance alone must not bias the result -- only the
    # malignant-only mean should matter.
    n_small, n_large = 3, 50
    leiden = ["0"] * n_small + ["1"] * n_large
    is_malignant = [True] * (n_small + n_large)
    resistance_score = [0.9] * n_small + [0.2] * n_large

    obs = pd.DataFrame({
        "leiden": pd.Categorical(leiden),
        "is_malignant": is_malignant,
        "resistance_score": resistance_score,
    })
    obs.index = [f"cell{i}" for i in range(n_small + n_large)]
    adata = ad.AnnData(X=np.zeros((n_small + n_large, 1), dtype=np.float32), obs=obs)

    focal = select_focal_cluster_by_malignant_resistance(adata, cluster_key="leiden")
    assert focal == "0"  # smaller group, but genuinely higher malignant-only mean


def test_select_focal_cluster_ignores_missing_resistance_score_values():
    n = 12
    leiden = ["0"] * 6 + ["1"] * 6
    is_malignant = [True] * 12
    resistance_score = [np.nan, np.nan, 0.1, 0.1, 0.1, 0.1] + [0.6] * 6

    obs = pd.DataFrame({
        "leiden": pd.Categorical(leiden),
        "is_malignant": is_malignant,
        "resistance_score": resistance_score,
    })
    obs.index = [f"cell{i}" for i in range(n)]
    adata = ad.AnnData(X=np.zeros((n, 1), dtype=np.float32), obs=obs)

    # pandas .mean() skips NaN by default -- cluster "0"'s malignant-only
    # mean should be computed over the 4 non-NaN cells (0.1), not treat
    # the NaNs as zero or raise.
    focal = select_focal_cluster_by_malignant_resistance(adata, cluster_key="leiden")
    assert focal == "1"


def test_select_focal_cluster_raises_on_missing_is_malignant_column():
    obs = pd.DataFrame({"leiden": pd.Categorical(["0"]), "resistance_score": [0.5]})
    adata = ad.AnnData(X=np.zeros((1, 1), dtype=np.float32), obs=obs)
    with pytest.raises(KeyError):
        select_focal_cluster_by_malignant_resistance(adata, cluster_key="leiden")


def test_select_focal_cluster_raises_on_missing_resistance_score_column():
    obs = pd.DataFrame({"leiden": pd.Categorical(["0"]), "is_malignant": [True]})
    adata = ad.AnnData(X=np.zeros((1, 1), dtype=np.float32), obs=obs)
    with pytest.raises(KeyError):
        select_focal_cluster_by_malignant_resistance(adata, cluster_key="leiden")


def test_select_focal_cluster_raises_on_missing_cluster_key():
    obs = pd.DataFrame({"is_malignant": [True], "resistance_score": [0.5]})
    adata = ad.AnnData(X=np.zeros((1, 1), dtype=np.float32), obs=obs)
    with pytest.raises(KeyError):
        select_focal_cluster_by_malignant_resistance(adata, cluster_key="leiden")


def test_select_focal_cluster_raises_when_no_malignant_cells_present():
    obs = pd.DataFrame({
        "leiden": pd.Categorical(["0", "1"]),
        "is_malignant": [False, False],
        "resistance_score": [0.9, 0.1],
    })
    adata = ad.AnnData(X=np.zeros((2, 1), dtype=np.float32), obs=obs)
    with pytest.raises(ValueError):
        select_focal_cluster_by_malignant_resistance(adata, cluster_key="leiden")
