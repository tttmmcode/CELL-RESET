import numpy as np
import pandas as pd
import anndata as ad

from cellreset.validation.circularity import PANEL_VARIANTS, run_circularity_analysis
from cellreset.validation.types import CircularityConfig

from .conftest import annotated_fixture  # noqa: F401


def test_panel_variants_remove_vim_as_expected():
    assert "VIM" in PANEL_VARIANTS["A_original"]["SCLC-Y"]
    assert "VIM" in PANEL_VARIANTS["A_original"]["emt_plasticity"]

    assert "VIM" not in PANEL_VARIANTS["B_vim_removed_from_SCLCY"]["SCLC-Y"]
    assert "VIM" in PANEL_VARIANTS["B_vim_removed_from_SCLCY"]["emt_plasticity"]

    assert "VIM" in PANEL_VARIANTS["C_vim_removed_from_emt"]["SCLC-Y"]
    assert "VIM" not in PANEL_VARIANTS["C_vim_removed_from_emt"]["emt_plasticity"]

    assert "VIM" not in PANEL_VARIANTS["D_fully_non_overlapping"]["SCLC-Y"]
    assert "VIM" not in PANEL_VARIANTS["D_fully_non_overlapping"]["emt_plasticity"]


def test_run_circularity_analysis_returns_all_variants(annotated_fixture):
    result = run_circularity_analysis(annotated_fixture["adata"], annotated_fixture["marker_adata"], CircularityConfig())

    assert set(result["per_variant"].keys()) == set(PANEL_VARIANTS.keys())
    assert isinstance(result["focal_cluster_survives_all_variants"], bool)
    for variant_stats in result["per_variant"].values():
        assert "focal_cluster_resistance_rank" in variant_stats
        assert 1 <= variant_stats["focal_cluster_resistance_rank"]


def test_run_circularity_analysis_rank_stability_self_correlation_is_one(annotated_fixture):
    result = run_circularity_analysis(annotated_fixture["adata"], annotated_fixture["marker_adata"], CircularityConfig())

    baseline_stability = result["rank_stability"]["A_original"]
    assert baseline_stability["resistance_rank_spearman_vs_baseline"] == 1.0
    assert baseline_stability["sclc_y_rank_spearman_vs_baseline"] == 1.0


def _make_divergent_circularity_inputs():
    """
    DEF-001 regression fixture: cluster "0" is mostly non-malignant with
    artificially inflated resistance-component scores (so its all-cells
    mean resistance would dominate); cluster "1" is fully malignant
    with lower but correct component scores. Marker-gene expression
    (YAP1/WWTR1/VIM/ZEB1/SNAI2) is held constant across all cells so
    sc.tl.score_genes contributes ~zero variance, isolating the effect
    of the malignant-filtering fix from scanpy's scoring internals.
    """
    n = 20
    leiden = ["0"] * 10 + ["1"] * 10
    is_malignant = [True, True] + [False] * 8 + [True] * 10
    high, low = 5.0, 0.1

    obs = pd.DataFrame({
        "leiden": pd.Categorical(leiden),
        "is_malignant": is_malignant,
        "resistance_score": [low, low] + [high] * 8 + [0.5] * 10,
        "score_mdr_efflux": [low, low] + [high] * 8 + [0.5] * 10,
        "score_apoptosis_evasion": [low, low] + [high] * 8 + [0.5] * 10,
        "score_myc_activity": [low, low] + [high] * 8 + [0.5] * 10,
        "score_dna_damage_response": [low, low] + [high] * 8 + [0.5] * 10,
        "slfn11_expression": [0.0] * n,
    })
    obs.index = [f"cell{i}" for i in range(n)]
    adata = ad.AnnData(X=np.zeros((n, 1), dtype=np.float32), obs=obs)

    marker_genes = ["YAP1", "WWTR1", "VIM", "ZEB1", "SNAI2"]
    marker_X = np.ones((n, len(marker_genes)), dtype=np.float32)  # constant -> ~zero-variance score_genes contribution
    marker_var = pd.DataFrame(index=marker_genes)
    marker_adata = ad.AnnData(X=marker_X, obs=obs[[]].copy(), var=marker_var)

    return adata, marker_adata


def test_run_circularity_analysis_focal_cluster_is_malignant_only_argmax():
    adata, marker_adata = _make_divergent_circularity_inputs()

    buggy_all_cells_pick = str(
        adata.obs.groupby("leiden", observed=True)["resistance_score"].mean().idxmax()
    )
    assert buggy_all_cells_pick == "0", "fixture is not adversarial -- test is not exercising the bug"

    result = run_circularity_analysis(adata, marker_adata, CircularityConfig())
    assert result["focal_cluster"] == "1"

    # The per-variant per-cluster means (by_cluster) must ALSO be
    # malignant-only -- not just the focal_cluster selection itself.
    # Cluster "0"'s malignant-only resistance_score mean is `low`
    # (0.1), not the inflated all-cells value.
    a_original = result["per_variant"]["A_original"]
    assert a_original["per_cluster_resistance_score"]["0"] < a_original["per_cluster_resistance_score"]["1"]
