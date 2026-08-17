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
