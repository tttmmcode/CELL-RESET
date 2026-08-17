import numpy as np

from cellreset.annotation.visualization import (
    plot_pca_variance,
    plot_umap_categorical,
    plot_umap_continuous,
    plot_subtype_composition,
    plot_resistance_score_distribution,
    plot_paired_treatment_comparison,
)

from .conftest import make_integrated_adata


def test_plot_pca_variance_writes_file(tmp_path):
    variance_ratio = np.geomspace(0.2, 0.001, 20).tolist()
    cumulative = np.cumsum(variance_ratio).tolist()
    pca_stats = {
        "variance_ratio": variance_ratio,
        "cumulative_variance_explained": cumulative,
        "optimal_n_pcs_elbow": 8,
        "n_pcs_used_by_phase2": 20,
    }

    output_path = tmp_path / "pca.png"
    result = plot_pca_variance(pca_stats, output_path)

    assert result.exists() and result.stat().st_size > 0


def test_plot_umap_categorical_writes_file(tmp_path):
    adata = make_integrated_adata(n_cells=60)
    adata.obsm["X_umap"] = np.random.default_rng(0).normal(size=(60, 2))

    output_path = tmp_path / "umap_batch.png"
    result = plot_umap_categorical(adata, "dataset_name", output_path)

    assert result.exists()


def test_plot_umap_categorical_returns_none_without_umap(tmp_path):
    adata = make_integrated_adata(n_cells=20)
    result = plot_umap_categorical(adata, "dataset_name", tmp_path / "x.png")
    assert result is None


def test_plot_umap_continuous_writes_file(tmp_path):
    adata = make_integrated_adata(n_cells=60)
    adata.obsm["X_umap"] = np.random.default_rng(0).normal(size=(60, 2))
    adata.obs["resistance_score"] = np.random.default_rng(1).normal(size=60)

    result = plot_umap_continuous(adata, "resistance_score", tmp_path / "umap_score.png")
    assert result.exists()


def test_plot_subtype_composition_writes_file(tmp_path):
    adata = make_integrated_adata(n_cells=60)
    adata.obs["is_malignant"] = True
    adata.obs["leiden"] = ["0"] * 30 + ["1"] * 30
    adata.obs["sclc_subtype"] = ["SCLC-A"] * 20 + ["SCLC-N"] * 10 + ["SCLC-P"] * 20 + ["SCLC-Y"] * 10

    result = plot_subtype_composition(adata, tmp_path / "subtype.png")
    assert result.exists()


def test_plot_resistance_score_distribution_writes_file(tmp_path):
    adata = make_integrated_adata(n_cells=60)
    adata.obs["is_malignant"] = True
    adata.obs["resistance_score"] = np.random.default_rng(0).normal(size=60)
    adata.obs["treatment_class"] = ["treatment_naive"] * 30 + ["drug_exposed"] * 30

    result = plot_resistance_score_distribution(adata, tmp_path / "resistance_dist.png")
    assert result.exists()


def test_plot_paired_treatment_comparison_returns_none_when_no_pairs(tmp_path):
    result = plot_paired_treatment_comparison({"paired_treated_vs_naive_comparisons": {}}, tmp_path / "paired.png")
    assert result is None


def test_plot_paired_treatment_comparison_writes_file_when_pairs_exist(tmp_path):
    stats = {
        "paired_treated_vs_naive_comparisons": {
            "SC4__drug_exposed": {"naive_mean_resistance_score": 0.1, "treated_mean_resistance_score": 1.2},
        }
    }
    result = plot_paired_treatment_comparison(stats, tmp_path / "paired.png")
    assert result.exists()
