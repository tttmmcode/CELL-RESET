import numpy as np

from cellreset.preprocessing.qc import compute_cell_qc_metrics
from cellreset.preprocessing.visualization import (
    plot_qc_metrics,
    plot_hvg,
    plot_normalization_effect,
    plot_batch_correction,
)

from .conftest import make_synthetic_adata


def test_plot_qc_metrics_writes_file(tmp_path):
    adata = make_synthetic_adata(n_cells=50, n_genes=40)
    compute_cell_qc_metrics(adata)

    output_path = tmp_path / "qc.png"
    result = plot_qc_metrics(adata, output_path, dataset_name="test")

    assert result == output_path
    assert output_path.exists()
    assert output_path.stat().st_size > 0


def test_plot_hvg_returns_none_when_columns_missing(tmp_path):
    adata = make_synthetic_adata(n_cells=20, n_genes=10)

    result = plot_hvg(adata, tmp_path / "hvg.png")

    assert result is None
    assert not (tmp_path / "hvg.png").exists()


def test_plot_normalization_effect_writes_file(tmp_path):
    before = np.random.default_rng(0).poisson(1000, size=100).astype(float)
    after = np.random.default_rng(1).normal(5, 1, size=100)

    output_path = tmp_path / "norm.png"
    result = plot_normalization_effect(before, after, output_path)

    assert result.exists()


def test_plot_batch_correction_writes_file(tmp_path):
    rng = np.random.default_rng(0)
    embedding_before = rng.normal(size=(60, 10))
    embedding_after = rng.normal(size=(60, 10))
    batch_labels = np.array(["a"] * 30 + ["b"] * 30)

    output_path = tmp_path / "batch.png"
    result = plot_batch_correction(embedding_before, embedding_after, batch_labels, output_path)

    assert result.exists()
