import numpy as np
import pytest
import scipy.sparse as sp
import anndata as ad

from cellreset.preprocessing.qc import (
    compute_cell_qc_metrics,
    compute_gene_qc,
    compute_dataset_qc,
    generate_qc_summary,
)
from cellreset.preprocessing.types import QCConfig

from .conftest import make_synthetic_adata


def test_compute_cell_qc_metrics_adds_expected_columns():
    adata = make_synthetic_adata(n_cells=50, n_genes=40)

    compute_cell_qc_metrics(adata)

    for col in ("n_genes_by_counts", "total_counts", "pct_counts_mt", "pct_counts_ribo", "complexity", "is_mad_outlier"):
        assert col in adata.obs.columns


def test_mito_percentage_is_computed_correctly():
    # 2 genes, one of them MT-. Every cell has count 10 in gene 0 (MT) and
    # 10 in gene 1 (non-MT) -> pct_counts_mt should be exactly 50%.
    X = sp.csr_matrix(np.array([[10.0, 10.0], [10.0, 10.0]]))
    adata = ad.AnnData(X=X)
    adata.var_names = ["MT-ND1", "GENE1"]
    adata.obs_names = ["c0", "c1"]

    compute_cell_qc_metrics(adata)

    assert np.allclose(adata.obs["pct_counts_mt"].to_numpy(), 50.0)


def test_mad_outlier_flags_extreme_cell():
    # 20 normal cells with ~similar counts, 1 wildly extreme outlier cell.
    rng = np.random.default_rng(0)
    normal = rng.poisson(5, size=(20, 30)).astype(np.float32)
    outlier = np.full((1, 30), 5000.0, dtype=np.float32)
    X = sp.csr_matrix(np.vstack([normal, outlier]))

    adata = ad.AnnData(X=X)
    adata.var_names = [f"GENE{i}" for i in range(30)]
    adata.obs_names = [f"c{i}" for i in range(21)]

    compute_cell_qc_metrics(adata, QCConfig(n_mads=5.0))

    assert adata.obs["is_mad_outlier"].iloc[-1] == True  # noqa: E712
    assert adata.obs["is_mad_outlier"].iloc[:-1].sum() == 0


def test_compute_gene_qc_detects_low_abundance_and_constant_genes():
    # 4 cells x 3 genes: gene0 expressed in all cells, gene1 expressed in
    # just 1 cell (low abundance under min_cells=3), gene2 all-zero (constant).
    X = sp.csr_matrix(np.array([
        [1.0, 1.0, 0.0],
        [2.0, 0.0, 0.0],
        [3.0, 0.0, 0.0],
        [4.0, 0.0, 0.0],
    ]))
    adata = ad.AnnData(X=X)
    adata.var_names = ["GENE0", "GENE1", "GENE2"]
    adata.obs_names = [f"c{i}" for i in range(4)]

    result = compute_gene_qc(adata, min_cells=3)

    assert result["n_low_abundance_genes"] == 2  # GENE1 (1 cell) and GENE2 (0 cells)
    assert result["n_constant_genes"] == 1  # GENE2 only
    assert result["n_duplicate_genes"] == 0


def test_compute_gene_qc_detects_duplicate_gene_names():
    X = sp.csr_matrix(np.ones((3, 2)))
    adata = ad.AnnData(X=X)
    adata.var_names = ["GENEA", "GENEA"]
    adata.obs_names = [f"c{i}" for i in range(3)]

    result = compute_gene_qc(adata, min_cells=1)

    assert result["n_duplicate_genes"] == 1


def test_compute_dataset_qc_reuses_ingestion_validation():
    # Regression guard: dataset QC must delegate to the already-tested
    # cellreset.ingestion.validate module, not reimplement its own
    # duplicate/NaN checks. A NaN in the matrix should be flagged.
    X = np.array([[1.0, np.nan], [2.0, 3.0]])
    adata = ad.AnnData(X=X)
    adata.var_names = ["G0", "G1"]
    adata.obs_names = ["c0", "c1"]

    result = compute_dataset_qc(adata, "test")

    assert result["is_valid"] is False
    assert any("NaN" in e for e in result["errors"])


def test_generate_qc_summary_end_to_end():
    adata = make_synthetic_adata(n_cells=100, n_genes=150, dataset_name="ds1")

    summary = generate_qc_summary(adata, "ds1")

    assert summary.dataset_name == "ds1"
    assert summary.n_cells == 100
    assert summary.n_genes == 150
    assert summary.median_genes_per_cell > 0
    assert summary.errors == []


def test_generate_qc_summary_zero_cells_does_not_crash():
    adata = ad.AnnData(X=sp.csr_matrix((0, 5)))
    adata.var_names = [f"G{i}" for i in range(5)]

    summary = generate_qc_summary(adata, "empty")

    assert summary.n_cells == 0
    assert summary.median_genes_per_cell == 0.0
