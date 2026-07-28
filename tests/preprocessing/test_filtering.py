import numpy as np
import pytest
import scipy.sparse as sp
import anndata as ad

from cellreset.preprocessing.filtering import filter_cells, filter_genes, filter_dataset
from cellreset.preprocessing.exceptions import FilteringError
from cellreset.preprocessing.types import FilterConfig

from .conftest import make_synthetic_adata


def test_filter_cells_never_mutates_input():
    # 3 cells with distinct gene counts (1, 2, 4 genes expressed) so a
    # threshold of 3 removes some but not all cells -- meaningful partial
    # removal without tripping the "all cells removed" guard.
    X = sp.csr_matrix(np.array([
        [1.0, 0.0, 0.0, 0.0],
        [1.0, 1.0, 0.0, 0.0],
        [1.0, 1.0, 1.0, 1.0],
    ]))
    adata = ad.AnnData(X=X)
    adata.var_names = [f"G{i}" for i in range(4)]
    adata.obs_names = ["c0", "c1", "c2"]
    original_n_obs = adata.n_obs
    original_X = np.asarray(adata.X.todense())

    filtered, _ = filter_cells(adata, FilterConfig(min_genes_per_cell=3, max_pct_mito=None, max_pct_ribo=None))

    assert adata.n_obs == original_n_obs  # input untouched
    assert np.array_equal(np.asarray(adata.X.todense()), original_X)
    assert filtered.n_obs == 1
    assert filtered.n_obs < original_n_obs


def test_filter_cells_min_genes_threshold_removes_low_complexity_cells():
    # 3 cells: 2 with only 1 expressed gene, 1 with all genes expressed.
    X = sp.csr_matrix(np.array([
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [1.0, 1.0, 1.0, 1.0],
    ]))
    adata = ad.AnnData(X=X)
    adata.var_names = [f"G{i}" for i in range(4)]
    adata.obs_names = ["c0", "c1", "c2"]

    filtered, reasons = filter_cells(adata, FilterConfig(min_genes_per_cell=2, max_pct_mito=None, max_pct_ribo=None))

    assert filtered.n_obs == 1
    assert list(filtered.obs_names) == ["c2"]
    assert reasons["min_genes_per_cell"] == 2


def test_filter_cells_max_pct_mito_removes_high_mito_cells():
    # cell0: 90% MT (should be removed at 20% threshold), cell1: 0% MT.
    X = sp.csr_matrix(np.array([
        [90.0, 10.0],
        [0.0, 100.0],
    ]))
    adata = ad.AnnData(X=X)
    adata.var_names = ["MT-ND1", "GENE1"]
    adata.obs_names = ["c0", "c1"]

    filtered, reasons = filter_cells(adata, FilterConfig(min_genes_per_cell=None, max_pct_mito=20.0, max_pct_ribo=None))

    assert list(filtered.obs_names) == ["c1"]
    assert reasons["max_pct_mito"] == 1


def test_filter_cells_raises_when_all_cells_removed():
    adata = make_synthetic_adata(n_cells=10, n_genes=20)

    with pytest.raises(FilteringError):
        filter_cells(adata, FilterConfig(min_genes_per_cell=999999))


def test_filter_genes_never_mutates_input():
    # 3 genes with distinct cell-expression counts (1, 2, 3 cells) so a
    # threshold of 3 removes some but not all genes.
    X = sp.csr_matrix(np.array([
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
        [0.0, 0.0, 1.0],
    ]))
    adata = ad.AnnData(X=X)
    adata.var_names = ["RARE", "MEDIUM", "COMMON"]
    adata.obs_names = ["c0", "c1", "c2"]
    original_n_vars = adata.n_vars
    original_X = np.asarray(adata.X.todense())

    filtered, _ = filter_genes(adata, FilterConfig(min_cells_per_gene=3, drop_constant_genes=False))

    assert adata.n_vars == original_n_vars  # input untouched
    assert np.array_equal(np.asarray(adata.X.todense()), original_X)
    assert filtered.n_vars == 1
    assert filtered.n_vars < original_n_vars


def test_filter_genes_min_cells_removes_low_abundance_genes():
    X = sp.csr_matrix(np.array([
        [1.0, 0.0],
        [1.0, 0.0],
        [1.0, 1.0],
    ]))
    adata = ad.AnnData(X=X)
    adata.var_names = ["COMMON", "RARE"]
    adata.obs_names = [f"c{i}" for i in range(3)]

    filtered, reasons = filter_genes(adata, FilterConfig(min_cells_per_gene=2, drop_constant_genes=False))

    assert list(filtered.var_names) == ["COMMON"]
    assert reasons["min_cells_per_gene"] == 1


def test_filter_genes_raises_when_all_genes_removed():
    adata = make_synthetic_adata(n_cells=20, n_genes=10)

    with pytest.raises(FilteringError):
        filter_genes(adata, FilterConfig(min_cells_per_gene=999999))


def test_filter_dataset_returns_consistent_stats():
    adata = make_synthetic_adata(n_cells=100, n_genes=100)

    filtered, stats = filter_dataset(adata, FilterConfig(min_genes_per_cell=1, min_cells_per_gene=1), dataset_name="ds1")

    assert stats.dataset_name == "ds1"
    assert stats.cells_before == 100
    assert stats.cells_after == filtered.n_obs
    assert stats.cells_removed == stats.cells_before - stats.cells_after
    assert stats.genes_before == 100
    assert stats.genes_after == filtered.n_vars
