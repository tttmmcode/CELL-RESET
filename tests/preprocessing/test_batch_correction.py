import numpy as np
import pytest
import scanpy as sc

from cellreset.preprocessing.batch_correction import run_batch_correction
from cellreset.preprocessing.exceptions import BatchCorrectionError
from cellreset.preprocessing.integration import harmonize_gene_space, integrate_datasets
from cellreset.preprocessing.normalization import normalize
from cellreset.preprocessing.types import BatchCorrectionConfig

from .conftest import make_synthetic_adata


def _integrated_with_pca(n_batches: int = 2, n_cells_per_batch: int = 40, n_genes: int = 60):
    datasets = [
        make_synthetic_adata(n_cells=n_cells_per_batch, n_genes=n_genes, dataset_name=f"ds{i}", seed=i)
        for i in range(n_batches)
    ]
    names = [f"ds{i}" for i in range(n_batches)]

    harmonized, _ = harmonize_gene_space(datasets, names)
    integrated, _ = integrate_datasets(harmonized, names, names)
    integrated, _ = normalize(integrated)

    sc.pp.pca(integrated, n_comps=10)

    return integrated


def test_run_batch_correction_requires_pca():
    adata = make_synthetic_adata(n_cells=20, n_genes=10)
    adata.obs["dataset_name"] = "only_one"

    with pytest.raises(BatchCorrectionError):
        run_batch_correction(adata, BatchCorrectionConfig())


def test_run_batch_correction_skips_single_batch():
    integrated = _integrated_with_pca(n_batches=1)

    result, stats = run_batch_correction(integrated, BatchCorrectionConfig(batch_key="dataset_name"))

    assert stats["method"] == "none"
    assert "X_pca_harmony" not in result.obsm


def test_run_batch_correction_produces_harmony_embedding():
    integrated = _integrated_with_pca(n_batches=2, n_cells_per_batch=40)

    result, stats = run_batch_correction(integrated, BatchCorrectionConfig(batch_key="dataset_name"))

    assert "X_pca_harmony" in result.obsm
    assert result.obsm["X_pca_harmony"].shape == result.obsm["X_pca"].shape
    assert stats["method"] == "harmony"
    assert stats["n_batches"] == 2


def test_run_batch_correction_rejects_unknown_method():
    integrated = _integrated_with_pca(n_batches=2)

    with pytest.raises(BatchCorrectionError):
        run_batch_correction(integrated, BatchCorrectionConfig(method="scanorama", batch_key="dataset_name"))
