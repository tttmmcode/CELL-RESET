import numpy as np
import pytest

from cellreset.annotation.embedding import compute_umap, batch_mixing_check
from cellreset.annotation.exceptions import EmbeddingError
from cellreset.annotation.neighbors import compute_neighbor_graph
from cellreset.annotation.types import NeighborsConfig, UMAPConfig

from .conftest import make_integrated_adata


def _with_neighbors(n_cells=150):
    adata = make_integrated_adata(n_cells=n_cells, n_pcs=10)
    adata, _ = compute_neighbor_graph(adata, NeighborsConfig(n_neighbors=10, candidate_n_neighbors=(10,)))
    return adata


def test_compute_umap_produces_finite_2d_embedding():
    adata = _with_neighbors()

    adata, stats = compute_umap(adata, UMAPConfig())

    assert adata.obsm["X_umap"].shape == (adata.n_obs, 2)
    assert not stats["has_nan"]
    assert not stats["has_inf"]
    assert stats["batch_mixing_check"]["computed"] is True


def test_compute_umap_raises_without_neighbor_graph():
    adata = make_integrated_adata()

    with pytest.raises(EmbeddingError):
        compute_umap(adata, UMAPConfig())


def test_batch_mixing_check_handles_missing_umap_gracefully():
    adata = make_integrated_adata()
    result = batch_mixing_check(adata)
    assert result["computed"] is False
