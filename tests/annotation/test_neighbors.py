import pytest

from cellreset.annotation.neighbors import compute_neighbor_graph
from cellreset.annotation.exceptions import NeighborsError
from cellreset.annotation.types import NeighborsConfig

from .conftest import make_integrated_adata


def test_compute_neighbor_graph_builds_connected_graph():
    adata = make_integrated_adata(n_cells=150, n_pcs=10)

    adata, stats = compute_neighbor_graph(adata, NeighborsConfig(n_neighbors=10, candidate_n_neighbors=(5, 10)))

    assert "neighbors" in adata.uns
    assert "connectivities" in adata.obsp
    assert stats["final_graph"]["n_connected_components"] >= 1
    assert stats["recommended_n_neighbors"] in (5, 10)


def test_compute_neighbor_graph_raises_without_embedding():
    adata = make_integrated_adata()
    del adata.obsm["X_pca_harmony"]

    with pytest.raises(NeighborsError):
        compute_neighbor_graph(adata, NeighborsConfig(use_rep="X_pca_harmony"))
