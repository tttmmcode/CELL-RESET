import pytest

from cellreset.annotation.clustering import _select_resolution, run_clustering
from cellreset.annotation.exceptions import ClusteringError
from cellreset.annotation.neighbors import compute_neighbor_graph
from cellreset.annotation.types import ClusteringConfig, NeighborsConfig

from .conftest import make_integrated_adata


def _with_neighbors(n_cells=200):
    adata = make_integrated_adata(n_cells=n_cells, n_pcs=10)
    adata, _ = compute_neighbor_graph(adata, NeighborsConfig(n_neighbors=10, candidate_n_neighbors=(10,)))
    return adata


def test_run_clustering_produces_leiden_column_and_sweep():
    adata = _with_neighbors()

    adata, stats = run_clustering(adata, ClusteringConfig(resolutions=(0.3, 0.6, 0.9), silhouette_max_cells=100))

    assert "leiden" in adata.obs.columns
    assert stats["n_clusters_final"] == adata.obs["leiden"].nunique()
    assert set(stats["resolution_sweep"].keys()) == {"0.3", "0.6", "0.9"}
    assert stats["recommended_resolution"] in (0.3, 0.6, 0.9)


def test_run_clustering_raises_without_neighbor_graph():
    adata = make_integrated_adata()

    with pytest.raises(ClusteringError):
        run_clustering(adata, ClusteringConfig())


def test_run_clustering_falls_back_to_default_when_every_resolution_rejected():
    adata = _with_neighbors(n_cells=60)
    # small_cluster_cell_threshold set absurdly high so every resolution's
    # clusters count as "small" -- the selection rule must reject all of
    # them and fall back to default_resolution rather than crashing.
    config = ClusteringConfig(
        resolutions=(0.5, 1.0), default_resolution=0.5,
        small_cluster_cell_threshold=10_000, silhouette_max_cells=60,
    )

    adata, stats = run_clustering(adata, config)

    assert stats["recommended_resolution"] == 0.5
    assert "leiden" in adata.obs.columns


def test_select_resolution_prefers_finer_granularity_within_silhouette_tolerance():
    # Mirrors the real-data pattern found in the first full Phase 3 run:
    # silhouette drops monotonically with resolution. Picking the raw
    # argmax would recommend 0.2 (4 clusters) even though 0.8 (10
    # clusters, only ~19% lower silhouette) is comfortably within the
    # robustness plateau and captures far more real structure.
    sweep = {
        0.2: {"n_clusters": 4, "n_small_clusters": 0, "silhouette": 0.1539},
        0.4: {"n_clusters": 7, "n_small_clusters": 0, "silhouette": 0.1336},
        0.6: {"n_clusters": 9, "n_small_clusters": 0, "silhouette": 0.1252},
        0.8: {"n_clusters": 10, "n_small_clusters": 0, "silhouette": 0.1246},
        1.0: {"n_clusters": 13, "n_small_clusters": 0, "silhouette": 0.0617},
        1.2: {"n_clusters": 16, "n_small_clusters": 0, "silhouette": 0.0535},
        1.5: {"n_clusters": 18, "n_small_clusters": 0, "silhouette": 0.0411},
    }
    config = ClusteringConfig(default_resolution=0.8, silhouette_tolerance=0.25)

    assert _select_resolution(sweep, config) == 0.8


def test_select_resolution_falls_back_to_pure_argmax_outside_tolerance():
    # With zero tolerance, only the exact argmax qualifies.
    sweep = {
        0.2: {"n_clusters": 4, "n_small_clusters": 0, "silhouette": 0.1539},
        0.8: {"n_clusters": 10, "n_small_clusters": 0, "silhouette": 0.1246},
    }
    config = ClusteringConfig(silhouette_tolerance=0.0)

    assert _select_resolution(sweep, config) == 0.2
