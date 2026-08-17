"""
CELL-RESET v8.0
================

clustering.py

Part 5 of the Phase 3 checklist: Leiden clustering with a resolution
sweep, choosing a recommended resolution that favors biological
interpretability and robustness over raw cluster count.

Resolution-selection rule
--------------------------
A resolution is rejected outright if it produces fewer than 2 clusters
(undercluster -- no structure recovered) or if more than half of its
clusters fall below `small_cluster_cell_threshold` cells (overcluster --
mostly noise/technical fragments rather than real populations).

Among the remaining candidates, silhouette width in the Harmony-corrected
PCA embedding sets a *robustness floor*, not the ranking itself: on real
data (see the first full run of this pipeline) silhouette dropped
monotonically and substantially with resolution (0.154 at 4 clusters down
to 0.041 at 18), and taking its raw argmax landed on 4 clusters -- with
one single cluster holding 48% of all 121k cells across 24 source
datasets, several drug treatments, and (per subtype.py) at least 17
biologically distinct SCLC subtype/hybrid/indeterminate categories. That
is silhouette's well-known bias toward coarser clusters on continuous
biological data (cancer transcriptional states form a spectrum, not
discrete blobs), not evidence that 4 clusters is the right biological
granularity -- and picking it outright would directly undercut this
checklist's "do not undercluster" requirement.

The rule instead identifies every candidate within `silhouette_tolerance`
(relative) of the best silhouette in the sweep -- a "robustness plateau" --
and, among those, recommends the one with the *most* clusters (finest
granularity that doesn't cost meaningful separation quality). This is
still a simple, deterministic, documented rule -- not a black box -- so
the choice can be audited against the full sweep saved in the report.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import scanpy as sc
from sklearn.metrics import silhouette_score

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import ClusteringError
from .types import ClusteringConfig

logger = logging.getLogger(__name__)

_SILHOUETTE_RANDOM_STATE = 0


def _cluster_silhouette(embedding: np.ndarray, labels: np.ndarray, max_cells: int) -> float | None:
    """
    Mean silhouette width of cluster labels in `embedding`, on a random
    subsample for tractability. Near +1 = well-separated clusters (good
    for cluster quality; NOT the same convention as the batch-mixing
    silhouette elsewhere in the codebase, where near 0 is good).
    """

    n_labels = len(np.unique(labels))
    if n_labels < 2 or embedding.shape[0] < n_labels + 1:
        return None

    rng = np.random.default_rng(_SILHOUETTE_RANDOM_STATE)
    if embedding.shape[0] > max_cells:
        idx = rng.choice(embedding.shape[0], size=max_cells, replace=False)
        idx.sort()
        embedding = embedding[idx]
        labels = labels[idx]

    try:
        return float(silhouette_score(embedding, labels))
    except Exception as exc:
        logger.warning("Could not compute cluster silhouette: %s", exc)
        return None


def _select_resolution(sweep: dict[float, dict[str, Any]], config: ClusteringConfig) -> float:
    candidates = []
    for res, s in sweep.items():
        n_clusters = s["n_clusters"]
        if n_clusters < 2:
            continue
        small_frac = s["n_small_clusters"] / n_clusters
        if small_frac > 0.5:
            continue
        if s["silhouette"] is None:
            continue
        candidates.append((res, s))

    if not candidates:
        logger.warning(
            "No resolution in the sweep passed the over/under-cluster filter -- falling back to default_resolution=%.2f",
            config.default_resolution,
        )
        return config.default_resolution

    best_silhouette = max(s["silhouette"] for _, s in candidates)
    floor = best_silhouette * (1.0 - config.silhouette_tolerance)
    robust_candidates = [(res, s) for res, s in candidates if s["silhouette"] >= floor]

    best_res, _ = max(robust_candidates, key=lambda item: item[1]["n_clusters"])
    return best_res


def run_clustering(
    adata: "AnnData",
    config: ClusteringConfig | None = None,
) -> tuple["AnnData", dict[str, Any]]:
    """
    Sweeps `config.resolutions`, selects a recommended resolution (see
    module docstring), and writes the recommended clustering to
    `adata.obs["leiden"]` (plus every sweep resolution as
    `adata.obs["leiden_r{resolution}"]` for auditability). Operates in
    place and returns `(adata, stats)`.
    """

    config = config or ClusteringConfig()

    if "neighbors" not in adata.uns:
        raise ClusteringError("adata.uns['neighbors'] not found -- run compute_neighbor_graph() first.")

    embedding = adata.obsm.get("X_pca_harmony")
    if embedding is None:
        raise ClusteringError("adata.obsm['X_pca_harmony'] not found -- needed for cluster silhouette scoring.")

    sweep: dict[float, dict[str, Any]] = {}

    for res in config.resolutions:
        key = f"leiden_r{res}"
        try:
            sc.tl.leiden(
                adata,
                resolution=res,
                flavor=config.flavor,
                n_iterations=config.n_iterations,
                random_state=config.random_state,
                key_added=key,
                directed=False if config.flavor == "igraph" else True,
            )
        except Exception as exc:
            raise ClusteringError(f"Leiden clustering failed at resolution={res}: {exc}") from exc

        labels = adata.obs[key]
        cluster_sizes = labels.value_counts()
        n_clusters = int(labels.nunique())
        n_small = int((cluster_sizes < config.small_cluster_cell_threshold).sum())
        sil = _cluster_silhouette(embedding, labels.to_numpy(), config.silhouette_max_cells)

        sweep[res] = {
            "n_clusters": n_clusters,
            "n_small_clusters": n_small,
            "min_cluster_size": int(cluster_sizes.min()) if n_clusters else 0,
            "max_cluster_size": int(cluster_sizes.max()) if n_clusters else 0,
            "silhouette": sil,
        }

        logger.info(
            "Leiden resolution=%.2f: %d clusters (%d small, <%d cells), silhouette=%s",
            res, n_clusters, n_small, config.small_cluster_cell_threshold,
            f"{sil:.4f}" if sil is not None else "n/a",
        )

    recommended_resolution = _select_resolution(sweep, config)
    adata.obs["leiden"] = adata.obs[f"leiden_r{recommended_resolution}"].copy()
    adata.obs["leiden"] = adata.obs["leiden"].cat.rename_categories(
        {c: str(i) for i, c in enumerate(adata.obs["leiden"].cat.categories)}
    )

    final_sizes = adata.obs["leiden"].value_counts().to_dict()

    stats: dict[str, Any] = {
        "resolution_sweep": {str(res): s for res, s in sweep.items()},
        "recommended_resolution": recommended_resolution,
        "n_clusters_final": int(adata.obs["leiden"].nunique()),
        "cluster_sizes": {str(k): int(v) for k, v in final_sizes.items()},
        "small_cluster_cell_threshold": config.small_cluster_cell_threshold,
    }

    logger.info(
        "Clustering complete: resolution=%.2f recommended, %d final clusters",
        recommended_resolution, stats["n_clusters_final"],
    )

    return adata, stats


__all__ = ["run_clustering"]
