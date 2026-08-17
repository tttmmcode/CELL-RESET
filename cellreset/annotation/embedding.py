"""
CELL-RESET v8.0
================

embedding.py

Part 4 of the Phase 3 checklist: UMAP embedding on top of the
neighbor graph built from the Harmony-corrected PCA. Also verifies
that batch correction survives into the 2D embedding (i.e. that
`dataset_name`/`batch` do not dominate UMAP structure) -- see
`batch_mixing_check` below and Part 4's "verify Harmony correction
remains successful" requirement.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import scanpy as sc
from sklearn.metrics import silhouette_score

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import EmbeddingError
from .types import UMAPConfig

logger = logging.getLogger(__name__)

_MAX_CELLS_FOR_SILHOUETTE = 5000
_SILHOUETTE_RANDOM_STATE = 0


def compute_umap(
    adata: "AnnData",
    config: UMAPConfig | None = None,
) -> tuple["AnnData", dict[str, Any]]:
    """
    Computes UMAP from the already-built neighbor graph. Operates in
    place (matches scanpy convention) and returns `(adata, stats)`.
    """

    config = config or UMAPConfig()

    if "neighbors" not in adata.uns:
        raise EmbeddingError("adata.uns['neighbors'] not found -- run compute_neighbor_graph() first.")

    try:
        sc.tl.umap(adata, min_dist=config.min_dist, spread=config.spread, random_state=config.random_state)
    except Exception as exc:
        raise EmbeddingError(f"UMAP computation failed: {exc}") from exc

    coords = adata.obsm["X_umap"]
    has_nan = bool(np.isnan(coords).any())
    has_inf = bool(np.isinf(coords).any())
    if has_nan or has_inf:
        raise EmbeddingError(f"UMAP produced non-finite coordinates (NaN={has_nan}, Inf={has_inf}).")

    batch_check = batch_mixing_check(adata)

    stats: dict[str, Any] = {
        "min_dist": config.min_dist,
        "spread": config.spread,
        "shape": list(coords.shape),
        "has_nan": has_nan,
        "has_inf": has_inf,
        "batch_mixing_check": batch_check,
    }

    logger.info(
        "UMAP computed: %d cells, batch silhouette in UMAP space = %.4f (near 0 = well mixed)",
        adata.n_obs, batch_check.get("umap_batch_silhouette", float("nan")),
    )

    return adata, stats


def batch_mixing_check(adata: "AnnData", batch_key: str = "dataset_name") -> dict[str, Any]:
    """
    Part 4's "verify Harmony correction remains successful" check: batch
    silhouette computed directly on the final 2D UMAP embedding (same
    near-zero-is-good convention as preprocessing/batch_correction.py's
    PCA-space check, now confirming the correction survives embedding).
    """

    if "X_umap" not in adata.obsm or batch_key not in adata.obs.columns:
        return {"computed": False, "reason": "missing X_umap or batch_key column"}

    batch_labels = adata.obs[batch_key].to_numpy()
    n_labels = len(np.unique(batch_labels))
    if n_labels < 2 or adata.n_obs < n_labels + 1:
        return {"computed": False, "reason": "single batch or too few cells"}

    embedding = adata.obsm["X_umap"]
    labels = batch_labels
    if embedding.shape[0] > _MAX_CELLS_FOR_SILHOUETTE:
        rng = np.random.default_rng(_SILHOUETTE_RANDOM_STATE)
        idx = rng.choice(embedding.shape[0], size=_MAX_CELLS_FOR_SILHOUETTE, replace=False)
        idx.sort()
        embedding = embedding[idx]
        labels = labels[idx]

    try:
        score = float(silhouette_score(embedding, labels))
    except Exception as exc:
        return {"computed": False, "reason": str(exc)}

    return {"computed": True, "umap_batch_silhouette": score, "well_mixed": abs(score) < 0.25}


__all__ = ["compute_umap", "batch_mixing_check"]
