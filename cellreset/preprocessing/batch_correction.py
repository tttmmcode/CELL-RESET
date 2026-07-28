"""
CELL-RESET v8.0
================

batch_correction.py

Batch correction for the integrated multi-dataset object.

Method choice: Harmony only (via harmonypy, through scanpy's
sc.external.pp.harmony_integrate). Harmony is a stable, widely-used,
pure-Python PCA-space correction method with a single well-understood
knob (the batch key) and no compiled/native dependencies beyond what
scanpy already requires. Scanorama and BBKNN were intentionally not
added: they would be a second and third code path solving the same
problem with heavier dependencies, which is exactly the kind of
unnecessary complexity this phase's instructions call out to avoid.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import scanpy as sc
from sklearn.metrics import silhouette_score

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import BatchCorrectionError
from .types import BatchCorrectionConfig

logger = logging.getLogger(__name__)

# Silhouette score on a random subsample -- exact pairwise distances over
# every cell would be O(n^2) and unnecessary for a diagnostic metric.
_MAX_CELLS_FOR_SILHOUETTE = 5000
_SILHOUETTE_RANDOM_STATE = 0


def _batch_silhouette(embedding: np.ndarray, batch_labels: np.ndarray) -> float | None:
    """
    Average silhouette score of cells w.r.t. their batch label in a given
    embedding. Values near 0 indicate batches are well mixed (good);
    values near +/-1 indicate strong batch separation (bad). Returns None
    if it can't be computed (e.g. a single batch, or too few cells).
    """

    n_labels = len(np.unique(batch_labels))

    if n_labels < 2 or embedding.shape[0] < n_labels + 1:
        return None

    rng = np.random.default_rng(_SILHOUETTE_RANDOM_STATE)

    if embedding.shape[0] > _MAX_CELLS_FOR_SILHOUETTE:
        idx = rng.choice(embedding.shape[0], size=_MAX_CELLS_FOR_SILHOUETTE, replace=False)
        idx.sort()
        embedding = embedding[idx]
        batch_labels = batch_labels[idx]

    try:
        return float(silhouette_score(embedding, batch_labels))
    except Exception as exc:
        logger.warning("Could not compute batch silhouette score: %s", exc)
        return None


def run_batch_correction(
    adata: "AnnData",
    config: BatchCorrectionConfig | None = None,
) -> tuple["AnnData", dict[str, Any]]:
    """
    Run Harmony batch correction on `adata.obsm["X_pca"]`, writing the
    corrected embedding to `adata.obsm["X_pca_harmony"]`.

    Requires PCA (`adata.obsm["X_pca"]`) to already be computed -- see
    pipeline.py, which computes PCA on an HVG-subset copy and attaches
    the resulting embedding back onto the full-gene-set AnnData before
    calling this function.

    Returns the same AnnData object (modified in place, matching
    scanpy's own convention for embedding-producing functions) plus a
    stats dict with pre/post batch-mixing silhouette scores.
    """

    config = config or BatchCorrectionConfig()

    if "X_pca" not in adata.obsm:
        raise BatchCorrectionError("run_batch_correction() requires adata.obsm['X_pca'] to already exist.")

    if config.batch_key not in adata.obs.columns:
        raise BatchCorrectionError(f"Batch key '{config.batch_key}' not found in adata.obs.")

    batch_labels = adata.obs[config.batch_key].to_numpy()
    n_batches = len(np.unique(batch_labels))

    if config.method == "none" or n_batches < 2:
        logger.info(
            "Skipping batch correction (method=%s, n_batches=%d)",
            config.method,
            n_batches,
        )
        return adata, {
            "method": "none",
            "n_batches": n_batches,
            "reason": "single batch or method disabled",
        }

    if config.method != "harmony":
        raise BatchCorrectionError(f"Unsupported batch correction method: {config.method!r}")

    pre_silhouette = _batch_silhouette(adata.obsm["X_pca"], batch_labels)

    try:
        sc.external.pp.harmony_integrate(adata, key=config.batch_key, basis="X_pca", adjusted_basis="X_pca_harmony")
    except Exception as exc:
        raise BatchCorrectionError(f"Harmony batch correction failed: {exc}") from exc

    post_silhouette = _batch_silhouette(adata.obsm["X_pca_harmony"], batch_labels)

    stats = {
        "method": "harmony",
        "batch_key": config.batch_key,
        "n_batches": n_batches,
        "n_pcs": adata.obsm["X_pca"].shape[1],
        "pre_correction_batch_silhouette": pre_silhouette,
        "post_correction_batch_silhouette": post_silhouette,
    }

    logger.info(
        "Harmony batch correction complete: %d batches, silhouette %.4f -> %.4f",
        n_batches,
        pre_silhouette if pre_silhouette is not None else float("nan"),
        post_silhouette if post_silhouette is not None else float("nan"),
    )

    return adata, stats


__all__ = ["run_batch_correction"]
