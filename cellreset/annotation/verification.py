"""
CELL-RESET v8.0
================

verification.py

Part 1 of the Phase 3 checklist: verify Phase 2's integrated output is
structurally valid before any annotation work begins. This is a hard
gate -- pipeline.py raises InputValidationError and aborts immediately
if this fails, rather than proceeding on possibly-corrupted input.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import scipy.sparse as sp

if TYPE_CHECKING:
    from anndata import AnnData

logger = logging.getLogger(__name__)

REQUIRED_OBSM = ("X_pca", "X_pca_harmony")
REQUIRED_OBS_COLUMNS = (
    "dataset_name", "batch", "source_hint", "category",
    "total_counts", "n_genes_by_counts", "pct_counts_mt",
)
REQUIRED_LAYERS = ("counts",)
REQUIRED_UNS = ("cellreset_provenance", "cellreset_integration")


def verify_integrated_dataset(adata: "AnnData") -> dict[str, Any]:
    """
    Structural verification of Phase 2's integrated.h5ad: embeddings,
    metadata, provenance, and batch-correction sanity. Returns a dict
    with `is_valid`, `errors`, and a `checks` dict of every individual
    check performed (for the Part 1 report).
    """

    checks: dict[str, Any] = {}
    errors: list[str] = []

    checks["n_cells"] = int(adata.n_obs)
    checks["n_genes"] = int(adata.n_vars)
    if adata.n_obs == 0:
        errors.append("Integrated object has zero cells.")
    if adata.n_vars == 0:
        errors.append("Integrated object has zero genes.")

    for key in REQUIRED_OBSM:
        present = key in adata.obsm
        checks[f"has_obsm_{key}"] = present
        if not present:
            errors.append(f"Missing adata.obsm['{key}'].")

    for col in REQUIRED_OBS_COLUMNS:
        present = col in adata.obs.columns
        checks[f"has_obs_{col}"] = present
        if not present:
            errors.append(f"Missing adata.obs['{col}'].")

    for layer in REQUIRED_LAYERS:
        present = layer in adata.layers
        checks[f"has_layer_{layer}"] = present
        if not present:
            errors.append(f"Missing adata.layers['{layer}'].")

    for key in REQUIRED_UNS:
        present = key in adata.uns
        checks[f"has_uns_{key}"] = present
        if not present:
            errors.append(f"Missing adata.uns['{key}'].")

    checks["has_hvg_flag"] = "highly_variable" in adata.var.columns
    n_hvg = int(adata.var["highly_variable"].sum()) if checks["has_hvg_flag"] else 0
    checks["n_hvg"] = n_hvg
    if not checks["has_hvg_flag"]:
        errors.append("Missing adata.var['highly_variable'].")
    elif n_hvg == 0:
        errors.append("Zero highly-variable genes flagged.")

    X = adata.X
    Xd = X.data if sp.issparse(X) else np.asarray(X)
    has_nan = bool(np.isnan(Xd).any()) if Xd.size else False
    has_inf = bool(np.isinf(Xd).any()) if Xd.size else False
    checks["X_has_nan"] = has_nan
    checks["X_has_inf"] = has_inf
    if has_nan:
        errors.append("adata.X contains NaN values.")
    if has_inf:
        errors.append("adata.X contains Inf values.")

    n_datasets = int(adata.obs["dataset_name"].nunique()) if "dataset_name" in adata.obs.columns else 0
    checks["n_datasets"] = n_datasets
    if n_datasets == 0:
        errors.append("adata.obs['dataset_name'] has no distinct values.")

    if checks.get("has_obsm_X_pca") and checks.get("has_obsm_X_pca_harmony"):
        pca = adata.obsm["X_pca"]
        harmony = adata.obsm["X_pca_harmony"]
        same_shape = pca.shape == harmony.shape
        checks["harmony_shape_matches_pca"] = same_shape
        if not same_shape:
            errors.append(f"X_pca shape {pca.shape} != X_pca_harmony shape {harmony.shape}.")
        elif n_datasets > 1:
            max_diff = float(np.max(np.abs(pca - harmony)))
            checks["harmony_pca_max_diff"] = max_diff
            if max_diff < 1e-9:
                errors.append(
                    "X_pca_harmony is numerically identical to X_pca with multiple batches present "
                    "-- Harmony batch correction does not appear to have run."
                )

    is_valid = len(errors) == 0

    if is_valid:
        logger.info(
            "Phase 2 input verification PASSED: %d cells x %d genes, %d datasets, %d HVGs.",
            checks["n_cells"], checks["n_genes"], n_datasets, n_hvg,
        )
    else:
        logger.error("Phase 2 input verification FAILED: %s", errors)

    return {"is_valid": is_valid, "errors": errors, "checks": checks}


__all__ = ["verify_integrated_dataset", "REQUIRED_OBSM", "REQUIRED_OBS_COLUMNS", "REQUIRED_LAYERS", "REQUIRED_UNS"]
