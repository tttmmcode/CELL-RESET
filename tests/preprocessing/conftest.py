"""
Shared fixtures for cellreset.preprocessing tests.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import anndata as ad


def make_synthetic_adata(
    n_cells: int = 200,
    n_genes: int = 300,
    dataset_name: str = "synthetic",
    source_hint: str | None = "GSEtest",
    seed: int = 0,
    lam: float = 1.5,
    include_mito_ribo: bool = True,
) -> ad.AnnData:
    """
    Build a small, realistic-shaped synthetic AnnData: Poisson counts,
    sparse, with MT-/RPS/RPL genes and cellreset_metadata attached
    (matching the Phase 1 output contract).
    """

    rng = np.random.default_rng(seed)

    genes = [f"GENE{i}" for i in range(n_genes)]
    if include_mito_ribo and n_genes >= 3:
        genes[0] = "MT-ND1"
        genes[1] = "RPS4"
        genes[2] = "RPL3"

    counts = rng.poisson(lam, size=(n_cells, n_genes)).astype(np.float32)
    X = sp.csr_matrix(counts)

    adata = ad.AnnData(X=X)
    adata.var_names = genes
    adata.obs_names = [f"{dataset_name}_cell{i}" for i in range(n_cells)]
    adata.uns["cellreset_metadata"] = {
        "dataset_name": dataset_name,
        "source_hint": source_hint,
        "category": "single_cell",
        "cells": n_cells,
        "genes": n_genes,
    }

    return adata
