"""Shared fixtures for cellreset.grn tests."""

from __future__ import annotations

import numpy as np
import pandas as pd
import anndata as ad


def make_grn_adata(n_cells=200, n_genes=60, n_tfs=15, seed=0) -> ad.AnnData:
    """A tiny GRN-input-shaped AnnData: log1p-normalized X, var['is_tf']/var['source']."""

    rng = np.random.default_rng(seed)
    genes = [f"GENE{i}" for i in range(n_genes)]
    tf_flags = np.zeros(n_genes, dtype=bool)
    tf_flags[:n_tfs] = True

    X = rng.lognormal(mean=1.0, sigma=0.5, size=(n_cells, n_genes)).astype(np.float32)
    var = pd.DataFrame({"is_tf": tf_flags, "source": np.where(tf_flags, "integrated_raw_counts", "integrated_raw_counts")}, index=genes)
    obs = pd.DataFrame(index=[f"cell{i}" for i in range(n_cells)])
    obs["leiden"] = np.where(np.arange(n_cells) < n_cells // 2, "0", "1")
    obs["dataset_name"] = np.where(np.arange(n_cells) % 2 == 0, "ds_a", "ds_b")
    obs["treatment_class"] = "treatment_naive"
    obs["is_malignant"] = True

    return ad.AnnData(X=X, obs=obs, var=var)
