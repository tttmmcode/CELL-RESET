"""
Shared fixtures for cellreset.annotation tests.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad

from cellreset.annotation.types import ALL_MARKER_GENES


def make_integrated_adata(
    n_cells: int = 300,
    n_genes: int = 150,
    n_datasets: int = 3,
    n_hvg: int = 60,
    n_pcs: int = 10,
    seed: int = 0,
) -> ad.AnnData:
    """
    Builds a synthetic AnnData shaped exactly like Phase 2's
    integrated.h5ad: log-normalized X, layers["counts"], the obs/var/uns/
    obsm structure verification.py and every downstream Phase 3 module
    expects. Cell barcodes follow Phase 2's
    f"{original_barcode}-{dataset_name}" convention so marker_expression
    tests can exercise the real matching logic.
    """

    rng = np.random.default_rng(seed)
    genes = [f"GENE{i}" for i in range(n_genes)]

    counts = rng.poisson(2.0, size=(n_cells, n_genes)).astype(np.float32)
    counts[counts.sum(axis=1) == 0, 0] = 1  # guard against all-zero rows

    dataset_names = [f"dataset_{i}" for i in range(n_datasets)]
    dataset_assignment = np.array([dataset_names[i % n_datasets] for i in range(n_cells)])

    barcodes = [f"cell{i}-{dataset_assignment[i]}" for i in range(n_cells)]

    total_counts = counts.sum(axis=1)
    obs = pd.DataFrame(
        {
            "dataset_name": dataset_assignment,
            "batch": dataset_assignment,
            "source_hint": "GSE_test",
            "category": "single_cell",
            "total_counts": total_counts,
            "n_genes_by_counts": (counts > 0).sum(axis=1),
            "pct_counts_mt": rng.uniform(0, 5, n_cells),
        },
        index=barcodes,
    )

    hvg_flags = np.zeros(n_genes, dtype=bool)
    hvg_flags[: min(n_hvg, n_genes)] = True
    var = pd.DataFrame({"highly_variable": hvg_flags}, index=genes)

    size_factor = np.median(total_counts) / np.where(total_counts == 0, 1, total_counts)
    log_X = np.log1p(counts * size_factor[:, None]).astype(np.float32)

    adata = ad.AnnData(X=sp.csr_matrix(log_X), obs=obs, var=var)
    adata.layers["counts"] = sp.csr_matrix(counts)

    pca = rng.normal(size=(n_cells, n_pcs)).astype(np.float32)
    adata.obsm["X_pca"] = pca
    adata.obsm["X_pca_harmony"] = pca + rng.normal(scale=0.05, size=pca.shape).astype(np.float32)

    adata.uns["cellreset_provenance"] = {name: {"dataset_name": name} for name in dataset_names}
    adata.uns["cellreset_integration"] = {"n_datasets": n_datasets, "n_cells_total": n_cells}

    return adata


def write_synthetic_phase1_outputs(single_cell_dir, integrated: ad.AnnData, extra_genes=ALL_MARKER_GENES, seed: int = 1):
    """
    Writes one Phase 1-shaped raw h5ad per dataset in `integrated` under
    `single_cell_dir`, containing the same cells (recovered from the
    f"{barcode}-{dataset_name}" obs_names convention) plus `extra_genes`
    with controllable random expression -- what marker_expression.py
    reads from in the real pipeline.
    """

    rng = np.random.default_rng(seed)
    single_cell_dir.mkdir(parents=True, exist_ok=True)

    dataset_names = pd.unique(integrated.obs["dataset_name"])
    written = {}

    for dataset_name in dataset_names:
        mask = integrated.obs["dataset_name"] == dataset_name
        suffix = f"-{dataset_name}"
        original_barcodes = [name[: -len(suffix)] for name in integrated.obs_names[mask]]

        n_cells = len(original_barcodes)
        all_genes = list(integrated.var_names) + list(extra_genes)
        counts = rng.poisson(1.5, size=(n_cells, len(all_genes))).astype(np.float32)

        raw = ad.AnnData(X=sp.csr_matrix(counts))
        raw.obs_names = original_barcodes
        raw.var_names = all_genes

        path = single_cell_dir / f"{dataset_name}.h5ad"
        raw.write_h5ad(path)
        written[dataset_name] = path

    return written
