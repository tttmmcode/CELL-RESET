"""
Shared fixtures for cellreset.validation tests.

Builds a real (small, synthetic) Phase 3 annotated output by running
the actual annotation pipeline end-to-end -- this exercises the real
schema (score_* columns, resistance_score, treatment_class, etc.)
rather than hand-crafting a partial mock that could silently drift out
of sync with cellreset.annotation's real output shape.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import pytest
import anndata as ad

from cellreset.annotation.marker_expression import load_marker_expression
from cellreset.annotation.pipeline import run_annotation_pipeline
from cellreset.annotation.types import ALL_MARKER_GENES

from tests.annotation.conftest import make_integrated_adata, write_synthetic_phase1_outputs


@pytest.fixture(scope="module")
def annotated_fixture(tmp_path_factory):
    warnings.filterwarnings("ignore")

    tmp_path = tmp_path_factory.mktemp("validation_fixture")

    # 6 "samples" so pseudobulk comparisons have enough replicates to
    # actually run (min_replicates_per_group defaults to 3 per side).
    adata = make_integrated_adata(n_cells=900, n_genes=140, n_datasets=6, n_hvg=70, n_pcs=15)
    input_path = tmp_path / "input" / "integrated.h5ad"
    input_path.parent.mkdir(parents=True)
    adata.write_h5ad(input_path)

    single_cell_dir = tmp_path / "single_cell"
    write_synthetic_phase1_outputs(single_cell_dir, adata)

    summary = run_annotation_pipeline(
        input_path=input_path,
        output_dir=tmp_path / "annotated",
        figures_dir=tmp_path / "figures",
        reports_dir=tmp_path / "reports",
        single_cell_dir=single_cell_dir,
    )

    annotated = ad.read_h5ad(summary["annotated_output"])
    marker_adata, _ = load_marker_expression(annotated, ALL_MARKER_GENES, single_cell_dir)

    return {"adata": annotated, "marker_adata": marker_adata, "single_cell_dir": single_cell_dir, "tmp_path": tmp_path}


def make_pseudobulk_ready_adata(n_samples=8, n_cells_per_sample=30, n_genes=20, effect_genes=(0, 1, 2), effect_size=3.0, seed=0):
    """
    Synthetic AnnData shaped for pseudobulk testing (TEST 5's explicit
    request): cells within the same sample are correlated (share one
    sample-level random effect per gene), and two sample-level
    conditions ("A"/"B") differ systematically on `effect_genes` --
    the pseudobulk DE pipeline must recover this known difference.
    """

    rng = np.random.default_rng(seed)
    genes = [f"GENE{i}" for i in range(n_genes)]
    sample_names = [f"sample_{i}" for i in range(n_samples)]
    conditions = ["A" if i % 2 == 0 else "B" for i in range(n_samples)]

    rows = []
    obs_records = []
    for s_idx, (sample, cond) in enumerate(zip(sample_names, conditions)):
        base_rate = rng.uniform(2.0, 5.0, size=n_genes)  # per-sample baseline (correlates cells within a sample)
        if cond == "B":
            for g in effect_genes:
                base_rate[g] *= effect_size
        for c in range(n_cells_per_sample):
            counts = rng.poisson(base_rate)
            rows.append(counts)
            obs_records.append({"dataset_name": sample, "condition": cond, "leiden": "0"})

    X = np.vstack(rows).astype(np.float32)
    obs = pd.DataFrame.from_records(obs_records)
    obs.index = [f"cell{i}" for i in range(len(obs_records))]
    var = pd.DataFrame(index=genes)

    adata = ad.AnnData(X=X.copy(), obs=obs, var=var)
    adata.layers["counts"] = X.copy()
    adata.obs["is_malignant"] = True

    return adata
