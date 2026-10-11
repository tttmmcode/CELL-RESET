"""
Regression test for DEF-001's highest-impact instance:
validation/pipeline.py's _run_pseudobulk_suite selected the focal
cluster for the main pseudobulk DE comparison
(`cluster{focal_cluster}_vs_other_malignant`) using an all-cells mean
resistance_score, not malignant-only -- meaning the headline
differential-expression result could, in principle, be computed on the
wrong cluster. This test constructs a scenario where the two
definitions disagree and asserts the malignant-only one wins.

Replicate counts are deliberately small (pydeseq2 DE itself will skip
rather than run -- see pseudobulk.py's min_replicates_per_group
handling), since this test is only about focal-cluster SELECTION, not
about DE significance.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import anndata as ad

from cellreset.validation.pipeline import _run_pseudobulk_suite
from cellreset.validation.types import ValidationConfig


def _make_divergent_pseudobulk_adata() -> "ad.AnnData":
    """
    Cluster "0": 2 malignant cells (resistance_score=0.1) spread across
    2 datasets + 8 non-malignant cells (resistance_score=0.9) ->
    all-cells mean = 0.74. Cluster "1": 10 malignant cells
    (resistance_score=0.5) across 5 datasets -> both means = 0.5.
    The pre-fix code picks cluster "0" as focal; the fix must pick "1".
    """
    n_genes = 6
    var = pd.DataFrame(index=[f"GENE{i}" for i in range(n_genes)])

    rows = []
    records = []

    # min_cells_per_pseudosample defaults to 10 -- each (dataset_name,
    # leiden) pseudo-sample below needs >=10 cells to survive
    # build_pseudobulk's aggregation threshold.
    def add_dataset(dataset, leiden, is_malignant, resistance_score, treatment_class, n_cells=10):
        for _ in range(n_cells):
            rows.append(np.full(n_genes, 5, dtype=np.float32))
            records.append({
                "dataset_name": dataset, "leiden": leiden, "is_malignant": is_malignant,
                "resistance_score": resistance_score, "treatment_class": treatment_class,
                "treatment": "none", "cell_line": dataset, "sclc_subtype": "SCLC-A",
                "resistance_class": "non_malignant",
            })

    # Cluster "0": 2 malignant datasets, 8 non-malignant datasets.
    for i in range(2):
        add_dataset(f"ds_mal0_{i}", "0", True, 0.1, "treatment_naive")
    for i in range(8):
        add_dataset(f"ds_nonmal0_{i}", "0", False, 0.9, "treatment_naive")

    # Cluster "1": 5 malignant datasets.
    for i in range(5):
        add_dataset(f"ds_mal1_{i}", "1", True, 0.5, "treatment_naive")

    obs = pd.DataFrame.from_records(records)
    obs.index = [f"cell{i}" for i in range(len(records))]
    obs["leiden"] = pd.Categorical(obs["leiden"])

    X = np.vstack(rows)
    adata = ad.AnnData(X=X.copy(), obs=obs, var=var)
    adata.layers["counts"] = X.copy()
    return adata


def test_run_pseudobulk_suite_focal_cluster_is_malignant_only_argmax():
    adata = _make_divergent_pseudobulk_adata()

    buggy_all_cells_pick = str(
        adata.obs.groupby("leiden", observed=True)["resistance_score"].mean().idxmax()
    )
    assert buggy_all_cells_pick == "0", "fixture is not adversarial -- test is not exercising the bug"

    result = _run_pseudobulk_suite(adata, ValidationConfig())
    assert result["focal_cluster"] == "1"
