import numpy as np
import pytest

from cellreset.validation.exceptions import PseudobulkError
from cellreset.validation.pseudobulk import build_pseudobulk, run_pseudobulk_de
from cellreset.validation.types import PseudobulkConfig

from .conftest import make_pseudobulk_ready_adata


def test_build_pseudobulk_sums_counts_correctly():
    adata = make_pseudobulk_ready_adata(n_samples=4, n_cells_per_sample=5, n_genes=3, seed=1)
    config = PseudobulkConfig(min_cells_per_pseudosample=1)

    pb = build_pseudobulk(adata, ["dataset_name"], config)

    assert pb.n_obs == 4
    for sample in adata.obs["dataset_name"].unique():
        expected = np.asarray(adata[adata.obs["dataset_name"] == sample].layers["counts"]).sum(axis=0)
        actual = np.asarray(pb[pb.obs_names == sample].layers["counts"]).ravel()
        np.testing.assert_allclose(actual, expected)


def test_build_pseudobulk_drops_small_groups():
    adata = make_pseudobulk_ready_adata(n_samples=3, n_cells_per_sample=5, n_genes=3, seed=2)
    config = PseudobulkConfig(min_cells_per_pseudosample=100)  # nothing clears this

    with pytest.raises(PseudobulkError):
        build_pseudobulk(adata, ["dataset_name"], config)


def test_build_pseudobulk_requires_sample_key_in_group_keys():
    adata = make_pseudobulk_ready_adata(n_samples=3, seed=3)
    config = PseudobulkConfig(sample_key="dataset_name")

    with pytest.raises(PseudobulkError):
        build_pseudobulk(adata, ["leiden"], config)  # missing the sample key


def test_run_pseudobulk_de_recovers_known_effect():
    # TEST 5: cells within a sample are correlated (shared per-sample
    # baseline rate); samples differ systematically on effect_genes.
    # The pseudobulk DE pipeline must recover this at the sample level.
    adata = make_pseudobulk_ready_adata(
        n_samples=10, n_cells_per_sample=40, n_genes=15, effect_genes=(0, 1, 2), effect_size=4.0, seed=7,
    )
    config = PseudobulkConfig(min_cells_per_pseudosample=1, min_replicates_per_group=3)

    pb = build_pseudobulk(adata, ["dataset_name"], config)
    results, stats = run_pseudobulk_de(pb, "condition", "B", "A", config)

    assert stats["skipped"] is False
    assert stats["n_replicates_a"] == 5 and stats["n_replicates_b"] == 5

    for effect_gene in ("GENE0", "GENE1", "GENE2"):
        assert effect_gene in results.index
        row = results.loc[effect_gene]
        assert row["padj"] < 0.05, f"{effect_gene} should be significant, got padj={row['padj']}"
        assert row["log2FoldChange"] > 0, f"{effect_gene} should be up in B, got log2FC={row['log2FoldChange']}"

    # A gene with no simulated effect should not be forced significant.
    unaffected = results.loc["GENE10"]
    assert not (unaffected["padj"] < 0.05 and abs(unaffected["log2FoldChange"]) > 1.0)


def test_run_pseudobulk_de_skips_when_too_few_replicates():
    adata = make_pseudobulk_ready_adata(n_samples=4, n_cells_per_sample=10, n_genes=5, seed=9)
    config = PseudobulkConfig(min_cells_per_pseudosample=1, min_replicates_per_group=3)

    pb = build_pseudobulk(adata, ["dataset_name"], config)
    results, stats = run_pseudobulk_de(pb, "condition", "B", "A", config)  # only 2 reps per side

    assert stats["skipped"] is True
    assert results.empty
