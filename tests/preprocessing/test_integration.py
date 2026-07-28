import pytest

from cellreset.preprocessing.integration import harmonize_gene_space, integrate_datasets
from cellreset.preprocessing.exceptions import IntegrationError

from .conftest import make_synthetic_adata


def test_harmonize_gene_space_intersects_and_sorts_deterministically():
    a = make_synthetic_adata(n_cells=10, n_genes=5, dataset_name="a", seed=1)
    b = make_synthetic_adata(n_cells=10, n_genes=5, dataset_name="b", seed=2)
    # b has a different (but overlapping) gene set
    b.var_names = ["GENE1", "GENE2", "GENE3", "EXTRA1", "EXTRA2"]

    harmonized, stats = harmonize_gene_space([a, b], ["a", "b"])

    expected_common = sorted(set(a.var_names) & set(b.var_names))
    assert list(harmonized[0].var_names) == expected_common
    assert list(harmonized[1].var_names) == expected_common
    assert stats["n_common_genes"] == len(expected_common)


def test_harmonize_gene_space_raises_on_disjoint_gene_sets():
    a = make_synthetic_adata(n_cells=5, n_genes=3, dataset_name="a")
    a.var_names = ["ONLY_A_1", "ONLY_A_2", "ONLY_A_3"]
    b = make_synthetic_adata(n_cells=5, n_genes=3, dataset_name="b")
    b.var_names = ["ONLY_B_1", "ONLY_B_2", "ONLY_B_3"]

    with pytest.raises(IntegrationError):
        harmonize_gene_space([a, b], ["a", "b"])


def test_integrate_datasets_preserves_provenance_and_labels():
    a = make_synthetic_adata(n_cells=10, n_genes=8, dataset_name="ds_a", source_hint="GSE_A", seed=1)
    b = make_synthetic_adata(n_cells=15, n_genes=8, dataset_name="ds_b", source_hint="GSE_B", seed=2)

    harmonized, _ = harmonize_gene_space([a, b], ["ds_a", "ds_b"])
    integrated, stats = integrate_datasets(
        harmonized, ["ds_a", "ds_b"], ["GSE_A", "GSE_B"], ["single_cell", "single_cell"],
    )

    assert integrated.n_obs == 25
    assert set(integrated.obs["dataset_name"].unique()) == {"ds_a", "ds_b"}
    assert set(integrated.obs["source_hint"].unique()) == {"GSE_A", "GSE_B"}
    assert set(integrated.obs["batch"].unique()) == {"ds_a", "ds_b"}

    # IMPORTANT: anndata.concat() drops .uns by default -- this asserts
    # that per-dataset provenance survived integration explicitly.
    assert "cellreset_provenance" in integrated.uns
    assert set(integrated.uns["cellreset_provenance"].keys()) == {"ds_a", "ds_b"}
    assert integrated.uns["cellreset_provenance"]["ds_a"]["dataset_name"] == "ds_a"

    assert stats["n_cells_total"] == 25
    assert stats["cells_per_dataset"] == {"ds_a": 10, "ds_b": 15}


def test_integrate_datasets_deduplicates_colliding_obs_names():
    # Both datasets independently name their cells "cell0".."cell9" --
    # a real risk since barcode names can repeat across samples.
    a = make_synthetic_adata(n_cells=5, n_genes=6, dataset_name="ds_a", seed=1)
    b = make_synthetic_adata(n_cells=5, n_genes=6, dataset_name="ds_b", seed=2)
    a.obs_names = [f"cell{i}" for i in range(5)]
    b.obs_names = [f"cell{i}" for i in range(5)]

    harmonized, _ = harmonize_gene_space([a, b], ["ds_a", "ds_b"])
    integrated, _ = integrate_datasets(harmonized, ["ds_a", "ds_b"], ["h1", "h2"])

    assert integrated.n_obs == 10
    assert integrated.obs_names.is_unique


def test_integrate_datasets_raises_on_empty_input():
    with pytest.raises(IntegrationError):
        integrate_datasets([], [], [])
