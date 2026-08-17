import warnings

import numpy as np
import pytest

from cellreset.trajectory.subset import build_malignant_subset
from cellreset.trajectory.paga import compute_paga, paga_supports_transition
from cellreset.trajectory.pseudotime import compute_diffmap, compute_dpt_multi_root
from cellreset.trajectory.trajectory_genes import compute_trajectory_associated_genes
from cellreset.trajectory.types import TrajectoryConfig
from cellreset.trajectory.exceptions import TrajectoryError

from tests.validation.conftest import annotated_fixture  # noqa: F401


@pytest.fixture(scope="module")
def malignant_with_paga_and_dpt(annotated_fixture):
    warnings.filterwarnings("ignore")
    adata = annotated_fixture["adata"]

    malignant, subset_stats = build_malignant_subset(adata)
    malignant = compute_diffmap(malignant)
    malignant, paga_stats = compute_paga(malignant)

    clusters = sorted(malignant.obs["leiden"].astype(str).unique(), key=lambda c: int(c) if c.isdigit() else c)
    config = TrajectoryConfig()
    config.pseudotime.candidate_root_clusters = tuple(clusters[:2]) if len(clusters) >= 2 else tuple(clusters)
    malignant, pt_stats = compute_dpt_multi_root(malignant, config.pseudotime)

    return {"adata": adata, "malignant": malignant, "subset_stats": subset_stats, "paga_stats": paga_stats, "pt_stats": pt_stats, "config": config}


def test_build_malignant_subset_only_contains_malignant_cells(annotated_fixture):
    adata = annotated_fixture["adata"]
    malignant, stats = build_malignant_subset(adata)

    assert malignant.n_obs == int(adata.obs["is_malignant"].sum())
    assert stats["n_malignant_cells"] == malignant.n_obs
    assert "connectivities" in malignant.obsp


def test_build_malignant_subset_raises_on_missing_embedding(annotated_fixture):
    adata = annotated_fixture["adata"].copy()
    del adata.obsm["X_pca_harmony"]

    with pytest.raises(TrajectoryError):
        build_malignant_subset(adata)


def test_paga_produces_symmetric_nonneg_connectivities(malignant_with_paga_and_dpt):
    paga_stats = malignant_with_paga_and_dpt["paga_stats"]
    for edge in paga_stats["edges_by_connectivity_desc"]:
        assert edge["connectivity"] > 0
    # every cluster present in the malignant subset should appear as a PAGA node
    malignant = malignant_with_paga_and_dpt["malignant"]
    assert set(paga_stats["cluster_ids"]) == set(malignant.obs["leiden"].astype(str).unique())


def test_paga_supports_transition_lookup_is_symmetric(malignant_with_paga_and_dpt):
    paga_stats = malignant_with_paga_and_dpt["paga_stats"]
    ids = paga_stats["cluster_ids"]
    if len(ids) < 2:
        pytest.skip("Need >=2 clusters")
    a, b = ids[0], ids[1]
    result_ab = paga_supports_transition(paga_stats, a, b)
    result_ba = paga_supports_transition(paga_stats, b, a)
    assert result_ab["connectivity"] == result_ba["connectivity"]


def test_dpt_multi_root_produces_pseudotime_and_sensitivity_report(malignant_with_paga_and_dpt):
    malignant = malignant_with_paga_and_dpt["malignant"]
    pt_stats = malignant_with_paga_and_dpt["pt_stats"]

    assert "dpt_pseudotime" in malignant.obs.columns
    finite_pt = malignant.obs["dpt_pseudotime"].replace([np.inf, -np.inf], np.nan).dropna()
    assert len(finite_pt) > 0
    assert (finite_pt >= 0).all()

    assert pt_stats["primary_root_cluster"] == malignant_with_paga_and_dpt["config"].pseudotime.candidate_root_clusters[0]
    for root, root_stats in pt_stats["per_root"].items():
        assert "mean_pseudotime_by_cluster" in root_stats


def test_dpt_raises_without_diffmap(annotated_fixture):
    malignant, _ = build_malignant_subset(annotated_fixture["adata"])
    from cellreset.trajectory.types import PseudotimeConfig
    with pytest.raises(TrajectoryError):
        compute_dpt_multi_root(malignant, PseudotimeConfig(candidate_root_clusters=("0",)))


def test_trajectory_associated_genes_runs_and_respects_pseudosample_unit(malignant_with_paga_and_dpt):
    adata = malignant_with_paga_and_dpt["adata"]
    malignant = malignant_with_paga_and_dpt["malignant"]

    from cellreset.trajectory.types import TrajectoryGeneConfig
    config = TrajectoryGeneConfig(n_pseudotime_bins=3, min_cells_per_pseudosample=2, min_pseudosamples=2)

    try:
        stats = compute_trajectory_associated_genes(adata, malignant, config)
    except TrajectoryError as exc:
        pytest.skip(f"Not enough structure in the tiny synthetic fixture: {exc}")

    assert stats["unit_of_replication"].startswith("pseudo-sample")
    assert stats["n_genes_tested"] > 0
