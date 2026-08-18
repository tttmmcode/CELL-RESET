import numpy as np
import pytest

from cellreset.grn.gene_panel import build_grn_input_matrix
from cellreset.grn.types import GenePanelConfig

from tests.annotation.conftest import make_integrated_adata, write_synthetic_phase1_outputs


def test_build_grn_input_matrix_splits_tfs_by_provenance(tmp_path, monkeypatch):
    adata = make_integrated_adata(n_cells=120, n_genes=50, n_datasets=3, n_hvg=20)
    # GENE0/GENE1 are already in the integrated matrix; TF_ONLY_1/2 are
    # only in Phase 1 raw output; NOT_ANYWHERE is in neither.
    single_cell_dir = tmp_path / "single_cell"
    write_synthetic_phase1_outputs(single_cell_dir, adata, extra_genes=("TF_ONLY_1", "TF_ONLY_2"))

    fake_tf_panel = ["GENE0", "GENE1", "TF_ONLY_1", "TF_ONLY_2", "NOT_ANYWHERE"]
    monkeypatch.setattr("cellreset.grn.gene_panel.load_tf_panel", lambda *a, **k: fake_tf_panel)

    grn_adata, stats = build_grn_input_matrix(adata, single_cell_dir=single_cell_dir, config=GenePanelConfig())

    # Already-integrated TFs present, with correct provenance tag.
    assert "GENE0" in grn_adata.var_names and "GENE1" in grn_adata.var_names
    assert grn_adata.var.loc["GENE0", "source"] == "integrated_raw_counts"
    assert grn_adata.var.loc["GENE0", "is_tf"] == True  # noqa: E712

    # Recovered-from-raw TFs present, with correct provenance tag.
    assert "TF_ONLY_1" in grn_adata.var_names
    assert grn_adata.var.loc["TF_ONLY_1", "source"] == "phase1_raw_recovered"
    assert grn_adata.var.loc["TF_ONLY_1", "is_tf"] == True  # noqa: E712

    # A TF absent from both integrated and raw is silently dropped, not fabricated.
    assert "NOT_ANYWHERE" not in grn_adata.var_names

    # Every original integrated gene is still present as a target.
    for g in adata.var_names:
        assert g in grn_adata.var_names

    assert stats["n_tfs_from_integrated"] == 2
    assert stats["n_tfs_recovered_from_raw"] == 2
    assert grn_adata.n_obs == adata.n_obs
    assert not np.isnan(np.asarray(grn_adata.X)).any()


def test_build_grn_input_matrix_normalizes_from_raw_counts_not_scaled_x(tmp_path, monkeypatch):
    adata = make_integrated_adata(n_cells=80, n_genes=30, n_datasets=2, n_hvg=15)
    single_cell_dir = tmp_path / "single_cell"
    write_synthetic_phase1_outputs(single_cell_dir, adata, extra_genes=())

    monkeypatch.setattr("cellreset.grn.gene_panel.load_tf_panel", lambda *a, **k: ["GENE0", "GENE1"])

    grn_adata, _ = build_grn_input_matrix(adata, single_cell_dir=single_cell_dir, config=GenePanelConfig())

    # log1p-normalized values must be non-negative (unlike Phase 2's
    # scaled/clipped .X, which is legitimately negative for many entries).
    assert (np.asarray(grn_adata.X) >= 0).all()
