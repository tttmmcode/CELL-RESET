import numpy as np
import pytest

from cellreset.annotation.marker_expression import load_marker_expression
from cellreset.annotation.exceptions import MarkerExpressionError

from .conftest import make_integrated_adata, write_synthetic_phase1_outputs


def test_load_marker_expression_recovers_all_markers_when_present(tmp_path):
    adata = make_integrated_adata(n_cells=60, n_genes=40, n_datasets=2)
    single_cell_dir = tmp_path / "single_cell"
    write_synthetic_phase1_outputs(single_cell_dir, adata)

    marker_adata, stats = load_marker_expression(adata, single_cell_dir=single_cell_dir)

    assert marker_adata.n_obs == adata.n_obs
    assert list(marker_adata.obs_names) == list(adata.obs_names)
    assert stats["n_markers_kept"] == stats["n_markers_requested"]
    assert stats["markers_dropped"] == []
    assert not np.isnan(marker_adata.X).any()
    assert not np.isinf(marker_adata.X).any()
    assert (marker_adata.X >= 0).all()  # log1p of non-negative normalized counts


def test_load_marker_expression_drops_gene_missing_from_most_datasets(tmp_path):
    adata = make_integrated_adata(n_cells=60, n_genes=40, n_datasets=2)
    single_cell_dir = tmp_path / "single_cell"
    written = write_synthetic_phase1_outputs(single_cell_dir, adata, extra_genes=("MARKERX",))

    import anndata as ad
    for path in written.values():
        raw = ad.read_h5ad(path)
        raw = raw[:, [g for g in raw.var_names if g != "MARKERX"]].copy()
        raw.write_h5ad(path)

    marker_adata, stats = load_marker_expression(adata, marker_genes=("MARKERX",), single_cell_dir=single_cell_dir)

    assert stats["n_markers_kept"] == 0
    assert "MARKERX" in stats["markers_dropped"]
    assert marker_adata.n_vars == 0


def test_load_marker_expression_raises_on_missing_source_file(tmp_path):
    adata = make_integrated_adata(n_cells=30, n_genes=20, n_datasets=2)
    single_cell_dir = tmp_path / "single_cell"
    single_cell_dir.mkdir()

    with pytest.raises(MarkerExpressionError):
        load_marker_expression(adata, single_cell_dir=single_cell_dir)


def test_load_marker_expression_raises_without_total_counts_column(tmp_path):
    adata = make_integrated_adata(n_cells=30, n_genes=20, n_datasets=2)
    del adata.obs["total_counts"]
    single_cell_dir = tmp_path / "single_cell"
    write_synthetic_phase1_outputs(single_cell_dir, adata)

    with pytest.raises(MarkerExpressionError):
        load_marker_expression(adata, single_cell_dir=single_cell_dir)
