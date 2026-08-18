import numpy as np
import pytest

from cellreset.grn.cell_scope import build_grn_cell_scope
from cellreset.grn.exceptions import CellScopeError
from cellreset.grn.types import CellScopeConfig

from .conftest import make_grn_adata


def test_build_grn_cell_scope_uses_all_cells_when_target_exceeds_available():
    adata = make_grn_adata(n_cells=100)
    idx, stats = build_grn_cell_scope(adata, CellScopeConfig(target_n_cells=10_000))

    assert stats["subsampled"] is False
    assert idx.size == 100


def test_build_grn_cell_scope_preserves_rare_stratum():
    adata = make_grn_adata(n_cells=500)
    # Plant one tiny, rare stratum (cluster "rare", 3 cells) that a naive
    # random subsample could easily drop to zero.
    adata.obs.loc[adata.obs.index[:3], "leiden"] = "rare"

    idx, stats = build_grn_cell_scope(adata, CellScopeConfig(target_n_cells=50, min_cells_per_stratum_to_keep_whole=10))

    selected_clusters = adata.obs.iloc[idx]["leiden"].astype(str)
    assert (selected_clusters == "rare").sum() == 3  # fully preserved, not diluted to 0


def test_build_grn_cell_scope_is_reproducible_with_fixed_seed():
    adata = make_grn_adata(n_cells=500)

    idx1, _ = build_grn_cell_scope(adata, CellScopeConfig(target_n_cells=100, random_state=42))
    idx2, _ = build_grn_cell_scope(adata, CellScopeConfig(target_n_cells=100, random_state=42))

    np.testing.assert_array_equal(idx1, idx2)


def test_build_grn_cell_scope_raises_when_malignant_only_and_column_missing():
    adata = make_grn_adata(n_cells=50)
    del adata.obs["is_malignant"]

    with pytest.raises(CellScopeError):
        build_grn_cell_scope(adata, CellScopeConfig(malignant_only=True))
