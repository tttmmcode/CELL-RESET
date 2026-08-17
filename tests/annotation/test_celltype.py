import numpy as np
import pandas as pd
import anndata as ad
import pytest

from cellreset.annotation.celltype import annotate_cell_types
from cellreset.annotation.exceptions import CellTypeAnnotationError
from cellreset.annotation.types import CELL_TYPE_MARKERS, IMMUNE_GATE_MARKER, CellTypeConfig

from .conftest import make_integrated_adata


def _marker_adata_for(adata, malignant_idx, tcell_idx):
    """
    Builds a controllable marker companion: `malignant_idx` cells get
    high malignant_ne markers / low PTPRC, `tcell_idx` cells get high
    T-cell markers / high PTPRC, everyone else is flat background noise.
    """

    genes = list(CELL_TYPE_MARKERS["malignant_ne"]) + list(CELL_TYPE_MARKERS["t_cell"]) + [IMMUNE_GATE_MARKER]
    genes = list(dict.fromkeys(genes))
    rng = np.random.default_rng(0)
    X = rng.normal(loc=0.1, scale=0.05, size=(adata.n_obs, len(genes))).clip(min=0).astype(np.float32)

    col = {g: i for i, g in enumerate(genes)}
    for g in CELL_TYPE_MARKERS["malignant_ne"]:
        X[malignant_idx, col[g]] = rng.normal(loc=3.0, scale=0.2, size=len(malignant_idx)).clip(min=0)
    for g in CELL_TYPE_MARKERS["t_cell"]:
        X[tcell_idx, col[g]] = rng.normal(loc=3.0, scale=0.2, size=len(tcell_idx)).clip(min=0)
    X[tcell_idx, col[IMMUNE_GATE_MARKER]] = rng.normal(loc=3.0, scale=0.2, size=len(tcell_idx)).clip(min=0)

    return ad.AnnData(X=X, obs=pd.DataFrame(index=adata.obs_names), var=pd.DataFrame(index=genes))


def test_annotate_cell_types_separates_malignant_from_t_cell():
    adata = make_integrated_adata(n_cells=90)
    malignant_idx = np.arange(0, 40)
    tcell_idx = np.arange(40, 70)
    marker_adata = _marker_adata_for(adata, malignant_idx, tcell_idx)

    adata, stats = annotate_cell_types(adata, marker_adata, CellTypeConfig())

    cell_type = adata.obs["cell_type"].to_numpy()
    assert (cell_type[malignant_idx] == "malignant_NE_tumor").mean() > 0.9
    assert (cell_type[tcell_idx] == "t_cell").mean() > 0.9
    assert stats["n_malignant"] == int(adata.obs["is_malignant"].sum())


def test_annotate_cell_types_raises_on_obs_name_mismatch():
    adata = make_integrated_adata(n_cells=30)
    marker_adata = ad.AnnData(
        X=np.zeros((30, 2), dtype=np.float32),
        obs=pd.DataFrame(index=[f"other_{i}" for i in range(30)]),
        var=pd.DataFrame(index=["EPCAM", "PTPRC"]),
    )

    with pytest.raises(CellTypeAnnotationError):
        annotate_cell_types(adata, marker_adata, CellTypeConfig())
