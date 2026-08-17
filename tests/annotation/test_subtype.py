import numpy as np
import pandas as pd
import anndata as ad
import pytest

from cellreset.annotation.subtype import annotate_sclc_subtypes
from cellreset.annotation.exceptions import SubtypeAnnotationError
from cellreset.annotation.types import NEUROENDOCRINE_MARKERS, SCLC_SUBTYPE_MARKERS, SubtypeConfig

from .conftest import make_integrated_adata


def _marker_adata_with_subtype_signal(adata, ascl1_idx, pou2f3_idx, flat_idx):
    genes = []
    for panel in SCLC_SUBTYPE_MARKERS.values():
        genes.extend(panel)
    genes.extend(NEUROENDOCRINE_MARKERS)
    genes = list(dict.fromkeys(genes))
    col = {g: i for i, g in enumerate(genes)}

    rng = np.random.default_rng(1)
    X = rng.normal(loc=0.1, scale=0.05, size=(adata.n_obs, len(genes))).clip(min=0).astype(np.float32)

    for g in SCLC_SUBTYPE_MARKERS["SCLC-A"]:
        X[ascl1_idx, col[g]] = rng.normal(3.0, 0.2, size=len(ascl1_idx)).clip(min=0)
    for g in NEUROENDOCRINE_MARKERS:
        X[ascl1_idx, col[g]] = rng.normal(3.0, 0.2, size=len(ascl1_idx)).clip(min=0)

    for g in SCLC_SUBTYPE_MARKERS["SCLC-P"]:
        X[pou2f3_idx, col[g]] = rng.normal(3.0, 0.2, size=len(pou2f3_idx)).clip(min=0)

    return ad.AnnData(X=X, obs=pd.DataFrame(index=adata.obs_names), var=pd.DataFrame(index=genes))


def test_annotate_sclc_subtypes_calls_distinct_subtypes():
    adata = make_integrated_adata(n_cells=90)
    ascl1_idx = np.arange(0, 30)
    pou2f3_idx = np.arange(30, 60)
    flat_idx = np.arange(60, 90)
    adata.obs["is_malignant"] = True

    marker_adata = _marker_adata_with_subtype_signal(adata, ascl1_idx, pou2f3_idx, flat_idx)
    adata, stats = annotate_sclc_subtypes(adata, marker_adata, SubtypeConfig())

    subtype = adata.obs["sclc_subtype"].to_numpy()
    assert (subtype[ascl1_idx] == "SCLC-A").mean() > 0.8
    assert (subtype[pou2f3_idx] == "SCLC-P").mean() > 0.8
    # flat/background cells should not receive a confident single-subtype call
    assert not any(s in ("SCLC-A", "SCLC-N", "SCLC-P", "SCLC-Y") for s in subtype[flat_idx])


def test_annotate_sclc_subtypes_marks_non_malignant_cells():
    adata = make_integrated_adata(n_cells=30)
    adata.obs["is_malignant"] = False
    marker_adata = _marker_adata_with_subtype_signal(adata, np.array([], dtype=int), np.array([], dtype=int), np.arange(30))

    adata, stats = annotate_sclc_subtypes(adata, marker_adata, SubtypeConfig())

    assert (adata.obs["sclc_subtype"] == "non_malignant").all()


def test_annotate_sclc_subtypes_raises_without_is_malignant():
    adata = make_integrated_adata(n_cells=20)
    marker_adata = _marker_adata_with_subtype_signal(adata, np.array([], dtype=int), np.array([], dtype=int), np.arange(20))

    with pytest.raises(SubtypeAnnotationError):
        annotate_sclc_subtypes(adata, marker_adata, SubtypeConfig())
