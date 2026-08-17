import numpy as np
import pandas as pd
import anndata as ad
import pytest

from cellreset.annotation.resistance import annotate_resistance, parse_treatment_condition
from cellreset.annotation.exceptions import ResistanceAnnotationError
from cellreset.annotation.types import CHEMOSENSITIVITY_MARKER, RESISTANCE_MARKERS, ResistanceConfig

from .conftest import make_integrated_adata


@pytest.mark.parametrize(
    "dataset_name,expected_cell_line,expected_class",
    [
        ("GSM4104152_SC4.LB17009.matrix", "SC4", "treatment_naive"),
        ("GSM4104158_SC4_LY2606368.LB17003.matrix", "SC4", "drug_exposed"),
        ("GSM4104160_SC4_Talazoparib.LB17004.matrix", "SC4", "drug_exposed"),
        ("GSM4851437_SC53cis.matrix", "SC53", "drug_exposed"),
        ("GSM4851438_SC53.matrix", "SC53", "treatment_naive"),
        ("GSM4104164_SC68_cr.LB19003.matrix", "SC68", "resistant_derivative"),
        ("GSM4104165_SC68_veh.LB19002.matrix", "SC68", "treatment_naive"),
        ("GSM4998196_SCLC2_filtered_feature_bc_matrix", "SCLC2", "treatment_naive"),
    ],
)
def test_parse_treatment_condition(dataset_name, expected_cell_line, expected_class):
    cell_line, _, treatment_class = parse_treatment_condition(dataset_name)
    assert cell_line == expected_cell_line
    assert treatment_class == expected_class


def _marker_adata_with_resistance_signal(adata, resistant_idx, sensitive_idx):
    genes = [CHEMOSENSITIVITY_MARKER]
    for panel in RESISTANCE_MARKERS.values():
        genes.extend(panel)
    genes = list(dict.fromkeys(genes))
    col = {g: i for i, g in enumerate(genes)}

    rng = np.random.default_rng(2)
    X = rng.normal(loc=1.0, scale=0.1, size=(adata.n_obs, len(genes))).clip(min=0).astype(np.float32)

    # Resistant: SLFN11 low, everything else high.
    X[resistant_idx, col[CHEMOSENSITIVITY_MARKER]] = rng.normal(0.01, 0.01, size=len(resistant_idx)).clip(min=0)
    for panel in RESISTANCE_MARKERS.values():
        for g in panel:
            X[resistant_idx, col[g]] = rng.normal(3.0, 0.2, size=len(resistant_idx)).clip(min=0)

    # Sensitive: SLFN11 high, everything else low.
    X[sensitive_idx, col[CHEMOSENSITIVITY_MARKER]] = rng.normal(3.0, 0.2, size=len(sensitive_idx)).clip(min=0)
    for panel in RESISTANCE_MARKERS.values():
        for g in panel:
            X[sensitive_idx, col[g]] = rng.normal(0.01, 0.01, size=len(sensitive_idx)).clip(min=0)

    return ad.AnnData(X=X, obs=pd.DataFrame(index=adata.obs_names), var=pd.DataFrame(index=genes))


def test_annotate_resistance_separates_resistant_from_sensitive():
    adata = make_integrated_adata(n_cells=100)
    adata.obs["is_malignant"] = True
    resistant_idx = np.arange(0, 40)
    sensitive_idx = np.arange(40, 80)
    marker_adata = _marker_adata_with_resistance_signal(adata, resistant_idx, sensitive_idx)

    adata, stats = annotate_resistance(adata, marker_adata, ResistanceConfig())

    assert adata.obs["resistance_score"].to_numpy()[resistant_idx].mean() > adata.obs["resistance_score"].to_numpy()[sensitive_idx].mean()
    resistance_class = adata.obs["resistance_class"].to_numpy()
    assert (resistance_class[resistant_idx] == "resistant_like").mean() > 0.5
    assert (resistance_class[sensitive_idx] == "sensitive_like").mean() > 0.5
    assert "treatment" in adata.obs.columns
    assert "cell_line" in adata.obs.columns


def test_annotate_resistance_raises_without_is_malignant():
    adata = make_integrated_adata(n_cells=30)
    marker_adata = _marker_adata_with_resistance_signal(adata, np.arange(15), np.arange(15, 30))

    with pytest.raises(ResistanceAnnotationError):
        annotate_resistance(adata, marker_adata, ResistanceConfig())
