"""
CELL-RESET v8.0
================

cluster_selection.py

Shared, single-purpose helper for selecting the "focal cluster" -- the
cluster with the highest resistance signal -- by its MALIGNANT-ONLY mean
`resistance_score`.

Why this exists as a shared helper (DEF-001, Oct 2026 audit)
--------------------------------------------------------------
Three independent call sites (circularity.py, sensitivity.py,
pipeline.py's pseudobulk suite) each reimplemented this selection
inline via `adata.obs.groupby(cluster_key)["resistance_score"].mean().idxmax()`,
and all three averaged over ALL cells in a cluster rather than
malignant cells only -- the same bug cellreset/annotation/discovery.py
fixed for its own `mean_resistance_score` statistic in commit 961b247
(real-data example: cluster 7 is only 34% malignant; its all-cells mean
resistance_score, 0.79 SD, was inflated relative to its malignant-only
mean, 0.31 SD, by non-tumor cells' unrelated marker expression -- e.g.
fibroblasts genuinely express VIM/ZEB1 highly, which is normal
mesenchymal biology, not tumor EMT/plasticity). That fix was never
propagated to these three sibling call sites. Factoring the correct
definition into one function fixes all three and removes the ability
for a fourth site to silently reintroduce the same bug independently.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from anndata import AnnData

__all__ = ["select_focal_cluster_by_malignant_resistance"]


def select_focal_cluster_by_malignant_resistance(adata: "AnnData", cluster_key: str = "leiden") -> str:
    """
    Returns the cluster (as a string label) with the highest MALIGNANT
    -ONLY mean `resistance_score`.

    Must be malignant-only: `resistance_score` reflects marker-panel
    expression (EMT/plasticity, MDR efflux, apoptosis evasion, MYC
    activity, DNA-damage response) that is only interpretable as a
    tumor-resistance signal in malignant cells. In non-malignant cells
    (immune/stromal) the same markers reflect unrelated, cell-type
    -specific biology, and including them biases cluster selection
    toward whichever cluster happens to have the lowest malignant
    fraction rather than the highest tumor-resistance signal.

    Raises KeyError if a required column is missing, and ValueError if
    there are no malignant cells at all (cannot select a focal cluster
    from an empty population).
    """

    if "is_malignant" not in adata.obs.columns:
        raise KeyError("adata.obs missing 'is_malignant' -- run Phase 3 annotation first.")
    if "resistance_score" not in adata.obs.columns:
        raise KeyError("adata.obs missing 'resistance_score' -- run Phase 3 annotation first.")
    if cluster_key not in adata.obs.columns:
        raise KeyError(f"adata.obs missing '{cluster_key}'.")

    malignant_obs = adata.obs[adata.obs["is_malignant"]]
    if len(malignant_obs) == 0:
        raise ValueError("No malignant cells found in adata.obs -- cannot select a focal cluster.")

    per_cluster_mean = malignant_obs.groupby(cluster_key, observed=True)["resistance_score"].mean()
    return str(per_cluster_mean.idxmax())
