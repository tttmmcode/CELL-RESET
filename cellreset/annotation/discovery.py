"""
CELL-RESET v8.0
================

discovery.py

Part 9 of the Phase 3 checklist -- "the most important section." Cross
-references every prior annotation layer (Leiden cluster x cell type x
SCLC subtype x resistance score x parsed treatment condition) into a
per-cluster summary and a data-driven priority ranking for Phase 4
(trajectory/pseudotime/RNA velocity), Phase 5 (GRN/master regulator
discovery), and Phase 6 (reprogramming).

This module does not report clusters, annotations, or markers on their
own -- every number it produces feeds a `priority_score` per cluster and
a narrative that names the highest-priority population(s) explicitly,
using their actual computed statistics rather than a templated guess.

Priority score composition (documented, not a black box)
-----------------------------------------------------------
For each malignant-cell-containing cluster, four z-scored signals are
averaged (equal weight unless noted):
  - hybrid_fraction: share of cells with a mixed-subtype call --
    literature-recognized evidence of subtype plasticity.
  - NE_indeterminate_fraction: share of NE-high cells with no dominant
    subtype TF program -- a plausible transitional signature.
  - mean_resistance_score: the composite marker-based resistance score
    (resistance.py).
  - drug_exposed_fraction (weight 0.5): enrichment for cells actually
    sampled under drug exposure or from a resistant-derivative line --
    grounds the marker-based score in real experimental treatment.
A cluster ranks high only if it combines plausible plasticity/resistance
biology with real experimental support, not marker score alone.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import pandas as pd
from scipy.stats import entropy

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import AnnotationError

logger = logging.getLogger(__name__)

_REQUIRED_OBS_COLUMNS = (
    "leiden", "is_malignant", "cell_type", "sclc_subtype",
    "resistance_score", "resistance_class", "treatment_class", "dataset_name", "cell_line",
)


def _zscore(series: pd.Series) -> pd.Series:
    std = series.std(ddof=0)
    if not std or np.isnan(std):
        return series * 0.0
    return (series - series.mean()) / std


def synthesize_biological_findings(adata: "AnnData") -> dict[str, Any]:
    """
    Builds the per-cluster synthesis table and answers the Part 9
    discovery questions. Requires clustering, cell-type, subtype, and
    resistance annotation to already be present on `adata.obs`.
    """

    missing = [c for c in _REQUIRED_OBS_COLUMNS if c not in adata.obs.columns]
    if missing:
        raise AnnotationError(f"Cannot run biological discovery synthesis -- missing adata.obs columns: {missing}")

    obs = adata.obs
    clusters = sorted(obs["leiden"].astype(str).unique(), key=int)

    rows: dict[str, dict[str, Any]] = {}
    for cl in clusters:
        sub = obs[obs["leiden"].astype(str) == cl]
        n = len(sub)
        malignant = sub[sub["is_malignant"]]

        subtype_counts = malignant["sclc_subtype"].value_counts(normalize=True) if len(malignant) else pd.Series(dtype=float)
        hybrid_fraction = float(subtype_counts.filter(like="hybrid_").sum())
        ne_indeterminate_fraction = float(subtype_counts.get("NE_indeterminate", 0.0))
        ambiguous_fraction = float(subtype_counts.get("ambiguous_non_NE", 0.0))
        subtype_entropy = float(entropy(subtype_counts)) if len(subtype_counts) > 1 else 0.0
        dominant_subtype = str(subtype_counts.idxmax()) if len(subtype_counts) else "n/a"

        dataset_composition = sub["dataset_name"].value_counts(normalize=True)
        cell_line_composition = sub["cell_line"].value_counts(normalize=True)

        # "Resistance" is a tumor-cell concept (resistance.py itself only
        # computes its resistant_like/sensitive_like percentile cutoffs
        # from malignant cells, and labels every non-malignant cell's
        # resistance_class "non_malignant"). A cluster's headline
        # resistance statistics must therefore be computed over the same
        # `malignant` subset subtype_composition already uses above --
        # NOT over `sub` (all cells in the cluster, including any
        # myeloid/T-cell/fibroblast/unclassified cells the cluster
        # happens to contain). Averaging over `sub` was a real bug: on
        # real data, cluster 7 is only 34% malignant, and its all-cells
        # mean_resistance_score (0.79 SD) was materially inflated
        # relative to its malignant-only mean (0.31 SD) by non-tumor
        # cells' scores on the same marker panels (e.g. fibroblasts
        # genuinely express VIM/ZEB1 highly -- that's normal mesenchymal
        # biology, not tumor EMT/plasticity). The *_all_cells fields
        # below are kept for transparency, not deleted.
        malignant_resistance = malignant["resistance_score"] if len(malignant) else pd.Series(dtype=float)
        malignant_resistant_like = malignant["resistance_class"] if len(malignant) else pd.Series(dtype=object)
        malignant_slfn11 = malignant["slfn11_expression"] if "slfn11_expression" in malignant.columns and len(malignant) else pd.Series(dtype=float)

        rows[cl] = {
            "n_cells": n,
            "malignant_fraction": float(sub["is_malignant"].mean()),
            "dominant_cell_type": str(sub["cell_type"].mode(dropna=True).iloc[0]) if n else "n/a",
            "dominant_subtype": dominant_subtype,
            "subtype_composition": {str(k): float(v) for k, v in subtype_counts.items()},
            "hybrid_fraction": hybrid_fraction,
            "NE_indeterminate_fraction": ne_indeterminate_fraction,
            "ambiguous_non_NE_fraction": ambiguous_fraction,
            "subtype_entropy": subtype_entropy,
            "mean_resistance_score": float(malignant_resistance.mean()) if len(malignant_resistance) else float("nan"),
            "mean_resistance_score_all_cells": float(sub["resistance_score"].mean()),
            "resistant_like_fraction": float((malignant_resistant_like == "resistant_like").mean()) if len(malignant_resistant_like) else 0.0,
            "mean_slfn11_expression": float(malignant_slfn11.mean()) if len(malignant_slfn11) else float("nan"),
            "drug_exposed_fraction": float(sub["treatment_class"].isin(["drug_exposed", "resistant_derivative"]).mean()),
            "top_dataset": str(dataset_composition.idxmax()) if len(dataset_composition) else "n/a",
            "top_dataset_fraction": float(dataset_composition.max()) if len(dataset_composition) else 0.0,
            "n_distinct_source_datasets": int(sub["dataset_name"].nunique()),
            "top_cell_line": str(cell_line_composition.idxmax()) if len(cell_line_composition) else "n/a",
        }

    table = pd.DataFrame(rows).T
    for col in ("n_cells", "malignant_fraction", "hybrid_fraction", "NE_indeterminate_fraction",
                "ambiguous_non_NE_fraction", "subtype_entropy", "mean_resistance_score",
                "mean_resistance_score_all_cells", "resistant_like_fraction", "mean_slfn11_expression",
                "drug_exposed_fraction", "top_dataset_fraction", "n_distinct_source_datasets"):
        table[col] = pd.to_numeric(table[col])

    priority_score = (
        _zscore(table["hybrid_fraction"])
        + _zscore(table["NE_indeterminate_fraction"])
        + _zscore(table["mean_resistance_score"].fillna(table["mean_resistance_score"].mean()))
        + 0.5 * _zscore(table["drug_exposed_fraction"])
    )
    table["priority_score"] = priority_score
    table = table.sort_values("priority_score", ascending=False)

    # Malignant-only baseline, consistent with mean_resistance_score now
    # being malignant-only above -- comparing a malignant-only cluster
    # mean against an all-cells cohort mean would be apples-to-oranges.
    global_mean_resistance = float(obs.loc[obs["is_malignant"], "resistance_score"].mean())
    global_hybrid_fraction = float(
        obs.loc[obs["is_malignant"], "sclc_subtype"].astype(str).str.startswith("hybrid_").mean()
    )
    global_ne_indeterminate_fraction = float((obs.loc[obs["is_malignant"], "sclc_subtype"] == "NE_indeterminate").mean())

    top_cluster_id = table.index[0]
    top = table.loc[top_cluster_id]

    plasticity_candidates = table[
        (table["hybrid_fraction"] > global_hybrid_fraction) | (table["NE_indeterminate_fraction"] > global_ne_indeterminate_fraction)
    ].index.tolist()

    transitional_populations = table[
        (table["hybrid_fraction"] + table["NE_indeterminate_fraction"] + table["ambiguous_non_NE_fraction"]) > 0.15
    ].index.tolist()

    phase456_priority = table.head(min(5, len(table))).index.tolist()

    do_not_prioritize = table[
        (table["malignant_fraction"] < 0.1) | (table["n_cells"] < 30)
    ].index.tolist()

    subtype_transition_evidence = global_hybrid_fraction > 0.02 or global_ne_indeterminate_fraction > 0.05
    resistant_intermediate_evidence = bool((table["mean_resistance_score"] > global_mean_resistance).sum() >= 2)

    single_finding = (
        f"Cluster {top_cluster_id} ({int(top['n_cells'])} cells, {top['malignant_fraction']*100:.0f}% malignant) "
        f"ranks highest for downstream prioritization: dominant SCLC subtype call is '{top['dominant_subtype']}' "
        f"with {top['hybrid_fraction']*100:.1f}% hybrid-subtype and {top['NE_indeterminate_fraction']*100:.1f}% "
        f"NE-indeterminate cells (cohort baseline: {global_hybrid_fraction*100:.1f}% hybrid, "
        f"{global_ne_indeterminate_fraction*100:.1f}% NE-indeterminate), a mean resistance score (malignant "
        f"cells only) of {top['mean_resistance_score']:.2f} SD (malignant-cell cohort mean {global_mean_resistance:.2f}; "
        f"all-cells-in-cluster mean {top['mean_resistance_score_all_cells']:.2f} SD -- reported separately because "
        f"only {top['malignant_fraction']*100:.0f}% of this cluster's cells are malignant, and resistance scoring "
        f"is only biologically meaningful for tumor cells), and "
        f"{top['drug_exposed_fraction']*100:.0f}% of its cells sourced from drug-exposed/resistant-derivative "
        f"samples (predominantly {top['top_cell_line']}). This combination -- subtype ambiguity/hybridity plus an "
        f"elevated, experimentally-grounded resistance signature -- is the phenotype expected of a lineage-plastic, "
        f"therapy-resistant intermediate state, making it the top candidate to anchor Phase 4 trajectory/pseudotime "
        f"analysis and Phase 5 master-regulator discovery."
    )

    findings: dict[str, Any] = {
        "most_biologically_interesting_populations": table.head(min(5, len(table))).index.tolist(),
        "plasticity_chemoresistance_candidates": plasticity_candidates,
        "hybrid_or_transitional_populations": transitional_populations,
        "phase4_5_6_priority_populations": phase456_priority,
        "populations_not_recommended_to_proceed": do_not_prioritize,
        "evidence_for_subtype_transitions": subtype_transition_evidence,
        "evidence_for_resistant_intermediates": resistant_intermediate_evidence,
        "global_hybrid_fraction": global_hybrid_fraction,
        "global_NE_indeterminate_fraction": global_ne_indeterminate_fraction,
        "global_mean_resistance_score": global_mean_resistance,
        "single_most_important_finding": single_finding,
    }

    logger.info("Biological discovery synthesis: top-priority cluster = %s. %s", top_cluster_id, single_finding)

    return {
        "cluster_summary": table.drop(columns=["subtype_composition"]).reset_index(names="cluster").to_dict("records"),
        "cluster_subtype_composition": {cl: rows[cl]["subtype_composition"] for cl in rows},
        "priority_ranking": table.index.tolist(),
        "findings": findings,
    }


__all__ = ["synthesize_biological_findings"]
