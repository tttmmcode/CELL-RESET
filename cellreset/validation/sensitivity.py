"""
CELL-RESET v8.0
================

sensitivity.py

Threshold-perturbation sensitivity analysis for Phase 3's three
manually-chosen decision thresholds: malignant-cell calling
(`malignant_score_threshold`), resistance-class bucketing
(`resistant_percentile`), and subtype hybrid calling (`hybrid_margin`).

Design
-------
Every per-cell marker score Phase 3 computed (`score_malignant_ne`,
`ptprc_expression`, `resistance_score`, `score_SCLC-*`, `score_NE`) is
threshold-independent -- it does not change when a threshold changes,
only the *classification boundary* applied to it does. This module
therefore does not re-run `sc.tl.score_genes` at all; it re-applies
Phase 3's exact classification logic (celltype.py / resistance.py /
subtype.py, reimplemented here only at the thresholding step, not the
scoring step) to the already-computed scores stored in `adata.obs`,
sweeping each threshold across
`config.perturbation_fractions` (default -20%/-10%/0%/+10%/+20% of the
baseline value, per the audit's explicit request).

What is reported: for each perturbed threshold, whether the focal
finding (a cluster remaining top-ranked by mean resistance score /
remaining enriched for a given call) is stable. This module does not
decide "pass/fail" -- it reports the numbers so that judgment is made
on real sensitivity data, not asserted.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np

if TYPE_CHECKING:
    from anndata import AnnData

from .cluster_selection import select_focal_cluster_by_malignant_resistance
from .exceptions import SensitivityAnalysisError
from .types import SensitivityConfig

logger = logging.getLogger(__name__)


def _perturbed_values(baseline: float, fractions: tuple[float, ...]) -> list[tuple[float, float]]:
    """Returns [(fraction, perturbed_value), ...], clipped to a sane range for percentiles/margins."""
    return [(f, baseline * (1.0 + f)) for f in fractions]


def sweep_malignant_threshold(adata: "AnnData", config: SensitivityConfig, baseline: float = 0.1) -> dict[str, Any]:
    """Perturbs celltype.py's malignant_score_threshold; PTPRC gate held fixed (it is a biological hard gate, not tuned)."""

    if "score_malignant_ne" not in adata.obs.columns or "ptprc_expression" not in adata.obs.columns:
        raise SensitivityAnalysisError("adata.obs missing score_malignant_ne/ptprc_expression -- run Phase 3 first.")

    malignant_score = adata.obs["score_malignant_ne"].to_numpy()
    ptprc = adata.obs["ptprc_expression"].to_numpy()
    cluster = adata.obs[config.focal_cluster_key].astype(str).to_numpy()
    baseline_is_malignant = adata.obs["is_malignant"].to_numpy()

    results = []
    for frac, threshold in _perturbed_values(baseline, config.perturbation_fractions):
        is_malignant = (malignant_score > threshold) & (ptprc <= 0.5)
        results.append({
            "perturbation_fraction": frac,
            "threshold": float(threshold),
            "n_malignant": int(is_malignant.sum()),
            "malignant_fraction_overall": float(is_malignant.mean()),
            "agreement_with_baseline": float((is_malignant == baseline_is_malignant).mean()),
        })

    return {"parameter": "celltype.malignant_score_threshold", "baseline": baseline, "sweep": results}


def sweep_resistance_percentile(adata: "AnnData", config: SensitivityConfig, baseline: float = 0.75) -> dict[str, Any]:
    """Perturbs resistance.py's resistant_percentile cutoff; reports the focal cluster's resistant_like enrichment at each cutoff."""

    if "resistance_score" not in adata.obs.columns or "is_malignant" not in adata.obs.columns:
        raise SensitivityAnalysisError("adata.obs missing resistance_score/is_malignant -- run Phase 3 first.")

    cluster = adata.obs[config.focal_cluster_key].astype(str)
    is_malignant = adata.obs["is_malignant"].to_numpy()
    score = adata.obs["resistance_score"].to_numpy()
    malignant_scores = score[is_malignant]

    # DEF-001 fix: must be the malignant-only mean, not adata.obs.groupby(...)
    # over all cells -- see cluster_selection.py's docstring for why.
    focal_cluster = select_focal_cluster_by_malignant_resistance(adata, config.focal_cluster_key)
    cohort_malignant_fraction = float((cluster[is_malignant] == focal_cluster).mean())

    results = []
    for frac, pct in _perturbed_values(baseline, config.perturbation_fractions):
        pct_clipped = float(np.clip(pct, 0.5, 0.99))
        cut = float(np.quantile(malignant_scores, pct_clipped))
        resistant_like = is_malignant & (score >= cut)
        focal_fraction_of_resistant = float((cluster[resistant_like] == focal_cluster).mean()) if resistant_like.any() else float("nan")
        results.append({
            "perturbation_fraction": frac,
            "percentile": pct_clipped,
            "score_cutoff": cut,
            "n_resistant_like": int(resistant_like.sum()),
            "focal_cluster_fraction_of_resistant_like": focal_fraction_of_resistant,
            "focal_cluster_baseline_malignant_fraction": cohort_malignant_fraction,
            "enrichment_ratio": (focal_fraction_of_resistant / cohort_malignant_fraction) if cohort_malignant_fraction > 0 else float("nan"),
        })

    return {"parameter": "resistance.resistant_percentile", "baseline": baseline, "focal_cluster": focal_cluster, "sweep": results}


def sweep_hybrid_margin(adata: "AnnData", config: SensitivityConfig, baseline: float = 0.05, subtype_score_threshold: float = 0.1) -> dict[str, Any]:
    """Perturbs subtype.py's hybrid_margin; reports how the malignant-cell hybrid/clear-subtype split shifts."""

    score_cols = [f"score_{s}" for s in ("SCLC-A", "SCLC-N", "SCLC-P", "SCLC-Y")]
    missing = [c for c in score_cols if c not in adata.obs.columns]
    if missing:
        raise SensitivityAnalysisError(f"adata.obs missing {missing} -- run Phase 3 first.")

    is_malignant = adata.obs["is_malignant"].to_numpy()
    scores_arr = adata.obs.loc[is_malignant, score_cols].to_numpy()
    order = np.argsort(-scores_arr, axis=1)
    row_idx = np.arange(scores_arr.shape[0])
    top1_val = scores_arr[row_idx, order[:, 0]]
    top2_val = scores_arr[row_idx, order[:, 1]]
    margin = top1_val - top2_val

    results = []
    for frac, m in _perturbed_values(baseline, config.perturbation_fractions):
        m_clipped = float(max(0.0, m))
        is_hybrid = (margin <= m_clipped) & (top1_val > subtype_score_threshold)
        results.append({
            "perturbation_fraction": frac,
            "hybrid_margin": m_clipped,
            "n_hybrid_of_malignant": int(is_hybrid.sum()),
            "hybrid_fraction_of_malignant": float(is_hybrid.mean()),
        })

    return {"parameter": "subtype.hybrid_margin", "baseline": baseline, "sweep": results}


def run_threshold_sensitivity(adata: "AnnData", config: SensitivityConfig | None = None) -> dict[str, Any]:
    """Runs all three threshold sweeps and returns a combined report."""

    config = config or SensitivityConfig()

    result = {
        "malignant_threshold": sweep_malignant_threshold(adata, config),
        "resistance_percentile": sweep_resistance_percentile(adata, config),
        "hybrid_margin": sweep_hybrid_margin(adata, config),
    }

    # Stability verdicts: how much does the headline number move across
    # the full -20%..+20% sweep (not just endpoints)?
    resistance_sweep = result["resistance_percentile"]["sweep"]
    enrichment_values = [r["enrichment_ratio"] for r in resistance_sweep if not np.isnan(r["enrichment_ratio"])]
    result["resistance_enrichment_ratio_range"] = (
        [min(enrichment_values), max(enrichment_values)] if enrichment_values else None
    )

    malignant_sweep = result["malignant_threshold"]["sweep"]
    result["malignant_count_range"] = [
        min(r["n_malignant"] for r in malignant_sweep), max(r["n_malignant"] for r in malignant_sweep),
    ]

    hybrid_sweep = result["hybrid_margin"]["sweep"]
    result["hybrid_fraction_range"] = [
        min(r["hybrid_fraction_of_malignant"] for r in hybrid_sweep),
        max(r["hybrid_fraction_of_malignant"] for r in hybrid_sweep),
    ]

    logger.info(
        "Threshold sensitivity: malignant count range %s, resistance enrichment-ratio range %s, hybrid fraction range %s",
        result["malignant_count_range"], result["resistance_enrichment_ratio_range"], result["hybrid_fraction_range"],
    )

    return result


__all__ = ["run_threshold_sensitivity", "sweep_malignant_threshold", "sweep_resistance_percentile", "sweep_hybrid_margin"]
