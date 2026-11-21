"""
CELL-RESET v8.0
================

cluster_comparison.py

Targeted, evidence-tagged biological comparison between two specific
Leiden clusters (built for the Cluster 5 vs Cluster 7 question raised
by the Phase 3 rigor audit -- NOT a generic N-way clustering framework;
`compare_two_clusters` is parametrized on exactly two cluster labels
because that is the actual scientific question being asked).

Every field in the returned dict is tagged with one of:
  OBSERVED     -- read directly from real metadata (GEO sample names,
                  raw counts), no modeling involved.
  COMPUTED     -- a deterministic statistic computed from Phase 1-3's
                  already-annotated, already-tested outputs (means,
                  fractions, correlations, DE) -- not a new model.
  INFERRED     -- requires interpreting a computed statistic through a
                  biological lens (e.g. "this looks like a dissociation
                  artifact") -- stated as an interpretation, not a fact.
  HYPOTHESIZED -- a claim this analysis cannot itself confirm or refute
                  (e.g. anything about causality, reprogramming).

Uses only cheap, already-available inputs (annotated.h5ad's per-cell
obs columns, Phase 3's saved rank_genes_leiden, and the already-run
Phase 4 trajectory report) plus a small marker-panel gene-scoring pass
and pseudobulk DE (both reusing existing tested infrastructure) -- no
new full-pipeline recompute.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import pandas as pd
import scanpy as sc

if TYPE_CHECKING:
    from anndata import AnnData

from cellreset.annotation.marker_expression import score_genes_n_bins
from .exceptions import PseudobulkError, ValidationError
from .pseudobulk import build_pseudobulk, run_pseudobulk_de
from .types import PseudobulkConfig

logger = logging.getLogger(__name__)

# Well-documented dissociation-induced immediate-early/stress-response
# genes (van den Brink et al. 2017 Nat Methods, "Single-cell sequencing
# reveals dissociation-induced gene expression in tissue subpopulations";
# also the standard core IEG/AP-1 + heat-shock panel used across the
# field to flag this artifact). Not a resistance or subtype panel --
# used here only as a confound check.
DISSOCIATION_STRESS_MARKERS: tuple[str, ...] = (
    "FOS", "JUN", "JUNB", "FOSB", "EGR1", "ATF3", "HSPA1A", "HSPA1B",
    "DNAJB1", "DUSP1", "NFKBIA", "KLF4", "KLF6", "GADD45B", "BTG2",
    "IER2", "RHOB", "PPP1R15A", "ARC",
)

# Homologous-recombination / DNA-repair genes (not already scored by
# Phase 3's dna_damage_response panel, which is CHEK1/ATR/WEE1 --
# checkpoint kinases, not the HR repair machinery itself). BRCA1/BRCA2/
# BRIP1 were independently flagged by the Phase 4 trajectory-gene
# analysis; RAD51/PALB2/FANCD2 are added as standard HR pathway members
# (Jasin & Rothstein 2013 Cold Spring Harb Perspect Biol).
HR_REPAIR_MARKERS: tuple[str, ...] = ("BRCA1", "BRCA2", "BRIP1", "RAD51", "PALB2", "FANCD2")

# Minimal, standard cell-cycle/proliferation markers (a small defensible
# subset, not the full ~97-gene Tirosh et al. 2016 S/G2M list, to keep
# scope tight and score_genes' control-gene binning well-behaved).
CELL_CYCLE_MARKERS: tuple[str, ...] = ("MKI67", "PCNA", "TOP2A", "CCNB1", "MCM2")

_RESISTANCE_COMPONENT_COLS = (
    "score_mdr_efflux", "score_apoptosis_evasion", "score_myc_activity",
    "score_emt_plasticity", "score_dna_damage_response", "slfn11_expression",
)
_SUBTYPE_SCORE_COLS = ("score_SCLC-A", "score_SCLC-N", "score_SCLC-P", "score_SCLC-Y", "score_NE")


def _tag(value: Any, evidence: str) -> dict[str, Any]:
    return {"value": value, "evidence": evidence}


def _malignant_only_summary(obs_sub: pd.DataFrame, cols: tuple[str, ...]) -> dict[str, float]:
    malignant = obs_sub[obs_sub["is_malignant"]]
    return {c: (float(malignant[c].mean()) if len(malignant) and c in malignant.columns else float("nan")) for c in cols}


def _score_extra_panel(adata: "AnnData", genes: tuple[str, ...], score_name: str) -> tuple["AnnData", list[str]]:
    """Scores an additional marker panel directly on adata.X if the genes are already in the integrated space."""

    available = [g for g in genes if g in adata.var_names]
    if not available:
        return adata, []
    n_bins = score_genes_n_bins(adata.n_vars)
    sc.tl.score_genes(adata, available, score_name=score_name, use_raw=False, random_state=0, n_bins=min(n_bins, 25))
    return adata, available


def compare_two_clusters(
    adata: "AnnData",
    cluster_a: str,
    cluster_b: str,
    cluster_key: str = "leiden",
    pseudobulk_config: PseudobulkConfig | None = None,
) -> dict[str, Any]:
    """
    Builds the full evidence-tagged comparison table for two clusters.
    Mutates `adata.obs` in place by adding
    score_dissociation_stress/score_hr_repair/score_cell_cycle columns
    (same convention as Phase 3's other score_* columns) if not already present.
    """

    cluster_key_vals = adata.obs[cluster_key].astype(str)
    if cluster_a not in cluster_key_vals.unique() or cluster_b not in cluster_key_vals.unique():
        raise ValidationError(f"Cluster labels {cluster_a!r}/{cluster_b!r} not found in adata.obs['{cluster_key}'].")

    if "score_dissociation_stress" not in adata.obs.columns:
        adata, diss_genes = _score_extra_panel(adata, DISSOCIATION_STRESS_MARKERS, "score_dissociation_stress")
    else:
        diss_genes = list(DISSOCIATION_STRESS_MARKERS)
    if "score_hr_repair" not in adata.obs.columns:
        adata, hr_genes = _score_extra_panel(adata, HR_REPAIR_MARKERS, "score_hr_repair")
    else:
        hr_genes = list(HR_REPAIR_MARKERS)
    if "score_cell_cycle" not in adata.obs.columns:
        adata, cc_genes = _score_extra_panel(adata, CELL_CYCLE_MARKERS, "score_cell_cycle")
    else:
        cc_genes = list(CELL_CYCLE_MARKERS)

    per_cluster: dict[str, Any] = {}
    for cl in (cluster_a, cluster_b):
        sub = adata.obs[cluster_key_vals == cl]
        malignant = sub[sub["is_malignant"]]

        dataset_counts = sub["dataset_name"].value_counts()
        malignant_dataset_counts = malignant["dataset_name"].value_counts() if len(malignant) else pd.Series(dtype=int)
        drug_exposed_by_dataset = (
            malignant.groupby("dataset_name", observed=True)["treatment_class"]
            .apply(lambda s: s.isin(["drug_exposed", "resistant_derivative"]).mean())
            if len(malignant) else pd.Series(dtype=float)
        )
        resistance_by_dataset = (
            malignant.groupby("dataset_name", observed=True)["resistance_score"].mean() if len(malignant) else pd.Series(dtype=float)
        )

        per_cluster[cl] = {
            "n_cells": _tag(int(len(sub)), "OBSERVED"),
            "n_malignant_cells": _tag(int(malignant.shape[0]), "COMPUTED"),
            "malignant_fraction": _tag(float(sub["is_malignant"].mean()), "COMPUTED"),
            "resistance_score_malignant_only": _tag(float(malignant["resistance_score"].mean()) if len(malignant) else None, "COMPUTED"),
            "resistance_score_all_cells": _tag(float(sub["resistance_score"].mean()), "COMPUTED"),
            "resistance_components_malignant_only": _tag(_malignant_only_summary(sub, _RESISTANCE_COMPONENT_COLS), "COMPUTED"),
            "subtype_scores_malignant_only": _tag(_malignant_only_summary(sub, _SUBTYPE_SCORE_COLS), "COMPUTED"),
            "dominant_subtype_malignant_only": _tag(
                str(malignant["sclc_subtype"].astype(str).mode().iloc[0]) if len(malignant) else None, "COMPUTED",
            ),
            "hr_repair_score_malignant_only": _tag(float(malignant["score_hr_repair"].mean()) if len(malignant) and hr_genes else None, "COMPUTED"),
            "cell_cycle_score_malignant_only": _tag(float(malignant["score_cell_cycle"].mean()) if len(malignant) and cc_genes else None, "COMPUTED"),
            "dissociation_stress_score_malignant_only": _tag(
                float(malignant["score_dissociation_stress"].mean()) if len(malignant) and diss_genes else None, "COMPUTED",
            ),
            "dissociation_stress_score_all_cells": _tag(
                float(sub["score_dissociation_stress"].mean()) if diss_genes else None, "COMPUTED",
            ),
            "drug_exposed_fraction_malignant": _tag(
                float(malignant["treatment_class"].isin(["drug_exposed", "resistant_derivative"]).mean()) if len(malignant) else None,
                "OBSERVED (parsed from real GEO sample names)",
            ),
            "n_distinct_datasets": _tag(int(sub["dataset_name"].nunique()), "OBSERVED"),
            "n_distinct_datasets_malignant": _tag(int(malignant["dataset_name"].nunique()) if len(malignant) else 0, "OBSERVED"),
            "top_dataset_fraction": _tag(float(dataset_counts.max() / dataset_counts.sum()) if len(dataset_counts) else None, "OBSERVED"),
            "cells_per_dataset": _tag({str(k): int(v) for k, v in dataset_counts.items()}, "OBSERVED"),
            "malignant_cells_per_dataset": _tag({str(k): int(v) for k, v in malignant_dataset_counts.items()}, "COMPUTED"),
            "drug_exposed_fraction_per_dataset": _tag({str(k): float(v) for k, v in drug_exposed_by_dataset.items()}, "OBSERVED"),
            "resistance_score_per_dataset": _tag({str(k): float(v) for k, v in resistance_by_dataset.items()}, "COMPUTED"),
        }

    # --- Top marker-gene comparison (already computed by Phase 3, read not recomputed) ---
    marker_overlap: dict[str, Any] = {}
    if "rank_genes_leiden" in adata.uns and "names" in adata.uns["rank_genes_leiden"]:
        names = adata.uns["rank_genes_leiden"]["names"]
        if cluster_a in names.dtype.names and cluster_b in names.dtype.names:
            top_a = list(names[cluster_a][:30])
            top_b = list(names[cluster_b][:30])
            shared = sorted(set(top_a) & set(top_b))
            marker_overlap = {
                "top30_markers_a": _tag(top_a, "COMPUTED"),
                "top30_markers_b": _tag(top_b, "COMPUTED"),
                "shared_top30_markers": _tag(shared, "COMPUTED"),
                "jaccard_top30": _tag(len(shared) / len(set(top_a) | set(top_b)), "COMPUTED"),
                "cluster_a_dissociation_artifact_flag": _tag(
                    len(set(top_a[:20]) & set(DISSOCIATION_STRESS_MARKERS)) >= 8,
                    "INFERRED (>=8/20 top markers are canonical dissociation-stress genes -- van den Brink et al. 2017)",
                ),
                "cluster_b_dissociation_artifact_flag": _tag(
                    len(set(top_b[:20]) & set(DISSOCIATION_STRESS_MARKERS)) >= 8,
                    "INFERRED (>=8/20 top markers are canonical dissociation-stress genes -- van den Brink et al. 2017)",
                ),
            }

    # --- Pseudobulk profile correlation + DE between the two clusters (malignant cells only) ---
    pseudobulk_config = pseudobulk_config or PseudobulkConfig()
    pseudobulk_result: dict[str, Any] = {}
    try:
        malignant_mask = adata.obs["is_malignant"].to_numpy() & cluster_key_vals.isin([cluster_a, cluster_b]).to_numpy()
        import scipy.sparse as sp
        import anndata as ad_mod
        counts = adata.layers["counts"]
        if not sp.issparse(counts):
            counts = sp.csr_matrix(counts)
        idx = np.flatnonzero(malignant_mask)
        minimal = ad_mod.AnnData(
            X=counts[idx].tocsr(),
            obs=adata.obs.iloc[idx][["dataset_name", cluster_key]].copy(),
            var=adata.var[[]].copy(),
        )
        minimal.layers["counts"] = minimal.X.copy()

        pb = build_pseudobulk(minimal, ["dataset_name", cluster_key], pseudobulk_config)
        results_df, de_stats = run_pseudobulk_de(pb, cluster_key, cluster_a, cluster_b, pseudobulk_config)

        # Bulk profile similarity: mean log-CPM per gene per cluster, Spearman correlation.
        counts_arr = np.asarray(pb.layers["counts"])
        lib = counts_arr.sum(axis=1, keepdims=True)
        lib = np.where(lib == 0, 1, lib)
        log_cpm = np.log1p(counts_arr / lib * 1e6)
        cluster_labels = pb.obs[cluster_key].to_numpy()
        mean_a = log_cpm[cluster_labels == cluster_a].mean(axis=0)
        mean_b = log_cpm[cluster_labels == cluster_b].mean(axis=0)
        from scipy.stats import spearmanr
        profile_rho = float(spearmanr(mean_a, mean_b).correlation)

        pseudobulk_result = {
            "de_stats": _tag(de_stats, "COMPUTED (pydeseq2, sample-level replication)"),
            "top_up_in_a": _tag(de_stats.get("top_up_genes", []), "COMPUTED"),
            "top_up_in_b": _tag(de_stats.get("top_down_genes", []), "COMPUTED"),
            "pseudobulk_profile_spearman_correlation": _tag(
                profile_rho, "COMPUTED (whole-transcriptome pseudobulk profile similarity, malignant cells only)",
            ),
        }
    except (PseudobulkError, KeyError) as exc:
        # Narrowed from a bare `except Exception` (DEF-025/STAT-005): these are
        # the two EXPECTED failure modes (a documented pseudobulk-construction
        # problem, e.g. too few replicates; or a missing obs column/layer for
        # this specific cluster pair) -- anything else (AttributeError,
        # TypeError, etc.) is a real bug and must propagate, not be silently
        # reported as if this comparison were merely "skipped."
        logger.warning("Pseudobulk comparison between %s and %s failed/skipped: %s", cluster_a, cluster_b, exc)
        pseudobulk_result = {"error": str(exc), "error_type": type(exc).__name__}

    result: dict[str, Any] = {
        "cluster_a": cluster_a,
        "cluster_b": cluster_b,
        "per_cluster": per_cluster,
        "marker_gene_comparison": marker_overlap,
        "pseudobulk_comparison": pseudobulk_result,
        "extra_panels_used": {
            "dissociation_stress_markers": diss_genes,
            "hr_repair_markers": hr_genes,
            "cell_cycle_markers": cc_genes,
        },
    }

    logger.info(
        "Cluster comparison %s vs %s: resistance(malignant)=%.3f vs %.3f, dissociation_stress(malignant)=%.3f vs %.3f, "
        "pseudobulk profile rho=%.3f",
        cluster_a, cluster_b,
        per_cluster[cluster_a]["resistance_score_malignant_only"]["value"] or float("nan"),
        per_cluster[cluster_b]["resistance_score_malignant_only"]["value"] or float("nan"),
        per_cluster[cluster_a]["dissociation_stress_score_malignant_only"]["value"] or float("nan"),
        per_cluster[cluster_b]["dissociation_stress_score_malignant_only"]["value"] or float("nan"),
        pseudobulk_result.get("pseudobulk_profile_spearman_correlation", {}).get("value", float("nan")),
    )

    return result


def leave_one_sample_out_sensitivity(adata: "AnnData", cluster: str, cluster_key: str = "leiden") -> dict[str, Any]:
    """
    For `cluster`'s malignant-only mean resistance_score, recomputes the
    mean with each contributing dataset_name excluded in turn -- answers
    "does this cluster's resistance signal survive removal of any one
    sample?" (Part D).
    """

    sub = adata.obs[adata.obs[cluster_key].astype(str) == str(cluster)]
    malignant = sub[sub["is_malignant"]]
    if malignant.empty:
        raise ValidationError(f"Cluster {cluster!r} has no malignant cells.")

    full_mean = float(malignant["resistance_score"].mean())
    datasets = sorted(malignant["dataset_name"].astype(str).unique())

    loo_results = []
    for ds in datasets:
        remaining = malignant[malignant["dataset_name"].astype(str) != ds]
        if remaining.empty:
            continue
        loo_results.append({
            "excluded_dataset": ds,
            "n_cells_excluded": int((malignant["dataset_name"].astype(str) == ds).sum()),
            "mean_resistance_score_without": float(remaining["resistance_score"].mean()),
            "delta_from_full": float(remaining["resistance_score"].mean() - full_mean),
        })

    deltas = [r["delta_from_full"] for r in loo_results]
    return {
        "cluster": str(cluster),
        "n_contributing_datasets": len(datasets),
        "full_malignant_mean_resistance_score": full_mean,
        "leave_one_out": loo_results,
        "max_abs_delta": float(max(abs(d) for d in deltas)) if deltas else 0.0,
        "single_sample_driven": bool(deltas and max(abs(d) for d in deltas) > 0.5 * abs(full_mean)) if full_mean else False,
    }


__all__ = [
    "compare_two_clusters", "leave_one_sample_out_sensitivity",
    "DISSOCIATION_STRESS_MARKERS", "HR_REPAIR_MARKERS", "CELL_CYCLE_MARKERS",
]
