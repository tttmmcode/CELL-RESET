"""
CELL-RESET v8.0
================

integration.py

Multi-dataset harmonization and integration.

Pipeline position: operates on the raw-count AnnData objects produced by
each dataset's own QC + filtering pass (see filtering.filter_dataset),
*before* normalization -- so there is no `.raw`/`.layers["counts"]` state
to worry about losing here; normalization runs once, after integration,
on the combined object (see pipeline.py for the full ordering).

IMPORTANT: anndata.concat() drops `.uns` by default (uns_merge=None).
Per-dataset provenance is therefore captured explicitly into
`integrated.uns["cellreset_provenance"]` *after* concat, keyed by
dataset name, rather than relying on concat's uns_merge machinery -- this
is a deliberate design decision, not an oversight (see TEST 9 of the
Phase 1 audit, which flagged exactly this anndata.concat pitfall).
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Sequence
import logging

import anndata as ad

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import IntegrationError

logger = logging.getLogger(__name__)


# =============================================================================
# Common gene space
# =============================================================================

def harmonize_gene_space(
    adatas: Sequence["AnnData"],
    dataset_names: Sequence[str],
) -> tuple[list["AnnData"], dict[str, Any]]:
    """
    Subset every dataset to the intersection of all gene sets, in a
    fixed (sorted) order so the result is identical across runs
    regardless of Python's hash-randomized set iteration order.

    Returns the harmonized AnnData list (copies -- inputs untouched)
    plus a stats dict recording the common gene count and each
    dataset's gene count before/after.
    """

    if not adatas:
        raise IntegrationError("harmonize_gene_space() received no datasets.")

    gene_sets = [set(a.var_names) for a in adatas]
    common = set.intersection(*gene_sets)

    if not common:
        raise IntegrationError("No genes are shared across all datasets -- cannot harmonize gene space.")

    common_sorted = sorted(common)

    harmonized = []
    per_dataset: dict[str, Any] = {}

    for name, adata in zip(dataset_names, adatas):
        per_dataset[name] = {
            "genes_before": adata.n_vars,
            "genes_after": len(common_sorted),
        }
        harmonized.append(adata[:, common_sorted].copy())

    stats = {
        "n_common_genes": len(common_sorted),
        "per_dataset": per_dataset,
    }

    logger.info(
        "Harmonized gene space across %d datasets: %d common genes",
        len(adatas),
        len(common_sorted),
    )

    return harmonized, stats


# =============================================================================
# Integration
# =============================================================================

def integrate_datasets(
    adatas: Sequence["AnnData"],
    dataset_names: Sequence[str],
    source_hints: Sequence[str | None],
    categories: Sequence[str | None] | None = None,
) -> tuple["AnnData", dict[str, Any]]:
    """
    Concatenate already gene-harmonized datasets into one AnnData,
    attaching batch/source/dataset obs labels and preserving per-dataset
    provenance explicitly in `.uns["cellreset_provenance"]`.
    """

    if not adatas:
        raise IntegrationError("integrate_datasets() received no datasets.")

    if categories is None:
        categories = [None] * len(adatas)

    prepared = []
    provenance: dict[str, Any] = {}

    for adata, name, hint, category in zip(adatas, dataset_names, source_hints, categories):
        adata = adata.copy()
        adata.obs["dataset_name"] = name
        adata.obs["source_hint"] = hint or "unknown"
        adata.obs["batch"] = name
        adata.obs["category"] = category or "unknown"

        provenance[name] = dict(adata.uns.get("cellreset_metadata", {}))
        prepared.append(adata)

    try:
        integrated = ad.concat(
            prepared,
            join="inner",
            index_unique="-",
            keys=list(dataset_names),
            uns_merge=None,
        )
    except Exception as exc:
        raise IntegrationError(f"anndata.concat failed during integration: {exc}") from exc

    # anndata.concat() drops .uns by default -- restore provenance
    # explicitly rather than relying on uns_merge (see module docstring).
    integrated.uns["cellreset_provenance"] = provenance

    stats = {
        "n_datasets": len(dataset_names),
        "dataset_names": list(dataset_names),
        "n_cells_total": integrated.n_obs,
        "n_genes_common": integrated.n_vars,
        "cells_per_dataset": {
            name: int((integrated.obs["dataset_name"] == name).sum()) for name in dataset_names
        },
    }
    integrated.uns["cellreset_integration"] = stats

    logger.info(
        "Integrated %d datasets: %d cells x %d genes",
        len(dataset_names),
        integrated.n_obs,
        integrated.n_vars,
    )

    return integrated, stats


__all__ = [
    "harmonize_gene_space",
    "integrate_datasets",
]
