"""
CELL-RESET v8.0
================

types.py

Shared data structures used throughout the Phase 2 preprocessing
pipeline. Mirrors the design of cellreset/ingestion/types.py: plain
dataclasses, no business logic.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any


# =============================================================================
# Configuration
# =============================================================================

@dataclass(slots=True)
class QCConfig:
    """
    Thresholds/parameters used to compute QC metrics and flag outliers.
    """

    mito_prefixes: tuple[str, ...] = ("MT-",)
    ribo_prefixes: tuple[str, ...] = ("RPS", "RPL")

    # MAD-based adaptive outlier detection (sc-best-practices convention):
    # a cell is flagged if any of n_genes/total_counts/pct_counts_mt is
    # more than `n_mads` median-absolute-deviations from the median.
    n_mads: float = 5.0


@dataclass(slots=True)
class FilterConfig:
    """
    Configurable cell- and gene-filtering thresholds. Every threshold is
    independently overridable via config/preprocessing.yaml; `None`
    disables that particular check.
    """

    # Cell filters
    min_genes_per_cell: int | None = 200
    min_counts_per_cell: int | None = None
    max_counts_per_cell: int | None = None
    max_pct_mito: float | None = 20.0
    max_pct_ribo: float | None = 100.0
    min_complexity: float | None = None
    drop_mad_outliers: bool = False

    # Gene filters
    min_cells_per_gene: int | None = 3
    min_counts_per_gene: int | None = None
    drop_constant_genes: bool = True


@dataclass(slots=True)
class NormalizationConfig:
    """
    Normalization/log-transform/scaling parameters.
    """

    # None => scanpy default (normalize each cell to the median total
    # count across cells), the standard library-size normalization.
    target_sum: float | None = None
    log_transform: bool = True
    scale: bool = True
    max_value: float | None = 10.0


@dataclass(slots=True)
class HVGConfig:
    """
    Highly-variable-gene selection parameters.
    """

    n_top_genes: int = 2000
    flavor: str = "seurat"
    batch_key: str | None = "dataset_name"


@dataclass(slots=True)
class BatchCorrectionConfig:
    """
    Batch-correction parameters.
    """

    method: str = "harmony"
    batch_key: str = "dataset_name"
    n_pcs: int = 50


@dataclass(slots=True)
class IntegrationConfig:
    """
    Cross-dataset integration parameters.

    `exclude_datasets` lets specific per-dataset outputs (matched by
    Phase 1 dataset name, i.e. the h5ad filename stem) sit out of the
    common-gene-space harmonization + integration step -- e.g. a dataset
    on a reduced/targeted gene panel, or one so heavily QC-filtered it
    would collapse the intersection for everyone else. Excluded datasets
    still get their own per-sample QC/filter/report output; they are
    simply never concatenated into the integrated object.
    """

    exclude_datasets: tuple[str, ...] = ()


@dataclass(slots=True)
class PreprocessingConfig:
    """
    Full Phase 2 configuration bundle.
    """

    qc: QCConfig = field(default_factory=QCConfig)
    filtering: FilterConfig = field(default_factory=FilterConfig)
    normalization: NormalizationConfig = field(default_factory=NormalizationConfig)
    hvg: HVGConfig = field(default_factory=HVGConfig)
    batch_correction: BatchCorrectionConfig = field(default_factory=BatchCorrectionConfig)
    integration: IntegrationConfig = field(default_factory=IntegrationConfig)


# =============================================================================
# Results
# =============================================================================

@dataclass(slots=True)
class QCSummary:
    """
    Per-dataset QC summary (JSON-serializable via dataclasses.asdict).
    """

    dataset_name: str

    n_cells: int
    n_genes: int

    median_genes_per_cell: float
    median_counts_per_cell: float
    median_pct_mito: float
    median_pct_ribo: float
    median_complexity: float

    n_mad_outlier_cells: int

    n_low_abundance_genes: int
    n_duplicate_genes: int
    n_constant_genes: int
    n_invalid_genes: int

    n_duplicate_cells: int
    missing_values_pct: float

    warnings: list[str] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)


@dataclass(slots=True)
class FilterStats:
    """
    Before/after counts recorded by one filtering pass.
    """

    dataset_name: str

    cells_before: int
    cells_after: int
    cells_removed: int

    genes_before: int
    genes_after: int
    genes_removed: int

    removal_reasons: dict[str, int] = field(default_factory=dict)


@dataclass(slots=True)
class DatasetPreprocessingResult:
    """
    Result of preprocessing one dataset (QC -> filter), mirrors
    ingestion's PipelineResult / fail-safe-per-dataset design.
    """

    dataset_name: str
    success: bool

    output_path: str | None = None
    qc_summary_path: str | None = None

    runtime_seconds: float = 0.0
    message: str = ""

    qc_summary: dict[str, Any] | None = None
    filter_stats: dict[str, Any] | None = None


__all__ = [
    "QCConfig",
    "FilterConfig",
    "NormalizationConfig",
    "HVGConfig",
    "BatchCorrectionConfig",
    "IntegrationConfig",
    "PreprocessingConfig",
    "QCSummary",
    "FilterStats",
    "DatasetPreprocessingResult",
]
