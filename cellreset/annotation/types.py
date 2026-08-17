"""
CELL-RESET v8.0
================

types.py

Shared data structures and literature-grounded marker gene panels used
throughout the Phase 3 cell-state annotation pipeline. Mirrors the
design of cellreset/preprocessing/types.py: plain dataclasses, no
business logic.

Marker panel provenance
------------------------
- Cell-type markers: standard scRNA-seq lineage markers (Tirosh-style
  immune/stromal/epithelial panels), PTPRC as the canonical
  malignant-vs-immune gate.
- SCLC molecular subtype markers: Rudin et al. 2019 Nat Rev Cancer
  ("Molecular subtypes of small cell lung cancer") and Gay et al. 2021
  Cancer Cell ("Patterns of transcription factor programs and immune
  pathway activation define four major subtypes of SCLC with distinct
  therapeutic vulnerabilities"). SCLC-Y/YAP1 is the lowest-confidence
  of the four subtypes in the literature -- Gay et al. replaced it with
  an inflamed-signature-defined "SCLC-I" in most follow-up work because
  YAP1 protein/RNA concordance is weaker and less reproducible across
  cohorts than ASCL1/NEUROD1/POU2F3. It is implemented here because the
  Phase 3 checklist explicitly asks for YAP1 populations, but subtype.py
  documents this caveat and cross-checks it against a non-NE/mesenchymal
  signature rather than treating YAP1 alone as definitive.
- Resistance markers: SLFN11 (Zoppoli et al. 2012 PNAS; Lok et al. 2017
  Clin Cancer Res -- low SLFN11 is the single best-validated
  platinum/PARPi chemosensitivity biomarker in SCLC), MYC-family /
  NE-to-non-NE plasticity (Ireland et al. 2020 Cancer Cell -- "MYC
  drives temporal evolution of small cell lung cancer subtypes"),
  classic MDR efflux pumps, anti-apoptotic BCL2-family genes (SCLC is
  characteristically BCL2-high), and DNA-damage-response genes
  (CHEK1/ATR/WEE1 -- also the direct drug targets of two treatment
  conditions actually present in this cohort, see resistance.py).
"""

from __future__ import annotations

from dataclasses import dataclass, field


# =============================================================================
# Marker gene panels (domain knowledge constants)
# =============================================================================

# Part 6: cell-type / lineage markers. Deliberately excludes PECAM1 (missing
# from Phase 1 raw output in 19/24 integrated datasets -- see the Phase 3
# marker-availability audit in marker_expression.py) in favor of CLDN5,
# which is present in all 27 raw Phase 1 outputs.
CELL_TYPE_MARKERS: dict[str, tuple[str, ...]] = {
    "malignant_ne": ("EPCAM", "NCAM1", "CHGA", "SYP", "INSM1", "DLL3", "ASCL1", "KRT8", "KRT18", "KRT19"),
    "t_cell": ("CD3D", "CD3E", "CD3G", "CD2", "CD8A", "CD4"),
    "b_cell": ("CD79A", "CD79B", "MS4A1", "CD19"),
    "myeloid": ("CD14", "LYZ", "ITGAM", "CSF1R", "FCGR3A", "CD68"),
    "nk_cell": ("NKG7", "GNLY", "KLRD1"),
    "fibroblast": ("COL1A2", "DCN", "LUM", "PDGFRB", "PDGFRA"),
    "endothelial": ("CLDN5", "VWF", "CDH5"),
}

# The single canonical malignant-vs-immune discriminator (SCLC tumor cells
# are PTPRC-negative; every hematopoietic lineage above is PTPRC-positive).
IMMUNE_GATE_MARKER = "PTPRC"

# Part 7: SCLC molecular subtype markers. Each panel intentionally uses the
# subtype-DEFINING genes only (not shared pan-neuroendocrine genes like
# CHGA/SYP/NCAM1/INSM1), so the four scores stay discriminative rather than
# all co-varying with overall NE identity. Pan-NE identity is scored
# separately (NEUROENDOCRINE_MARKERS) as an orthogonal axis used to sanity
# check A/N (NE-high) vs P/Y (NE-low) calls and to flag non-NE/ambiguous cells.
SCLC_SUBTYPE_MARKERS: dict[str, tuple[str, ...]] = {
    "SCLC-A": ("ASCL1", "DLL3", "SOX2"),
    "SCLC-N": ("NEUROD1", "MYC"),
    "SCLC-P": ("POU2F3", "ASCL2", "AVIL", "GNAT3", "TRPM5"),
    "SCLC-Y": ("YAP1", "WWTR1", "VIM"),
}

NEUROENDOCRINE_MARKERS: tuple[str, ...] = ("CHGA", "SYP", "INSM1", "NCAM1")

# Part 8: therapy-resistance marker components. SLFN11 is scored separately
# and inverted (low SLFN11 = high resistance) rather than folded into the
# composite panel, since it is the single most literature-validated signal
# and averaging it with weaker/noisier components would dilute it.
RESISTANCE_MARKERS: dict[str, tuple[str, ...]] = {
    "mdr_efflux": ("ABCB1", "ABCC1", "ABCG2"),
    "apoptosis_evasion": ("BCL2", "MCL1", "BCL2L1"),
    "myc_activity": ("MYC", "MYCL", "MYCN"),
    "emt_plasticity": ("VIM", "ZEB1", "SNAI2"),
    "dna_damage_response": ("CHEK1", "ATR", "WEE1"),
}
CHEMOSENSITIVITY_MARKER = "SLFN11"

# Union of every marker gene Phase 3 needs -- what marker_expression.py
# sources from Phase 1 raw outputs (see that module's docstring for why).
def _all_marker_genes() -> tuple[str, ...]:
    genes: set[str] = {IMMUNE_GATE_MARKER, CHEMOSENSITIVITY_MARKER, *NEUROENDOCRINE_MARKERS}
    for panel in CELL_TYPE_MARKERS.values():
        genes.update(panel)
    for panel in SCLC_SUBTYPE_MARKERS.values():
        genes.update(panel)
    for panel in RESISTANCE_MARKERS.values():
        genes.update(panel)
    return tuple(sorted(genes))


ALL_MARKER_GENES: tuple[str, ...] = _all_marker_genes()


# =============================================================================
# Configuration
# =============================================================================

@dataclass(slots=True)
class PCAConfig:
    """
    Part 2 -- PCA variance-analysis parameters.

    Recomputes PCA from the same HVG-subset/scaled input Phase 2 used
    (deterministic, random_state=0) purely to recover per-PC variance
    -- Phase 2 discarded `.uns["pca"]` when it copied only the embedding
    array back onto the integrated object. Does NOT rerun Harmony;
    downstream steps use the existing `X_pca_harmony` embedding.
    """

    max_pcs: int = 50
    random_state: int = 0
    # A PC is past the "elbow" once its variance-ratio drops below this
    # fraction of the first PC's variance ratio (simple, standard
    # scree-plot heuristic -- see dimensionality.py).
    elbow_relative_threshold: float = 0.10


@dataclass(slots=True)
class NeighborsConfig:
    """
    Part 3 -- nearest-neighbor graph parameters.
    """

    use_rep: str = "X_pca_harmony"
    n_neighbors: int = 15
    metric: str = "euclidean"
    random_state: int = 0
    # Alternative n_neighbors values compared for the "optimal parameters"
    # diagnostic (connectivity / isolated-node fraction), see neighbors.py.
    candidate_n_neighbors: tuple[int, ...] = (10, 15, 30)


@dataclass(slots=True)
class UMAPConfig:
    """
    Part 4 -- UMAP embedding parameters.
    """

    min_dist: float = 0.5
    spread: float = 1.0
    random_state: int = 0


@dataclass(slots=True)
class ClusteringConfig:
    """
    Part 5 -- Leiden clustering parameters.

    A resolution sweep is always run (for the "optimal resolution"
    diagnostic); `default_resolution` is the fallback used if the sweep
    is inconclusive.
    """

    resolutions: tuple[float, ...] = (0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5)
    default_resolution: float = 0.8
    flavor: str = "igraph"
    n_iterations: int = 2
    random_state: int = 0
    # Silhouette is computed on a random subsample for tractability on
    # 100k+ cells (mirrors preprocessing/batch_correction.py's pattern).
    silhouette_max_cells: int = 5000
    # Relative drop from the best sweep silhouette still considered part
    # of the "robustness plateau" -- among candidates within tolerance,
    # the finest-granularity one is recommended rather than the raw
    # silhouette argmax (see clustering.py module docstring for why).
    silhouette_tolerance: float = 0.25
    # Clusters smaller than this many cells are flagged (not dropped) as
    # "small populations" in the report -- still analyzed, just labeled.
    small_cluster_cell_threshold: int = 50


@dataclass(slots=True)
class MarkerAnalysisConfig:
    """
    Part 10 -- differential expression / marker ranking parameters.
    """

    method: str = "wilcoxon"
    n_genes: int = 50
    # At large per-cluster cell counts, Wilcoxon p-values reach
    # significance for very small effect sizes -- 1.0 (the conventional
    # >=2-fold-change bar) keeps "significant marker" biologically
    # meaningful rather than a near-universal statistical artifact.
    min_log2fc: float = 1.0
    max_pval_adj: float = 0.05


@dataclass(slots=True)
class CellTypeConfig:
    """
    Part 6 -- cell-type annotation thresholds.
    """

    # A cell is called malignant if its malignant_ne score exceeds this
    # AND its PTPRC (immune gate) expression is at/below background.
    malignant_score_threshold: float = 0.1
    immune_ptprc_expressed_threshold: float = 0.5  # log1p-normalized units
    # A non-malignant cell is assigned to whichever lineage panel scores
    # highest, provided that score clears this floor; otherwise "unclassified".
    lineage_score_threshold: float = 0.1


@dataclass(slots=True)
class SubtypeConfig:
    """
    Part 7 -- SCLC molecular subtype calling thresholds.
    """

    # A cell needs at least one subtype score above this floor to receive
    # any subtype call; below it (and below the NE floor) => "non-NE/ambiguous".
    subtype_score_threshold: float = 0.1
    neuroendocrine_score_threshold: float = 0.1
    # Top-two subtype scores within this margin of each other => "hybrid".
    hybrid_margin: float = 0.05


@dataclass(slots=True)
class ResistanceConfig:
    """
    Part 8 -- therapy-resistance scoring thresholds.
    """

    # Composite resistance score (z-scored components averaged, SLFN11
    # inverted and included) percentile cutoffs used to bucket cells.
    resistant_percentile: float = 0.75
    sensitive_percentile: float = 0.25


@dataclass(slots=True)
class AnnotationConfig:
    """
    Full Phase 3 configuration bundle.
    """

    pca: PCAConfig = field(default_factory=PCAConfig)
    neighbors: NeighborsConfig = field(default_factory=NeighborsConfig)
    umap: UMAPConfig = field(default_factory=UMAPConfig)
    clustering: ClusteringConfig = field(default_factory=ClusteringConfig)
    markers: MarkerAnalysisConfig = field(default_factory=MarkerAnalysisConfig)
    celltype: CellTypeConfig = field(default_factory=CellTypeConfig)
    subtype: SubtypeConfig = field(default_factory=SubtypeConfig)
    resistance: ResistanceConfig = field(default_factory=ResistanceConfig)


__all__ = [
    "CELL_TYPE_MARKERS",
    "IMMUNE_GATE_MARKER",
    "SCLC_SUBTYPE_MARKERS",
    "NEUROENDOCRINE_MARKERS",
    "RESISTANCE_MARKERS",
    "CHEMOSENSITIVITY_MARKER",
    "ALL_MARKER_GENES",
    "PCAConfig",
    "NeighborsConfig",
    "UMAPConfig",
    "ClusteringConfig",
    "MarkerAnalysisConfig",
    "CellTypeConfig",
    "SubtypeConfig",
    "ResistanceConfig",
    "AnnotationConfig",
]
