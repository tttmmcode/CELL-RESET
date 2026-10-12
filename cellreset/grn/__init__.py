"""
CELL-RESET v8.0
================

cellreset.grn

Phase 5: GRN input construction (TF panel + Phase-1-raw-recovered
expression), a principled malignant-cell subsample, and GRNBoost2
(arboreto) network inference -- smoke-tested before any full run.

Does not modify cellreset.annotation, cellreset.validation, or
cellreset.trajectory -- reads their saved outputs and reuses their
tested infrastructure (marker_expression.py, tf_panel.py) directly.
"""

from __future__ import annotations

from .exceptions import GRNError, PruningError, DepMapSubtypeCheckError
from .types import GRNConfig, PruningConfig
from .pruning import prune_top_k_per_target, prune_percentile_per_target
from .ranking_comparison import full_regulator_ranking, compare_rankings, regulator_detail
from .confounder_analysis import (
    STRESS_GENE_SET_BROAD, STRESS_GENE_SET_NARROW, exclude_regulators, exclude_targets,
)
from .depmap_subtype_check import (
    MIN_RELIABLE_EXPECTED_COUNT, score_cell_line_subtypes, compare_subtype_distributions, exact_multinomial_gof_pvalue,
)
from .grn011_confounders import (
    categorical_composition_chisquare, dataset_composition, regulator_depth_correlation,
)
from .reg004_scoring import score_candidates_full_evidence
from .reg005_decision_rule import (
    DOES_NOT_MEET, INSUFFICIENT_EVIDENCE, MEETS_CRITERIA, apply_minimum_evidence_rule, apply_rule_to_candidate_list,
)

__all__ = [
    "GRNError", "GRNConfig", "PruningError", "PruningConfig", "DepMapSubtypeCheckError",
    "prune_top_k_per_target", "prune_percentile_per_target",
    "full_regulator_ranking", "compare_rankings", "regulator_detail",
    "STRESS_GENE_SET_BROAD", "STRESS_GENE_SET_NARROW", "exclude_regulators", "exclude_targets",
    "score_cell_line_subtypes", "compare_subtype_distributions", "exact_multinomial_gof_pvalue",
    "MIN_RELIABLE_EXPECTED_COUNT",
    "categorical_composition_chisquare", "dataset_composition", "regulator_depth_correlation",
    "score_candidates_full_evidence",
    "apply_minimum_evidence_rule", "apply_rule_to_candidate_list",
    "MEETS_CRITERIA", "DOES_NOT_MEET", "INSUFFICIENT_EVIDENCE",
]
