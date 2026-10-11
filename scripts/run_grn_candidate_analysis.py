"""
CELL-RESET v8.0
================

Post-processing for the real Gate D GRN run: network QC (Part J),
discovery-stage candidate scoring (Part K), and DepMap validation of
those candidates (Part N) -- run once, against the saved network edge
table, not recomputing the GRN itself.

Usage: python scripts/run_grn_candidate_analysis.py
"""

from __future__ import annotations

import json
import logging

import pandas as pd

from cellreset.constants import RESULTS_DIR
from cellreset.grn.network_qc import summarize_network
from cellreset.grn.candidate_scoring import score_candidates
from cellreset.grn.depmap_validation import validate_candidates_against_depmap
from cellreset.grn.priority_targets import build_priority_target_genes
from cellreset.grn.types import GenePanelConfig
from cellreset.validation.tf_panel import run_tf_coverage_report
from cellreset.ingestion.save import save_json

logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")
logger = logging.getLogger("grn_candidates")


def main() -> None:
    network_path = RESULTS_DIR / "reports" / "grn" / "grn_network_edges.csv"
    network = pd.read_csv(network_path)
    logger.info("Loaded network: %d edges", len(network))

    qc = summarize_network(network, top_n=30)
    logger.info("Network QC: %d unique regulators, %d unique targets", qc["n_unique_regulators"], qc["n_unique_targets"])

    priority_genes, provenance = build_priority_target_genes()

    # SCLC-priority TFs, reused from the tf_panel config (named regulators check).
    from cellreset.grn.types import GenePanelConfig as _GPC  # noqa
    from cellreset.validation.types import TFPanelConfig
    sclc_priority_tfs = set(TFPanelConfig().sclc_priority_tfs)

    # DEF-034 fix: use the DE-specific and trajectory-specific gene
    # sets individually, not the full merged target panel for both --
    # the merged set was previously passed as BOTH arguments, which
    # made the two "independent evidence" columns identical for every
    # candidate by construction (see priority_targets.py's provenance
    # docstring note). These two sources are still each a SUBSET of the
    # network's own target panel (by construction -- see
    # priority_targets.py's module docstring), so overlap counts
    # remain partially mechanical pre-pruning; this fix removes the
    # literal duplication but does not remove that deeper target-panel
    # dependency, which is a documented limitation, not something this
    # fix claims to resolve.
    by_source = provenance.get("gene_sets_by_source", {})
    de_evidence_genes = set(by_source.get("cluster5_vs_7_pseudobulk_de_top", []))
    trajectory_evidence_genes = set(by_source.get("trajectory_associated_genes", []))

    candidates = score_candidates(
        network, qc,
        de_evidence_genes=de_evidence_genes, trajectory_evidence_genes=trajectory_evidence_genes,
        sclc_priority_tfs=sclc_priority_tfs, top_n=30,
    )
    logger.info("Scored %d discovery-stage candidates. Top 5: %s", len(candidates), [c["regulator"] for c in candidates[:5]])

    top_candidate_genes = [c["regulator"] for c in candidates[:15]]
    depmap_result = validate_candidates_against_depmap(top_candidate_genes)
    logger.info("DepMap validation run for top %d candidates.", len(top_candidate_genes))

    output = {"network_qc": qc, "candidates": candidates, "depmap_validation": depmap_result}
    save_json(output, RESULTS_DIR / "reports" / "grn" / "candidate_analysis.json")
    logger.info("Saved candidate_analysis.json")


if __name__ == "__main__":
    main()
