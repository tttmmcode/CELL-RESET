"""
CELL-RESET v8.0
================

DOC-003: generates the one figure the project's headline Phase 5 result
(REG-005's 0/30 decision-rule outcome) did not yet have. Reads only the
already-saved `reg004_reg005_candidate_table.csv` -- no h5ad load, no
model fit, safe to run alongside any other job.

Usage: python scripts/generate_reg005_figure.py
"""

from __future__ import annotations

import csv

import matplotlib.pyplot as plt
import numpy as np

from cellreset.constants import RESULTS_DIR

SRC = RESULTS_DIR / "reports" / "phase5_grn011_2026-10-12" / "reg004_reg005_candidate_table.csv"
OUT_DIR = RESULTS_DIR / "figures" / "grn"

CRITERIA = [
    ("network_centrality_top15", "Centrality\n(rank<=15)"),
    ("not_dissociation_stress_gene", "Not a\nstress gene"),
    ("depmap_validation", "DepMap\nsignificant"),
    ("seed_stability", "Seed\nstable"),
    ("dominant_dataset_composition_stability", "Composition\nstable"),
]


def _passes(row: dict, clause_key: str) -> bool | None:
    if clause_key == "network_centrality_top15":
        return int(row["pruned_rank"]) <= 15
    if clause_key == "not_dissociation_stress_gene":
        return row["is_dissociation_stress_gene"] != "True"
    if clause_key == "depmap_validation":
        if row["depmap_available"] != "True":
            return None
        return row["depmap_significant"] == "True" and row["depmap_direction_favors_essentiality"] == "True"
    if clause_key == "seed_stability":
        return row["seed_stability_material_change"] == "False"
    if clause_key == "dominant_dataset_composition_stability":
        return row["composition_sensitivity_material_change"] == "False"
    raise ValueError(clause_key)


def main() -> None:
    rows = list(csv.DictReader(open(SRC, encoding="utf-8")))
    rows.sort(key=lambda r: int(r["pruned_rank"]))

    grid = np.zeros((len(rows), len(CRITERIA)))
    for i, row in enumerate(rows):
        for j, (key, _) in enumerate(CRITERIA):
            result = _passes(row, key)
            grid[i, j] = 1.0 if result is True else (0.5 if result is None else 0.0)

    fig, ax = plt.subplots(figsize=(6.5, 10))
    cmap = plt.matplotlib.colors.ListedColormap(["#d9534f", "#f0ad4e", "#5cb85c"])
    bounds = [-0.1, 0.25, 0.75, 1.1]
    norm = plt.matplotlib.colors.BoundaryNorm(bounds, cmap.N)
    ax.imshow(grid, cmap=cmap, norm=norm, aspect="auto")

    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([f"{r['candidate']} ({r['pruned_rank']})" for r in rows], fontsize=8)
    ax.set_xticks(range(len(CRITERIA)))
    ax.set_xticklabels([label for _, label in CRITERIA], fontsize=8)
    ax.set_title(
        "REG-005 decision rule applied to the top 30 candidates\n"
        "0/30 meet all five criteria -- green=pass, red=fail, orange=not measured",
        fontsize=10,
    )
    for i in range(len(rows) + 1):
        ax.axhline(i - 0.5, color="white", linewidth=0.5)
    for j in range(len(CRITERIA) + 1):
        ax.axvline(j - 0.5, color="white", linewidth=0.5)

    fig.tight_layout()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "reg005_candidate_criteria_grid.png"
    fig.savefig(out_path, dpi=150)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
