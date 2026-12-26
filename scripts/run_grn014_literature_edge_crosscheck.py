"""
CELL-RESET v8.0
================

GRN-014: literature-edge cross-check for EZH2.

Tiwari et al. (Cancer Cell, 2013) report that SOX4 directly transactivates
EZH2. That is a specific, falsifiable prediction about this project's own
network: EZH2 is already one of the 161 curated target genes, so we can ask
whether this project's independently-fit GRN (no knowledge of that paper)
places SOX4 among EZH2's top predicted regulators.

This is run as ONE pre-registered confirmatory test (SOX4 -> EZH2, named
before this script was written, from the literature) plus ONE systematic,
non-cherry-picked transparency report: where ALL 30 of this project's own
REG-007-ranked candidates fall in EZH2's full regulator ranking, so that no
candidate is spotlighted only because it happened to rank well.

Does NOT alter REG-005's decision-rule result, REG-007's composite score, or
any DepMap finding. This is a new, independent line of evidence (does the
network's edges match an external, already-published regulatory
relationship?), not a re-run of anything upstream.

Inputs:
  - results/reports/grn/grn_network_edges.csv (full unpruned tree-ensemble
    network, 1,378 TFs x 161 targets, from GRN-004/GRN-005)
  - results/reports/phase5_grn011_2026-10-12/reg007_composite_ranked_candidates.csv
    (this project's own top-30 candidate list, for the transparency report)

Outputs (results/reports/grn014_literature_edge_crosscheck_2026-12-18/):
  - grn014_ezh2_regulator_ranking.csv (all 1,378 TFs ranked as EZH2 regulators)
  - grn014_summary.json
"""

import csv
import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
EDGES_PATH = REPO_ROOT / "results" / "reports" / "grn" / "grn_network_edges.csv"
CANDIDATES_PATH = (
    REPO_ROOT
    / "results"
    / "reports"
    / "phase5_grn011_2026-10-12"
    / "reg007_composite_ranked_candidates.csv"
)
OUT_DIR = REPO_ROOT / "results" / "reports" / "grn014_literature_edge_crosscheck_2026-12-18"

TARGET_GENE = "EZH2"
PRE_REGISTERED_REGULATOR = "SOX4"
PRE_REGISTERED_CITATION = (
    "Tiwari N, et al. Sox4 Is a Master Regulator of Epithelial-Mesenchymal "
    "Transition by Controlling Ezh2 Expression and Epigenetic Reprogramming. "
    "Cancer Cell. 2013;23(6):768-783."
)


def load_ezh2_regulator_ranking(edges_path: Path):
    rows = []
    with edges_path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            if row["target"] == TARGET_GENE:
                rows.append({"TF": row["TF"], "importance": float(row["importance"])})
    if not rows:
        raise ValueError(f"No rows found with target == {TARGET_GENE!r} in {edges_path}")
    rows.sort(key=lambda r: r["importance"], reverse=True)
    n_total = len(rows)
    for i, row in enumerate(rows, start=1):
        row["rank"] = i
        row["n_total_regulators_considered"] = n_total
        row["percentile_top"] = round(100.0 * i / n_total, 2)
    return rows


def load_reg007_candidates(candidates_path: Path):
    with candidates_path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        return [row["candidate"] for row in reader]


def compute_rank_percentile_distribution_across_all_targets(edges_path: Path, genes):
    """
    Control for generic network centrality: rank each gene in `genes` as a
    regulator of EVERY target (not just EZH2), to test whether its EZH2 rank
    is specifically good or just typical of how it ranks against any target.
    This is the check GRN-007 already flagged as necessary for FOS/JUN/JUNB
    (their centrality is partly generic, not target-specific) -- applied here
    to EZH2 specifically, for every gene this script reports on.
    """
    by_target = {}
    with edges_path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            by_target.setdefault(row["target"], []).append((row["TF"], float(row["importance"])))

    percentiles = {g: [] for g in genes}
    for target, rows in by_target.items():
        rows.sort(key=lambda r: r[1], reverse=True)
        n = len(rows)
        rank_of = {tf: i + 1 for i, (tf, _imp) in enumerate(rows)}
        for g in genes:
            r = rank_of.get(g)
            if r is not None:
                percentiles[g].append(100.0 * r / n)

    out = {}
    for g in genes:
        vals = sorted(percentiles[g])
        n = len(vals)
        if n == 0:
            out[g] = {"n_targets_with_data": 0}
            continue
        median = vals[n // 2] if n % 2 == 1 else (vals[n // 2 - 1] + vals[n // 2]) / 2
        out[g] = {
            "n_targets_with_data": n,
            "median_percentile_top_across_all_targets": round(median, 2),
            "best_percentile_top_across_all_targets": round(vals[0], 2),
            "worst_percentile_top_across_all_targets": round(vals[-1], 2),
        }
    return out


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    ranking = load_ezh2_regulator_ranking(EDGES_PATH)
    rank_by_gene = {row["TF"]: row for row in ranking}
    n_total = ranking[0]["n_total_regulators_considered"]

    # Write the full ranking for transparency/reproducibility.
    out_csv = OUT_DIR / "grn014_ezh2_regulator_ranking.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f, fieldnames=["rank", "TF", "importance", "percentile_top", "n_total_regulators_considered"]
        )
        writer.writeheader()
        for row in ranking:
            writer.writerow(
                {
                    "rank": row["rank"],
                    "TF": row["TF"],
                    "importance": row["importance"],
                    "percentile_top": row["percentile_top"],
                    "n_total_regulators_considered": row["n_total_regulators_considered"],
                }
            )

    # Pre-registered confirmatory test.
    pre_reg = rank_by_gene.get(PRE_REGISTERED_REGULATOR)
    pre_reg_genericity = compute_rank_percentile_distribution_across_all_targets(
        EDGES_PATH, [PRE_REGISTERED_REGULATOR]
    )[PRE_REGISTERED_REGULATOR]
    confirmatory_result = {
        "regulator": PRE_REGISTERED_REGULATOR,
        "target": TARGET_GENE,
        "hypothesis_source": PRE_REGISTERED_CITATION,
        "hypothesis_stated_before_running_this_script": True,
        "found_in_network": pre_reg is not None,
        "rank": pre_reg["rank"] if pre_reg else None,
        "n_total_regulators_considered": n_total,
        "percentile_top": pre_reg["percentile_top"] if pre_reg else None,
        "in_pruned_top20": (pre_reg["rank"] <= 20) if pre_reg else False,
        "genericity_control": pre_reg_genericity,
        "interpretation": (
            "A GRN edge means SOX4's expression is co-predictive of EZH2's "
            "expression across this project's cells. This is CONSISTENT WITH "
            "the literature's direct transactivation mechanism, not independent "
            "proof of it -- the network cannot distinguish direct transactivation "
            "from co-regulation by a shared upstream factor."
        ),
    }

    # Systematic, non-cherry-picked transparency report: ALL 30 of this
    # project's own ranked candidates, in one unfiltered pass.
    try:
        reg007_candidates = load_reg007_candidates(CANDIDATES_PATH)
    except FileNotFoundError:
        reg007_candidates = []

    genericity = compute_rank_percentile_distribution_across_all_targets(EDGES_PATH, reg007_candidates)

    all_candidates_report = []
    for gene in reg007_candidates:
        r = rank_by_gene.get(gene)
        g = genericity.get(gene, {})
        ezh2_pct = r["percentile_top"] if r else None
        median_pct = g.get("median_percentile_top_across_all_targets")
        all_candidates_report.append(
            {
                "candidate": gene,
                "ezh2_regulator_rank": r["rank"] if r else None,
                "ezh2_regulator_percentile_top": ezh2_pct,
                "in_pruned_top20_of_ezh2": (r["rank"] <= 20) if r else False,
                "median_percentile_top_across_all_161_targets": median_pct,
                "ezh2_rank_better_than_typical": (
                    (ezh2_pct < median_pct) if (ezh2_pct is not None and median_pct is not None) else None
                ),
            }
        )

    summary = {
        "method": (
            "GRN-014: literature-edge cross-check. Tests whether this project's "
            "own independently-fit GRN edges (TF -> EZH2) are consistent with "
            "published regulatory relationships for EZH2 in SCLC. Does not "
            "alter REG-005, REG-007, or any DepMap result."
        ),
        "target_gene": TARGET_GENE,
        "n_total_candidate_regulators_in_network": n_total,
        "confirmatory_test_pre_registered_from_literature": confirmatory_result,
        "exploratory_full_candidate_list_not_cherry_picked": all_candidates_report,
        "top_20_ezh2_regulators_network_pruned_equivalent": [
            {"rank": r["rank"], "TF": r["TF"], "importance": r["importance"]} for r in ranking[:20]
        ],
    }

    out_json = OUT_DIR / "grn014_summary.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(f"Wrote {out_csv}")
    print(f"Wrote {out_json}")
    print(f"\nPre-registered test: {PRE_REGISTERED_REGULATOR} -> {TARGET_GENE}")
    print(f"  rank {confirmatory_result['rank']} of {n_total} candidate regulators "
          f"(top {confirmatory_result['percentile_top']}%), "
          f"in pruned top-20: {confirmatory_result['in_pruned_top20']}")
    print(f"  genericity control: {PRE_REGISTERED_REGULATOR}'s median rank-percentile across "
          f"all 161 targets = {pre_reg_genericity.get('median_percentile_top_across_all_targets')}% "
          f"(best {pre_reg_genericity.get('best_percentile_top_across_all_targets')}%, "
          f"worst {pre_reg_genericity.get('worst_percentile_top_across_all_targets')}%)")
    print("\nAll 30 REG-007 candidates, EZH2-regulator rank vs. typical rank across all 161 targets:")
    for row in sorted(all_candidates_report, key=lambda r: (r["ezh2_regulator_rank"] is None, r["ezh2_regulator_rank"])):
        print(f"  {row['candidate']:>8s}  EZH2 rank {row['ezh2_regulator_rank']}/{n_total} "
              f"(top {row['ezh2_regulator_percentile_top']}%)  "
              f"median-across-targets top {row['median_percentile_top_across_all_161_targets']}%  "
              f"better_than_typical={row['ezh2_rank_better_than_typical']}")


if __name__ == "__main__":
    main()
