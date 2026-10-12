# Phase 5 Execution Plan — Explicit Acceptance Criteria

Date: 2026-10-12. Translates `phase4_grn_robustness_2026-10-11/phase5_gate_assessment.md`'s CONDITIONAL GO into a concrete, bounded implementation plan. **This document is a plan for review, not an implementation — no Phase 5 code has been written against it.** Scope is fixed to exactly what the gate assessment permitted; nothing here expands it.

## Central scientific question

Which candidate gene regulators are reproducibly associated with SCLC cellular states linked to chemotherapy exposure or resistance-related expression patterns, given everything now known about their stability and confounds (GRN-007, GRN-008, GRN-011) and their external-evidence representativeness (REG-003)?

## Features approved for implementation (from `phase5_gate_assessment.md`'s "Permitted" list)

| Feature | Dependency | Acceptance criterion | Scientific question answered |
|---|---|---|---|
| **REG-004**: full 3-tier scoring (discovery / validation / stability) applied to the full candidate list, not just the 11 already in `phase4_candidate_evidence_table.csv` | GRN-007 ✓, GRN-008 ✓, GRN-011 (this session) | Every regulator in the pruned network's top-30 has all three tier scores populated (not null) where the underlying evidence exists, and explicitly `null` (not a default/zero) where it does not | Which candidates have more than network-centrality evidence behind them? |
| **REG-005**: minimum-evidence rule, written as a literal pre-committed predicate | REG-004, GRN-007 ✓, GRN-008 ✓, REG-003 ✓, GRN-011 (this session) | A function `is_discovery_stage_candidate(evidence: dict) -> bool` exists with its exact thresholds stated in a docstring *before* being applied to any candidate; applying it to the current candidate list is deterministic and reproducible | Given all evidence now available, which candidates meet even the (currently low) bar of "worth further investigation," and which do not? |

## Inputs and outputs

- **Inputs** (all already-existing, no new data acquisition): `grn_network_edges_pruned_top20.csv`, `phase4_confounder_results.json`, `grn008_stability_results.json`, `grn011_confounder_results.json` + `grn011_dominant_dataset_refit_summary.json`, `reg003_depmap_subtype_representativeness.json`, `candidate_analysis.json` (REG-002 DepMap essentiality).
- **Outputs**: one dated report (`phase5_candidate_prioritization_report.md` + a machine-readable `.csv`/`.json`) listing every scored candidate with every evidence axis shown per-row (never a single opaque score), the REG-005 predicate's exact rule text, and its result per candidate.

## Expected computational and storage cost

All inputs are small (JSON/CSV files already on disk, largest ~7MB). No new model fit, no new h5ad load. Expected runtime: seconds to low minutes. No disk-margin or memory concern — this is explicitly designed as cheap post-hoc analysis of already-saved artifacts, consistent with `phase5_gate_assessment.md`'s own resource-feasibility answer.

## Tests required

- `REG-005`'s predicate function: boundary cases (a candidate exactly at each threshold), missing-evidence handling (an axis that is `null` must not silently pass or silently fail — it must be an explicit, documented case), determinism (same input twice gives the same output).
- `REG-004`'s scoring extension: every candidate's three tier scores round-trip correctly from the four JSON inputs listed above; a candidate present in the network but absent from DepMap/GRN-008/GRN-011 data gets `null`, not a default value that could be misread as "tested and clean."

## Claims that remain prohibited regardless of result (unchanged from the gate assessment)

"X regulates Y" (only "X is predicted to regulate Y" / "a GENIE3-inferred edge"); "validated"; "representative" applied to the DepMap line set; "robust" without naming the specific perturbation/test it survived; "master regulator"; any causal or resistance-reversal claim; any Phase 6/perturbation content.

## Stop condition

If, once REG-005's rule is written and applied, zero candidates meet even the discovery-stage bar, or the rule's thresholds cannot be stated without first inspecting results (i.e., the "define before inspecting" discipline cannot be honestly maintained), implementation stops and this is reported as a negative/inconclusive finding — not as grounds to lower the bar until something qualifies.

## Explicit non-expansion statement

GRN-011 (this session) is the one gate-assessment-named remaining input; its own results are now in hand. No feature outside the two rows above (REG-004, REG-005) is implied by this plan to be in scope. PERT-001 (the Phase 6 decision) and everything under it remain untouched, per every instruction in this session's task specification.
