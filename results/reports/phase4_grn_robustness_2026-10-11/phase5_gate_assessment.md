# Phase 5 Gate Assessment

Date: 2026-10-11. Written per the Phase 4 closeout task's Stage 4. **This is a gate recommendation and proposed plan only — no Phase 5 implementation has been started.**

## Gate questions, answered in order

### Must GRN-008 be completed, or may it be formally accepted as a limitation?

**Resolved — completed, not merely accepted as a limitation.** See `grn008_decision.md` for the full trail: a scope bug (not true resource infeasibility) explained both prior failures; once fixed (corrected scope + a tested `n_jobs=1` option), the refit succeeded at the real 2,141-cell pilot scope. Result: edge-level importance Pearson r=0.981, full-ranking Spearman ρ=0.9994 (dense)/0.895 (pruned K=20), HES6 rank 12→12 identical at the pruned level. **This materially strengthens the Phase 5 gate** beyond what was anticipated when this assessment was first drafted — Phase 5 now has real, positive, independent model-fit stability evidence, not an open question.

### Is REG-003 complete and independently verified?

**Yes.** Completed and verified this session: `cellreset/grn/depmap_subtype_check.py`, 12 tests passing, executed against real DepMap/PDX-cohort data (`scripts/run_reg003_depmap_subtype_check.py`). Finding: the 26-line DepMap population REG-002 tested is **not** subtype-representative of the PDX cohort (χ²=12.87, p=0.0049) — see `results/reports/reg003_depmap_subtype_representativeness_2026-10-11/`. This is now a load-bearing fact for Phase 5: any candidate ranking that leans on DepMap significance (HES6, FOS, KLF6) must carry this caveat forward, not treat DepMap significance as cohort-representative confirmation.

### Does the existing GRN evidence support a defensible candidate-prioritization analysis?

**Yes, at the discovery-stage level only.** The pruned network (Phase 3) is no longer dense/uninformative; the dissociation-stress confound is now quantified, not just flagged (Phase 4A); REG-003 adds a representativeness caveat. Nothing here supports prioritization beyond "candidates worth further investigation," and every existing report already enforces that ceiling explicitly (no regulator is called more than "discovery-stage").

### Does the stress-related confound materially affect the intended prioritization?

**Yes, for some candidates, not uniformly.** FOS/JUN/JUNB/KLF6 are directly confound-flagged (dissociation-stress panel members with a quantified 27-32% importance dependency on stress-gene targets). HES6 is not a stress gene and its rank is stable (6th-12th) across every tested perturbation — the confound does not materially threaten HES6's standing as a candidate, but it does mean the network's *top-3* regulators (FOS/JUNB/JUN) should not be prioritized ahead of HES6 on raw rank alone without this caveat attached.

### Does the candidate evidence table distinguish expression association, inferred regulatory relationships, network importance, robustness, and causal validation?

**Mostly yes, with one gap.** `phase4_candidate_evidence_table.csv`'s columns separate: network importance (rank columns), an externally-sourced functional measure (DepMap padj — CRISPR essentiality, which is itself NOT regulatory causality, just general fitness dependency), confound status (is_dissociation_stress_gene), representativeness (the new REG-003 column), and an explicit "resistance_specific_evidence" column that is `None` for every single candidate — correctly refusing to imply causal/resistance-specific validation exists anywhere. **The gap**: no column yet distinguishes "inferred regulatory relationship" (a GENIE3 edge) from "network importance" (summed edge weight) as cleanly as it could — both are currently folded into the rank columns. This is a real, specific improvement item for Phase 5's implementation, not a blocking defect.

### Does the proposed prioritization add genuine scientific value beyond simply sorting genes by network rank?

**Yes, substantially more now than when this assessment was first drafted.** Beyond raw rank, this project now has: (1) confound-sensitivity status per candidate (Phase 4A), (2) non-circular external functional evidence with a representativeness caveat (REG-002 + REG-003), (3) genuine model-fit stability evidence (GRN-008, resolved below), (4) a documented, falsifiable minimum-evidence rule design (REG-005, not yet written). What remains missing: the broader confounder sweep (GRN-011, cell cycle/depth/batch/PDX source) — a single remaining gap, not the two-axis gap this assessment originally identified.

### Could data leakage, sample composition, pseudoreplication, or selection bias affect the result?

All four checked explicitly:
- **Pseudoreplication**: addressed for the resistance-score pipeline (DEF-001, Phase 2) and explicitly planned-for (not yet executed) for any future GRN resampling — `dataset_name` (24 distinct samples), not cells, is documented as the correct resampling unit (Phase 4B).
- **Sample composition**: REG-003 directly surfaces a real composition/representativeness bias in the DepMap validation arm.
- **Data leakage / circularity**: DEF-034 (fixed) removed one circularity source (duplicated DE/trajectory evidence sets). A residual, disclosed leakage remains: the GRN's 161-gene target panel is itself partly built FROM the same Cluster-5-vs-7 DE and trajectory gene lists later used as "independent evidence" — narrower after DEF-034's fix, but not zero. This is stated in every relevant report, not hidden.
- **Selection bias**: the 1,378-TF candidate-regulator panel is a curated (not exhaustive) union of sources (`gene_panel.py`'s documented tradeoff) — a real, acknowledged a priori restriction on which genes can ever be nominated.

None of these are new problems introduced by Phase 5; all were already identified in prior phases and are restated here because Phase 5 would inherit them unchanged.

### Does the available evidence support cross-dataset reproducibility, or only within-dataset sensitivity analysis?

**Only within-dataset (within-cohort) sensitivity analysis exists.** Every stability/sensitivity check performed so far — Phase 3's K-sweep and cross-method pruning comparison, Phase 4A's stress-gene exclusion, the (pending) GRN-008 seed refit — operates entirely within this project's own single integrated cohort. No independent external SCLC single-cell or bulk dataset has been used to validate any GRN finding. This remains correctly listed as "Planned, not started" and should be stated as a limitation in any Phase 5 or final report, not implied to be covered by the within-cohort checks already done.

### Is there sufficient time and resources remaining for a rigorous Phase 5 implementation?

**Time: yes** (deadline 2026-12-31, current date 2026-10-11, ~82 days remaining per `deadline_execution_plan.md`'s own anchors). **Resources: yes, demonstrated, not just assumed.** Disk (14GB) is stable enough for Phase 5's expected outputs (small JSON/CSV reports, no new large matrices). System memory has been volatile across two sessions (359MB-3.5GB, for reasons outside this project's control) — this does not block Phase 5's actual prioritization work (which, like Phase 4A, can and should be designed as cheap post-hoc analysis of already-saved artifacts, not new model fits). It also did not, in the end, block a full model refit (GRN-008) once the real bottleneck (process-count overhead, not total data size) was correctly diagnosed and fixed — any future GRN-011 work that requires a refit should reuse the same `n_jobs=1` pattern and budget realistic serial runtime (this session's refit took 31.7 minutes), not assume failure.

## Explicit decision

**CONDITIONAL GO** for Phase 5 candidate-prioritization groundwork (implementing REG-004's full 3-tier scoring application and REG-005's minimum-evidence rule), under these conditions. **This is a stronger basis than when this assessment was first drafted earlier in this same closeout session** — at that point GRN-008 was pending/likely-blocked; it has since completed successfully, leaving only GRN-011 (a lower-priority confounder sweep) as the one remaining input gap, not two.

**Permitted:**
- Applying the existing discovery-score framework (`candidate_scoring.py`) to the pruned network with the DEF-034 fix, as already done in Phase 4A, extended to the full candidate list.
- Writing and applying REG-005's minimum-evidence rule using the evidence axes now all available: network rank, dissociation-stress status (GRN-007), DepMap significance with the REG-003 representativeness caveat attached, and GRN-008's stability evidence (now complete).
- Reporting a prioritized candidate list labeled, at most, "discovery-stage, multi-evidence-ranked."

**Prohibited:**
- Naming any candidate a "master regulator," "validated regulator," or causally linked to chemoresistance.
- Treating DepMap significance as cohort-representative without the REG-003 caveat attached every time it is cited.
- Treating the stress-gene confound as resolved for FOS/JUN/JUNB/KLF6 — they remain confound-flagged, not cleared.
- Proceeding as if GRN-008/GRN-011 are complete if they are not, at the time Phase 5 is actually executed.
- Any perturbation, reprogramming, or signature-reversal content (Phase 6 scope, untouched).

**Claims that must be excluded from any Phase 5 report**: "X regulates Y" (state "X is predicted to regulate Y" or "X-Y is a GENIE3-inferred edge"); "validated" (reserve for data this project does not have); "representative" applied to the DepMap line set (now specifically contradicted); "robust" without naming which specific perturbation it survived.

## Addendum (2026-10-12) — GRN-011 complete, decision reaffirmed with a strengthened and more specific condition

GRN-011 (cell cycle/sequencing-depth/batch/PDX-source confounders), the one input this assessment originally flagged as the remaining gap, is now complete (`results/reports/phase5_grn011_2026-10-12/grn011_results_report.md`). Summary: cell-cycle target-exclusion shows zero sensitivity for every candidate; depth/complexity residual expression correlation flags HES6/FOS/KLF6/YBX1 as a technical characterization (no rank change); **a genuine, bounded refit excluding the GRN scope's single dominant sample (29.1% of cells) found a major rank-sensitivity result** (top-30 Spearman ρ=0.566, below the 0.7 threshold used throughout this project) — HES6 (12→18), YBX1 (4→13), and ASCL1 (7→30) all cross the material-change threshold.

**The CONDITIONAL GO decision below is reaffirmed, not downgraded to NO-GO** — this is exactly the kind of evidence Phase 5's REG-005 rule needs, and finding it is a sign the confounder-testing discipline is working, not a sign the project is broken. But the decision's conditions are now more specific:

- REG-005's minimum-evidence rule **must** include a named, separate clause for dominant-sample/composition sensitivity (distinct from, not merged with, GRN-008's seed-stability clause) — HES6 passes seed-stability and cell-cycle-stability but fails this one, and the rule must be able to say so plainly per-candidate, not average these into a single score.
- Any Phase 5 report naming HES6 (or YBX1, ASCL1) **must** carry this specific caveat forward by name, the same way GRN-007's stress-confound caveat and REG-003's representativeness caveat are already carried forward for other candidates.
- The claims-prohibited list (below) is unchanged and already covers this case ("robust" without naming which specific perturbation it survived) — no new prohibited-claims language is needed, this addendum only sharpens which specific evidence must accompany any "robust" or "stable" claim about HES6 going forward.

No input gap remains before REG-005 can be written. Writing and applying it is Phase 5 implementation work — not performed in this task, per its explicit scope limits.

## Proposed Phase 5 implementation plan (for review, not started)

1. Re-run `candidate_scoring.score_candidates` on the Phase 3 pruned network with DEF-034's fix, for the full candidate list (not just the 11 named in Phase 4C's table).
2. Write REG-005's rule as a literal, pre-committed predicate function (e.g. `is_discovery_stage_candidate(evidence) -> bool`) with its exact thresholds stated before being applied to any candidate, mirroring this project's existing "define the test before inspecting results" discipline (used in Phase 4A).
3. Apply the rule, producing a prioritized list with every evidence axis shown per candidate (not a single opaque score).
4. Carry the REG-003 representativeness caveat and the GRN-007 confound status into every row, not as a footnote.
5. Explicitly mark GRN-008/GRN-011's contribution as "pending" or "included" per candidate, depending on their actual status at execution time.
6. New tests for the rule function (boundary cases, missing-evidence handling, determinism).
7. A dated report distinguishing, per candidate: expression association, inferred edge, network importance, external functional evidence (with representativeness caveat), and the explicit absence of causal/resistance-specific/experimental evidence for every single candidate.
