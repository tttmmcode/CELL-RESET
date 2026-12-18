# Phase 4 Go/No-Go Decision

> **DepMap figures below superseded 2026-11-24 (DEF-035)** — see `defect_register.md` DEF-035. The decision itself is unaffected.

Date: 2026-10-11.

## Decision 1: Is Phase 5 candidate-prioritization work (building on the pruned GRN, implementing REG-004/REG-005) scientifically justified now?

**Conditional GO, with the scope narrowed by this phase's findings.**

What this phase adds beyond Phase 3's conditional-go:
- The pruned-network ranking's sensitivity to the dissociation-stress confound is now quantified, not just flagged qualitatively. HES6 remains in a notable rank range (6th–12th) under every tested perturbation and never collapses or becomes implausibly dominant.
- FOS/JUN/JUNB's top-ranking is now shown to be *partially* (27–32% importance loss on target exclusion), not *wholly*, explained by the dissociation-stress confound — a more precise finding than the pre-Phase-4 qualitative flag.
- A genuine gap remains: no refit-based confirmation exists that the underlying fitted importances (not just their post-hoc ranking) are insensitive to stress genes being present as candidate features, or to a different random seed / cell sample. This gap is resource-blocked, not avoided by choice.

**Conditions that must be met before any Phase 5 candidate-prioritization claim is finalized** (per REG-005's still-`NOT_STARTED` minimum-evidence rule):
1. GRN-008 (independent model-fit stability) must be attempted at least once successfully, OR its continued infeasibility must be re-confirmed and accepted as a documented, permanent limitation of this project's compute environment — not silently dropped.
2. REG-003 (DepMap SCLC-line-vs-PDX-cohort subtype representativeness) remains unchecked and should be completed before DepMap evidence is weighted further.
3. Any Phase 5 candidate list must carry forward this phase's exact distinctions (HES6: discovery-stage; FOS/JUN/JUNB: confound-flagged and partially-explained, not fully dismissed; KLF6: confound-flagged; ASCL1: honest negative finding) rather than collapsing them into a single ranked list without annotation.

## Decision 2: Should Phase 6 (perturbation modeling / Goal C) proceed, be deferred, or be cut?

**Defer — do not proceed yet, and do not cut by default either.** Nothing in this phase changes Phase 6's standing blockers (zero implementation of `cellreset/ctp/*`, zero LINCS/L1000/perturbation data or code, as independently confirmed in the original audit). The Phase 6 decision rule (`deadline_execution_plan.md`'s PERT-001) explicitly requires "Goal B has sufficiently credible evidence" — this phase strengthens Goal B's evidence quality (more precise, quantified confound characterization) but does not newly satisfy the rule's other conditions (GRN-008 completion, REG-005's formal minimum-evidence threshold, REG-003). The PERT-001 decision memo should be written at its own scheduled gate (2026-11-09 per the deadline plan), informed by this phase's findings, not accelerated or skipped because of them.

## Summary of what changed this phase vs. what remains open

| Item | Status after Phase 4 |
|---|---|
| GRN-007 (confounder testing) | **Completed to a defensible, resource-appropriate extent.** Regulator- and target-exclusion sensitivity quantified for both a broad and narrow stress-gene definition; HES6 and the AP-1 regulators' dependence on the confound is now precisely characterized, not just flagged. |
| GRN-008 (stability testing) | **Blocked**, with current-session resource evidence and a concrete future-session plan. Not completed, not faked, not silently dropped. |
| REG-004 (non-circular candidate-vs-marker framework) | Still `IMPLEMENTED_UNVERIFIED` — this phase did not apply the 3-tier scoring framework; that remains Phase 5-adjacent work, correctly not started early. |
| REG-005 (minimum-evidence rule) | Still `NOT_STARTED`. |
| Cluster 7 VIM-removal caveat (Phase 2) | **Unchanged, retained.** Nothing in this phase touches the resistance-score pipeline. |
| Dissociation-stress confound | Upgraded from a qualitative flag (27% of top regulators are stress genes) to a quantified, candidate-specific sensitivity characterization. |

## The single most important next action

Before any further GRN work: either (a) re-attempt GRN-008's model-fit stability check once free system memory is confirmed stable at several GB with nothing else running, or (b) make an explicit, documented project-level decision to accept GRN-008 as permanently infeasible on this machine and state that limitation plainly in the eventual final report, rather than letting it remain an open, unresolved question into later phases.
