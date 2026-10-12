# REG-005 — Minimum-Evidence Decision Rule (literal, pre-committed)

Date: 2026-10-12. Written before applying the rule to any candidate's full evidence record (the underlying evidence itself — GRN-007/008/011, REG-002/003 — was already computed and is known at the time this rule is written; the rule's *thresholds*, below, are not newly chosen to fit that evidence — every threshold is carried over, unchanged, from either `feature_registry.csv`'s own pre-existing REG-005 example text or the `MATERIAL_CHANGE_RANK_THRESHOLD=5` convention already fixed in advance for GRN-007/GRN-008/GRN-011, before this session began).

## Why a three-way outcome, not pass/fail

A simple pass/fail predicate cannot distinguish "measured and failed" from "never measured." Collapsing these would either (a) silently treat an untested candidate as disqualified, or (b) silently treat it as passing by default — both misrepresent the evidence. This rule returns one of three outcomes per candidate:

- **`MEETS_DISCOVERY_STAGE_CRITERIA`** — every required clause is both available and satisfied.
- **`DOES_NOT_MEET_CRITERIA`** — at least one required clause was measured and failed.
- **`INSUFFICIENT_EVIDENCE`** — no clause was measured-and-failed, but at least one required clause's evidence is unavailable (e.g., not DepMap-tested).

`DOES_NOT_MEET_CRITERIA` takes precedence over `INSUFFICIENT_EVIDENCE` when both occur for the same candidate (a definitive failure is reported as a failure, not softened to "insufficient evidence" because some other unrelated axis also happened to be untested).

## The literal rule

A candidate `MEETS_DISCOVERY_STAGE_CRITERIA` if and only if ALL five clauses hold:

1. **Network centrality**: pruned-network (K=20) summed-importance rank ≤ 15. *(Carried over verbatim from `feature_registry.csv`'s REG-005 example: "requires: top-15 summed-importance...".)*
2. **Not a dissociation-stress gene**: the candidate is not in `cellreset.validation.cluster_comparison.DISSOCIATION_STRESS_MARKERS` (the project's existing, unchanged stress-gene panel). *(Carried over verbatim: "...AND not a dissociation-stress gene...".)*
3. **DepMap validation**: DepMap evidence is available for this candidate AND `significant_after_fdr_correction=True` AND `sclc_selectively_essential_direction=True`. *(Carried over verbatim: "...AND BH-FDR-significant DepMap essentiality...". The REG-003 representativeness caveat is attached to this clause's result for display, but does not change whether the clause is satisfied — REG-003 qualifies the DepMap arm's generalizability, it does not retroactively change REG-002's own correctly-computed significance result for the lines actually tested.)*
4. **Seed stability** (GRN-008): seed-stability evidence is available for this candidate AND its rank change under a different `ExtraTreesRegressor` seed is NOT a material change (`|delta| <= 5` positions, `MATERIAL_CHANGE_RANK_THRESHOLD`, the same constant already used by GRN-007/008/011).
5. **Dominant-dataset composition stability** (GRN-011) — **the new, mandatory, independent clause this task requires**: composition-sensitivity evidence is available for this candidate AND its rank change under the dominant-dataset-excluded refit is NOT a material change (`|delta| <= 5` positions, same threshold constant). This clause is evaluated and reported **completely independently of clause 4** — a candidate passing clause 4 (seed-stable) does not get any credit, partial credit, or averaging benefit toward clause 5, and vice versa. This is the specific, literal mechanism that prevents seed stability from overriding or diluting a composition-sensitivity failure.

If clauses 1 or 2 are violated: `DOES_NOT_MEET_CRITERIA` (both are always measurable — centrality and stress-panel membership are never "unavailable").
If clause 3, 4, or 5 is unavailable (not measured) and clauses 1-2 are satisfied and no available clause among 3/4/5 was failed: `INSUFFICIENT_EVIDENCE`.
If clause 3, 4, or 5 is available and failed: `DOES_NOT_MEET_CRITERIA`.

## What a pass means, and does not mean

`MEETS_DISCOVERY_STAGE_CRITERIA` is **a computationally prioritized hypothesis**, nothing more. It does not mean "validated regulator," "master regulator," or any causal or experimentally-confirmed claim. The phrase "validated regulator" is never used by this rule's output for any candidate, under any outcome, because no candidate in this project has direct biological validation evidence.

## Explicit non-gating axes (reported, never used as a disqualifier)

- **Cell-cycle sensitivity** (GRN-011 Sec 1): not included as a gate, because GRN-011 found literally zero candidates are sensitive on this axis (top-30 ρ=0.989, every rank unchanged) — making it a gate would be scientifically vacuous (it could never disqualify anyone with the current evidence) while adding a false appearance of rigor.
- **Technical association with sequencing depth/library complexity** (GRN-011 Sec 2): not included as a gate, because this project's own standing characterization of this evidence is explicit — "a technical association, not proof of rank bias" — and this task's own safeguards prohibit treating a technical correlation as if it were a validated disqualifying criterion.

Both are still reported in full for every candidate (see the candidate evidence table), so a reader can see them — they are excluded from the pass/fail computation, not hidden from the report.

## Threshold-change discipline

If any threshold above is changed after this rule has been applied once, the change and its stated reason will be recorded in a dated addendum to this file; the previous rule's output will not be deleted or silently superseded.
