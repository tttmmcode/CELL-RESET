# Remaining Work Estimate — CELL-RESET v8.0

Audit date: 2026-10-10. All hour figures are **estimates**, derived from the per-feature estimates in `feature_registry.csv` (themselves informed by the actual measured runtime of comparable work already done, e.g. the real ~51-minute GRN run, the real multi-hour agent-verification passes this audit, and typical effort for comparable code changes already present in the repo). They are not measured facts. Confidence is stated explicitly per rollup.

## By subsystem (active hours, best-case = sum of registry estimates; conservative = +40-80% depending on how many unknowns the subsystem carries)

| Subsystem | Remaining features | Best-case hours | Conservative hours | Confidence |
|---|---:|---:|---:|---|
| DATA | 5 (DATA-003/004/005/006/007) | 9.5 | 15 | Medium — mostly well-scoped, DATA-003's root cause is undiagnosed |
| PREP | 1 (PREP-005) | 6 | 15 | Low — depends entirely on whether the disk margin allows it at all |
| ANNOT | 6 (004/005/006/008/009/010) | 17 | 28 | Medium-High — these are the best-understood fixes in the whole registry (exact line numbers known) |
| STAT | 5 (002/003/005/006/007) | ~5 (002/003 cost is counted inside ANNOT's re-run, so marginal cost here is mostly 005/006/007) | 9 | Medium |
| TRAJ | 1 open (005; 006 cut) | 3 | 6 | High |
| GRN | 7 (004/005/007/008/009/010) | 24.25 | 45 | **Low-Medium** — GRN-004 (pruning) is well-scoped, but GRN-007/008 (confounders/stability) involve real new analysis whose findings could change scope |
| REG | 4 (003/004/005/006) | 10 | 18 | Medium |
| PERT | 3 open (001; 002/003 contingent) | 2 (decision only) to 12 (if GO) | 4 to 20 | **Low** — entirely contingent on the PERT-001 decision; treat the 2h/4h figures as the realistic planning number given the audit's own recommendation to default toward cutting |
| REPRO | 8 (001-008) | 10.75 | 18 | High — all are small, well-understood fixes |
| DOC | 5 (002/003/004/005/006) | 27 (23 without DOC-006) | 45 | Medium — DOC-005 (final report) is inherently uncertain in scope until DOC-002/003/004 land |
| PKG | 4 (001/002/003/004) | 9 | 15 | Medium-High |
| **Total (CUT branch for Goal C)** | **49 remaining (45 if PERT-002/003 excluded)** | **~97 hours** | **~160 hours** | — |
| **Total (GO branch for Goal C)** | 51 (PERT-002/003 added) | ~109 hours | ~180 hours | — |

## By project goal

| Goal | Remaining active hours (best-case) | Notes |
|---|---:|---|
| A (characterize states) | ~40 | DATA+PREP+ANNOT+TRAJ+STAT, minus the cross-cutting DOC/PKG share |
| B (regulators) | ~34 | GRN+REG |
| C (reprogramming) | 2 (decision only) to 12 (if GO) | Entirely conditional |
| Cross-cutting (REPRO/DOC/PKG) | ~47 | Applies regardless of A/B/C scope |

## By severity (defect-driven work only — see `defect_register.md`)

| Severity | Defects | Associated remaining-effort hours |
|---|---:|---:|
| Critical | 4 (DEF-006, DEF-014, DEF-018/019 paired, DEF-028) | DEF-006→8h (GRN-004); DEF-014→1h (REPRO-001); DEF-018/019→0h if cut (default) or part of PERT-002/003's 10h if GO; DEF-028→2h (owner-side investigation, not Claude-side) |
| High | 1 (DEF-001) | 7h (ANNOT-004/005/006) |
| Medium-High | 1 (DEF-004) | 4h (ANNOT-009) |
| Medium | 10 | ~28h combined (DEF-002, 007, 010, 011, 012, 020, 022, 025, 031, plus DEF-005 at the border) |
| Low-Medium | 4 | ~10h combined |
| Low/Informational | 11 | ~12h combined, several cuttable (DEF-015, DEF-016) |

## Best-case vs. conservative overall completion estimate

- **Best case** (everything goes right the first time, Goal C formally cut at PERT-001): **~97 active hours**, elapsed calendar time ~6-7 weeks at a part-time (10-15 hr/week) pace — finishes comfortably before 2026-12-31 if started promptly.
- **Conservative** (GRN confounder/stability testing surfaces a real problem requiring a second pruning iteration, DOC-005 takes longer than planned, Goal C partially attempted before being cut): **~160-180 active hours**, elapsed calendar time ~10-13 weeks — this **consumes nearly the entire remaining 82-day window** and leaves little schedule contingency.
- **Schedule contingency**: at the conservative estimate, there is only 1-3 weeks of slack before 2026-12-31. This is why `deadline_execution_plan.md`'s freeze date (2026-12-10) and the explicit cut-order in that plan exist — they are the mechanism by which the conservative scenario still lands on time, by shedding scope rather than compressing the remaining work.

## What is NOT included in these estimates

- Elapsed wall-clock compute time for GRN reruns (~51 minutes per run) — small relative to the active-hour totals above, but matters for same-day scheduling (don't plan to do GRN-005 and GRN-007/008 back-to-back in one evening session without accounting for ~1-2 hours of pure wait time).
- Time for the student to learn/review any statistical or biological concept needed to execute a fix (e.g., understanding why top-K pruning is the standard GRNBoost2/GENIE3 step) — assumed already partially covered by the existing, well-written prior reports, but not zero.
- Unknown-unknowns: this audit found 31 defects that were not all previously documented; it is reasonable to expect that fixing some of them (especially GRN-007/008, which are genuinely new analysis, not just bug fixes) will surface further findings not yet identified. This is exactly why the conservative estimate is ~65% higher than the best case, not just a small buffer.
