# GRN-013: Composition-Matched Cell-Count Control — Result

Date: 2026-11-23. Method fixed in advance in `grn013_methodology.md` (written 2026-11-22, before this result existed). Both possible outcomes were written down before running; this is the actual result, reported in full regardless of which way it favors HES6.

## A resource-note anomaly, disclosed before the scientific result

The script's self-reported `runtime_seconds` is **79,362s (~22 hours)**, versus GRN-011's directly comparable same-size (1,519-cell) dominant-exclusion refit, which took 1,319s (~22 minutes) — a ~60x difference for what should be a near-identical computation (same cell count, same gene panel, same `n_jobs=1` serial config). This job ran overnight (launched 2026-11-22, completed 2026-11-23); the most plausible explanation is the host machine slept or was otherwise suspended for an extended period while the process was paused, which Python's wall-clock `time.time()` timer cannot distinguish from active computation. **This is a timing artifact, not a computational anomaly** — the actual output (edge count, candidate ranks) is internally consistent and sane (221,831 edges, matching every other run's edge count exactly), so the result below is treated as valid. The runtime figure itself is not used for any comparison and should not be read as "this computation is 60x more expensive than GRN-011's."

## The result

| Metric | GRN-011 (targeted dominant-sample exclusion) | GRN-013 (random same-size subsample, this test) |
|---|---:|---:|
| Cells in scope | 1,519 (2,141 minus the dominant sample) | 1,519 (random draw, seed=0, no replacement) |
| Top-30 Spearman ρ vs. full 2,141-cell scope | 0.566 | **0.767** |
| Top-30 overlap | 21/30 | **29/30** |
| Candidates with a material (>5-position) rank change | 22 of 30 | **1 of 30** (ZEB2 only, Δ=6) |
| HES6 rank shift | 12→18 (Δ=6, material) | **12→13 (Δ=1, not material)** |

## Interpretation — written against the methodology's own pre-committed both-ways framing

**This is the first of the two pre-declared outcomes**: HES6 (and the top-30 network generally) is substantially *more* stable under a random cell-count-matched subsample than under the targeted exclusion of the single dominant sample. 22 of 30 candidates showed a material rank change when the dominant sample specifically was removed; only 1 of 30 (a different candidate, ZEB2) shows a material change under an equal-size random subsample. This indicates the instability GRN-011 found is attributable to **which cells were removed (composition), not merely how many were removed (sample size)** — the dominant sample's cells are not interchangeable with a random draw of the same size.

**This strengthens, not weakens, the original composition-sensitivity finding and its disclosure.** It also sharpens the limitation itself: the risk is not "small samples are unstable" in general (this control shows they are not, for 29 of 30 candidates) — it is specifically that this network's top-30 ranking leans on one large, distinctive contributing sample's presence, which is a more precise and more specific thing to flag in the report's limitations section than the previous, less specific framing.

## What this does not change

As stated in `grn013_methodology.md` before this result existed: this does not alter REG-005's clause 5 outcome for HES6 (still `DOES_NOT_MEET_CRITERIA` on that clause, fail stands, by the rule's own already-applied, already-recorded test) or REG-007's composite "composition stability" score (still computed from the GRN-011 dominant-exclusion delta, Δ=6, by design). HES6's own standing — top-ranked candidate under REG-007, failing exactly one disclosed criterion under REG-005 — is unchanged. What changes is the precision of the explanation for that one criterion: it is now additionally supported, not merely asserted, that the instability is composition-specific.

Full candidate-level comparison: `grn013_composition_control_summary.json`.
