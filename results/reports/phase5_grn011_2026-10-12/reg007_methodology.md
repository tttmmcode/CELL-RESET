# REG-007: Composite Evidence Ranking — Methodology (written before computing any score)

Date: 2026-11-22. Written in response to a direct request for "a list of ranked candidate regulators ... with evidence behind them," ahead of the 2026-11-28 deadline.

## What this is, and what it explicitly is not

**This is not a re-run or a loosening of REG-005.** REG-005's decision rule (a pre-committed, five-clause, all-must-pass screen used to gate Phase 6) is untouched, has not been re-run, and its result (0/30 candidates pass) stands exactly as already reported. Re-running or adjusting that rule's thresholds until something passes would be p-hacking, and it would destroy the actual scientific contribution this project already made (a falsification-oriented screen that is willing to reject every candidate).

**This is a different, additional analysis**: a transparent, continuous **composite evidence-ranking score** across the same already-validated evidence, applied to the same 30 candidates REG-004/REG-005 already fully evidenced — no new candidates are introduced from outside that set. A binary AND-gate (pass every one of 5 clauses or fail) and a weighted composite rank are different, both legitimate ways to use the same underlying evidence; this document produces the second, because "a ranked list" is fundamentally a ranking question, not a gating question.

**One genuinely new piece of evidence is added**: GRN-012, an independent Spearman rank-correlation network, computed fresh from the identical cell scope and gene panel as the original tree-ensemble network, but using a deliberately different and much simpler statistical method. This is a legitimate orthogonal cross-check (do these genes show a strong simple pairwise association, not just a strong tree-ensemble importance score?) — not a search for a new method until one produces a nicer-looking answer. Its result is reported in full, including for candidates where it disagrees with the tree-ensemble ranking.

## The weighting scheme (fixed here, before computing a single score)

Five axes, **equal weight (0.20 each)** — the least arbitrary choice available, chosen specifically so no axis's weight could be accused of being tuned to favor a particular candidate:

1. **Tree-ensemble network centrality** (pruned top-20/target rank, 1-30) — the original GRN-004 result.
2. **Correlation-network centrality** (GRN-012, this session) — the new orthogonal cross-check.
3. **DepMap CRISPR-essentiality strength** — `-log10(padj)` when significant AND in the SCLC-selective-essentiality direction; **0** (not a penalty — a neutral, disclosed "no credit either way") when untested, not significant, or in the wrong direction. Which of these three applies is reported separately for every candidate; none is silently merged into "tested and failed."
4. **Seed-fit stability** (GRN-008) — 1 minus the normalized rank-shift under a different model-fitting random seed.
5. **Composition stability** (GRN-011) — 1 minus the normalized rank-shift under exclusion of the single dominant contributing sample. This is the axis that drives most of the real separation in this project's evidence, per the already-reported finding that 22/30 candidates are composition-sensitive.

**Dissociation-stress-gene membership is not folded into the numeric score.** It is a categorical confound flag (GRN-007), not a graded evidence strength, and is shown as a separate, prominent warning column — exactly as it has been treated everywhere else in this project. A candidate can score well numerically and still carry this flag; the ranked list states both, rather than letting a high composite score hide it.

## What would make this illegitimate (and is therefore avoided)

- Adding new candidate genes outside the already-evidenced top 30 because a new method ranks them well. **Not done.**
- Adjusting weights after seeing which candidate they favor. **Not done — weights were fixed as equal (0.2 each) before this document's companion script was run.**
- Treating "untested on DepMap" as equivalent to "tested and failed." **Not done — reported as a distinct status.**
- Hiding the stress-gene flag inside a composite number so it looks like a non-issue. **Not done — kept as a separate, visible flag.**
