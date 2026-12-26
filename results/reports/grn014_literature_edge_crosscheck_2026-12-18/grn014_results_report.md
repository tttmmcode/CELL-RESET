# GRN-014: Literature-edge cross-check for EZH2

Date: 2026-12-18. Raw output: `grn014_summary.json`, `grn014_ezh2_regulator_ranking.csv`. Script: `scripts/run_grn014_literature_edge_crosscheck.py`.

## What this tests and why

Tiwari N, et al. *Cancer Cell*. 2013;23(6):768-783 (confirmed via web search, 2026-12-18) report that SOX4 directly transactivates *EZH2*. That is a specific, falsifiable prediction about this project's own data: EZH2 is already one of the 161 curated target genes in this project's GRN, so this project's independently-fit network (no knowledge of that paper) can be asked whether it places SOX4 among EZH2's top predicted regulators.

**This hypothesis (SOX4 → EZH2) was named from the literature in conversation before this script was written or run** — it is a pre-registered confirmatory test, not something found by scanning the data for a match. Does not alter REG-005, REG-007, or any DepMap result; this is an independent line of evidence (do the network's edges match an already-published relationship?), not a re-run of anything upstream.

## Result 1 (pre-registered): SOX4 → EZH2 does not survive a genericity control

**Raw result**: SOX4 ranks 12th of 1,378 candidate regulators of EZH2 (top 0.87%), inside the network's own pruned top-20 for that target.

**That number alone is not meaningful**, because SOX4 is already known (GRN-007) to have substantial *generic* network centrality — it scores well as a predicted regulator of many targets, not because of target-specific regulation, but because of its own expression structure in this dataset. The control: SOX4's **median rank-percentile across all 161 targets is top 0.80%** — essentially identical to its EZH2-specific rank of top 0.87% (best case top 0.07%, worst case top 17.36% across targets).

**Conclusion: SOX4's apparent "regulation" of EZH2 is not distinguishable from its typical, generic performance against any target gene in this network.** The pre-registered test does not confirm the literature's SOX4→EZH2 mechanism — it would have looked just as "confirmed" for almost any target gene swapped in for EZH2. This is an honest null result for the specific hypothesis, reported as such rather than smoothed over. It does not mean the Tiwari et al. mechanism is wrong; it means this project's tree-ensemble edge weights cannot distinguish target-specific regulation from SOX4's generic centrality, for this particular edge.

## Result 2 (exploratory, not cherry-picked): all 30 of this project's own ranked candidates, checked systematically

Rather than report only the candidates that happened to look good, every one of the 30 REG-007-ranked candidates was checked the same way (rank as an EZH2 regulator, vs. its own median rank across all 161 targets):

| Candidate | EZH2 rank (of 1,378) | vs. median rank across 161 targets | Better than typical? |
|---|---:|---|---|
| YBX1 | 3 (top 0.22%) | top 0.73% | yes |
| **ASCL1** | 4 (top 0.29%) | top 0.98% | **yes** |
| JUN | 7 (top 0.51%) | top 0.58% | yes (marginal) |
| JUNB | 9 (top 0.65%) | top 0.58% | no |
| TFDP1 | 11 (top 0.80%) | top 2.83% | yes |
| SOX4 | 12 (top 0.87%) | top 0.80% | no |
| FOS | 13 (top 0.94%) | top 0.58% | no |
| SOX11 | 15 (top 1.09%) | top 0.80% | no |
| HES6 | 30 (top 2.18%) | top 1.52% | no |
| INSM1 | 159 (top 11.54%) | top 5.55% | no |

Full 30-row table: `grn014_summary.json`.

**ASCL1 is the one candidate where EZH2 specifically stands out relative to its own typical performance** (rank 4, top 0.29%, vs. its median top 0.98% across all targets — about 3x better than typical). This is directionally consistent with Murai F, et al. *Cell Discov*. 2015;1:15026 (confirmed via Europe PMC, 2026-12-18), which reports that EZH2 and ASCL1 operate within the same SCLC pathway — **though via the opposite causal direction**: EZH2 epigenetically silences the TGF-β type II receptor, suppressing a Smad-dependent pathway that normally activates ASCL1-driven survival signaling; it is not that ASCL1 regulates EZH2's expression. A GRN edge cannot distinguish "these two genes are co-regulated within the same pathway" from "one transcriptionally controls the other," so this is reported as **consistent with, not confirmation of**, the published mechanism's specific direction. It is also an exploratory, not pre-registered, observation — found while checking all 30 candidates systematically, not predicted in advance the way the SOX4 test was.

## A separate, independently important finding: EZH2 itself is a validated SCLC chemoresistance driver

Regardless of what this project's own network edges show, a targeted literature search (prompted by EZH2 being this project's one concretely named mechanism candidate) found that EZH2 is not merely "a cancer gene in general" — it is an independently published, PDX-validated driver of the exact phenomenon this project studies:

Gardner EE, et al. Chemosensitive Relapse in Small Cell Lung Cancer Proceeds through an EZH2-SLFN11 Axis. *Cancer Cell*. 2017;31(2):286-299. doi:10.1016/j.ccell.2017.01.006. (Confirmed via Europe PMC, 2026-12-18.) Using paired chemosensitive/chemoresistant SCLC PDX models, this study found EZH2 silences *SLFN11* via H3K27me3 deposition, driving acquired chemoresistance; EZH2 inhibition restored SLFN11 expression and chemosensitivity, and combining an EZH2 inhibitor with chemotherapy prevented acquired resistance in vivo.

This citation stands on its own and does not depend on Result 1 above. It is cited in Section 4.3 of the final report as independent grounding for why EZH2-pathway genes are biologically relevant to SCLC chemoresistance specifically — separate from, and not strengthened or weakened by, this project's own edge-recovery test.

## What this section does and does not support

- **Does not support**: "this project's network independently recovered the SOX4→EZH2 mechanism" — that specific claim from the prior conversation turn was too quick and does not survive the genericity control run here. It should not be repeated.
- **Does support**: EZH2 is a real, independently published chemoresistance mechanism in SCLC (Gardner et al. 2017), which is relevant context for this project's research question regardless of any edge in this project's own network.
- **Supports, weakly and only as exploratory**: ASCL1 shows a specific (not just generic) association with EZH2 in this project's network, consistent with (not proof of) a published shared-pathway relationship (Murai et al. 2015).
- **No new claim is made about SOX4, ASCL1, or any candidate's causal role in chemoresistance** beyond what Sections 4.1/4.2 of the final report already state.
