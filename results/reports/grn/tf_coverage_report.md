# TF Coverage Report — Phase 5 Readiness

**CELL-RESET v8.0.** Generated from a real run of `cellreset.validation.tf_panel` against
`data/processed/annotated/annotated.h5ad` (9,306-gene integrated matrix) and all 27 Phase 1
raw per-dataset outputs. Full data: `results/reports/validation/rigor_report.json` →
`part_tf_coverage`; this file promotes that data to its own dedicated deliverable.

## Panel source (not invented)

- **File**: `cellreset/resources/tf_panels/hs_hgnc_curated_tfs_pyscenic.txt`
- **Source**: `https://raw.githubusercontent.com/aertslab/pySCENIC/master/resources/hs_hgnc_curated_tfs.txt`
  (fetched 2026-08-17; full provenance in `cellreset/resources/tf_panels/PROVENANCE.md`)
- **Derivation**: pySCENIC's own curated human TF list — a subset of the Lambert et al. 2018
  *Cell* human transcription-factor census (~1,639 candidate TFs) filtered to the ~1,390 with
  reliable cisTarget motif annotations. Chosen deliberately over the raw Lambert census
  because CELL-RESET's planned GRN tool is pySCENIC/SCENIC-family — a TF without a usable
  motif in this list would not contribute to a regulon anyway.
- **Count**: 1,390 HGNC gene symbols.
- **Aliases**: not separately enumerated in this pass (the panel is HGNC-symbol-only, matched
  directly against Phase 1/2's HGNC-symbol var_names — no alias resolution was needed because
  every match performed was a direct symbol match, so no coverage gap in this report is
  attributable to an alias-mapping failure). If a future gene panel arrives in a
  non-HGNC-symbol format (e.g. Ensembl IDs), alias mapping will need to be added then.

## Coverage summary

| Category | Count |
|---|---:|
| Total TFs in reference panel | 1,390 |
| TFs present in Phase 2's integrated (9,306-gene) matrix | 678 |
| TFs missing from the integrated matrix | 712 |
| TFs present in *at least one* of the 27 Phase 1 raw datasets | 1,390 |
| TFs present in *all* 27 Phase 1 raw datasets | 458 |
| TFs absent from every raw dataset (genuinely undetected, not a filtering artifact) | 0 |

**Every one of the 1,390 panel TFs is detected somewhere in Phase 1's raw output.** The
712 missing from the integrated matrix are missing because of Phase 2's per-sample
min-cells-per-gene filter propagating through the cross-dataset intersection (see
`cellreset/annotation/marker_expression.py`'s docstring) — not because the genes are absent
from the data. This means the recovery infrastructure that already exists (source marker
expression from Phase 1 raw output, same mechanism Phase 3 uses for its ~63-gene panel) can,
in principle, recover any of these 712 genes for GRN input — at a cost: per-gene availability
still varies dataset-to-dataset (only 458/1,390 are in literally every one of the 27
datasets), so a GRN gene panel sourced this way will have a heterogeneous per-gene sample
size, and that heterogeneity must be documented gene-by-gene, not glossed over.

## Named SCLC master regulators — individual status

| TF | In integrated matrix | In any raw dataset | In all raw datasets | Verdict |
|---|:---:|:---:|:---:|---|
| ASCL1 | ✅ | ✅ | ✗ (26/27) | Already usable |
| NEUROD1 | ✅ | ✅ | ✗ (26/27) | Already usable |
| INSM1 | ✅ | ✅ | ✅ (27/27) | Already usable |
| SOX2 | ✅ | ✅ | ✗ (26/27) | Already usable |
| ONECUT2 | ✅ | ✅ | ✅ (27/27) | Already usable |
| TP53 | ✅ | ✅ | ✅ (27/27) | Already usable |
| SOX9 | ✅ | ✅ | ✅ (27/27) | Already usable |
| MYCL | ✅ | ✅ | ✗ (26/27) | Already usable |
| HES1 | ✅ | ✅ | ✗ (26/27) | Already usable |
| REST | ✅ | ✅ | ✗ (26/27) | Already usable |
| PROX1 | ✅ | ✅ | ✗ (26/27) | Already usable |
| WWTR1 | ✅ | ✗ (0/27) | ✗ | In integrated matrix only, oddly absent from raw check — flag for a follow-up sanity check before GRN use |
| **POU2F3** | ✗ | ✅ (26/27) | ✗ | **Recoverable** from raw |
| **NKX2-1** | ✗ | ✅ (26/27) | ✗ | **Recoverable** from raw |
| **MYC** | ✗ | ✅ (26/27) | ✗ | **Recoverable** from raw |
| **MYCN** | ✗ | ✅ (26/27) | ✗ | **Recoverable** from raw |
| **FOXA2** | ✗ | ✅ (27/27) | ✅ | **Recoverable** from raw, actually complete coverage |
| **ATOH1** | ✗ | ✅ (26/27) | ✗ | **Recoverable** from raw |
| **YAP1** | ✗ | ✗ (0/27) | ✗ | **Genuinely absent** — not a filtering artifact |
| **RB1** | ✗ | ✗ (0/27) | ✗ | **Genuinely absent** |
| **NOTCH1** | ✗ | ✗ (0/27) | ✗ | **Genuinely absent** |
| **NOTCH2** | ✗ | ✗ (0/27) | ✗ | **Genuinely absent** |
| **NOTCH3** | ✗ | ✗ (0/27) | ✗ | **Genuinely absent** |

**11/23 named SCLC-priority TFs are missing from the integrated matrix; 6 of those are
recoverable from Phase 1 raw output using existing infrastructure; 5 (YAP1, RB1, NOTCH1/2/3)
are absent from every one of the 27 raw datasets outright** — a genuine data-coverage gap in
this specific cohort (likely reflecting the low sequencing depth typical of PDX/tumor scRNA-seq
for lower-expressed genes, or true low expression of these particular genes in this cell
population), not something Phase 2's filtering can be blamed for or recovery infrastructure
can fix. Any GRN result should either drop these 5 or explicitly flag that their absence
prevents assessment of NOTCH-pathway or YAP1/Hippo-pathway or RB1-loss-related regulatory
programs.

## Required action before GRN inference (not yet done)

Build an expanded gene panel for the actual GRN input matrix combining (a) the 678 panel TFs
already in the integrated matrix, (b) the 712 missing-but-recoverable TFs pulled from Phase 1
raw via `marker_expression.py`-style sourcing, and (c) enough non-TF target genes (the
integrated matrix's other ~7,900 genes) for GRNBoost2/SCENIC to have real targets to link TFs
to. This expansion has NOT been built yet — it is the next concrete Phase 5 engineering task.
