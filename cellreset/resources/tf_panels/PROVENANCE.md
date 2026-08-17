# TF Panel Provenance

## `hs_hgnc_curated_tfs_pyscenic.txt`

- **Source URL**: `https://raw.githubusercontent.com/aertslab/pySCENIC/master/resources/hs_hgnc_curated_tfs.txt`
- **Fetched**: 2026-08-17
- **Count**: 1,390 HGNC human gene symbols, one per line, no header
- **Provenance**: This is the curated human transcription-factor list shipped with
  pySCENIC (Aerts lab, aertslab/pySCENIC), used as the TF universe for SCENIC-style
  GRN inference. It is derived from the Lambert et al. 2018 human TF census
  ("The Human Transcription Factors", *Cell* 172(4):650-665) filtered down to TFs
  with reliable cisTarget motif annotations — i.e. TFs that SCENIC/pySCENIC can
  actually build regulons for. Lambert et al.'s full census lists ~1,639 candidate
  human TFs; this 1,390-gene subset is smaller because it excludes TFs lacking a
  usable motif, not because of a different curation standard.
- **Why this list and not the raw Lambert et al. census**: CELL-RESET's planned
  Phase 5 tool is pySCENIC. Using pySCENIC's own curated list means every gene in
  this panel is one pySCENIC can actually use for regulon inference — a TF present
  in the raw Lambert census but absent from this list would not contribute to a
  SCENIC regulon anyway, so checking coverage against the raw census would
  overstate what Phase 5 can use.
- **Not hand-curated or invented by this project.** Fetched verbatim; not edited.
- **Known limitation**: pySCENIC itself is not yet installed in this project's
  environment (see the Phase 3 rigor audit / `cellreset/validation` reports) —
  this panel is being used now only to measure *gene-space coverage*, ahead of
  actually installing and running pySCENIC in Phase 5.

Do not hand-edit this file. If pySCENIC's resource is updated upstream and a
refresh is wanted, re-fetch the same URL and update this provenance file's date.
