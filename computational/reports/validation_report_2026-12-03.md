# Final pre-analysis validation report, 2026-12-03

Basis: Statistical Analysis Plan v0.5 (commit 0268532). This stage
completes the remaining technical blockers listed in SAP v0.5. **No
differential expression and no enrichment were run.** The analysis gate
remains closed until SAP v1.0 is frozen and explicitly released.

## PC-1 (Processing Correction) — CHP inverse transform

Registered separately from the deposited-data integrity findings
DI-1/2/3: PC-1 is a defect in our own processing, found by the SAP v0.5
validation requirement.

- The QC stage used RPM = 2^value. The stored CHP value is in fact
  **log2(RPM + 1)**, so the correct inverse is **RPM = 2^value - 1**.
- Evidence: (i) Thermo Fisher's ampliSeqRNA / Transcriptome Analysis
  Console convention is log2(RPM + 1) (kit user guide MAN0017343
  describes the plugin's log2 RPM outputs; Torrent Suite 5.6 release
  notes MAN0017340 record that the plugin emits CHP files for TAC);
  (ii) numerical proof on the deposit itself: sum of (2^v - 1) over
  each complete file is 1,000,000 within float32 rounding — median
  exactly 1,000,000.0, range 999,998.9-1,000,000.7 across all 191
  complete files — while the old transform left a consistent ~1.46%
  excess; (iii) the smallest positive stored value in any file is
  0.058 (RPM 1.04), i.e. signals begin just above RPM 1, and no stored
  value is negative.
- Zero handling is thereby settled, not assumed: with the +1 offset a
  stored 0.0 is exactly RPM 0 (not detected). The zero sentinel and the
  transform are the same fact.
- Impact: every value in the first matrices was RPM + 1 instead of RPM.
  All three matrices were rebuilt with the corrected extractor
  (computational/scripts/extract_chp.py, correction noted in its
  header). Replicate parentage results (computed on stored values),
  DI-1/2/3, cohort counts and the pathway-stage results (symbol-based)
  are unaffected.
- Preservation and supersession: the original processing manifest is
  preserved as `processing_manifest_v1_pre_PC1.tsv`; the corrected one
  is `processing_manifest_v2.tsv`. The pre-correction matrices are
  archived in the data store under `matrices_superseded_PC1/` with a
  do-not-use README, and the canonical matrices directory carries a
  PC-1 notice naming the governing manifest. Content check: archived
  matrices equal canonical + 1.0000 at every positive entry and 0 at
  every zero (gzip container checksums differ between generations
  because gzip headers embed timestamps; content equivalence is the
  verified relation). **Route unavailable — unresolved limitation L-1.** affxparser 1.86.0 `readChp()` on a decompressed ampliSeqRNA CHP file (GSM6732593_C1) terminated the R process with a native `affymetrix_calvin_exceptions::ParameterMismatchException` (error preserved in the validation log). No independent-parser cross-check of the CHP transformation is available through this route. **The CHP transformation (PC-1) is therefore NOT independently parser-validated**; it rests on (i) the exact per-file invariant — sum of (2^v − 1) over detected targets equals 1,000,000 RPM (median exactly 1,000,000.0, range 999,998.9–1,000,000.7 across all 191 complete files) — and (ii) Thermo Fisher vendor documentation (MAN0017343, MAN0017340, ASHG poster) stating the CHP abundance is stored as log2(rpm + 1) by Torrent Suite plugin v5.12.0.0.

## Genome-wide ortholog background and shared detectable universe

- Background: Ensembl Compara release 116, restricted to
  ortholog_one2one pairs and enforced unique in both directions:
  **17,146 human-mouse gene pairs** (data store:
  validation/ortholog_background_1to1.tsv, checksum in the
  reproducibility manifest). This is the genome-wide background SAP
  v0.5 requires, not the union of candidate pathway genes.
- Human detectable universe (SAP v0.5 filter, applied to the corrected
  donor means): donor-mean RPM >= 1 in >= 20 of 79 donors keeps 12,462
  of 20,812 panel genes; 10,314 carry a unique Ensembl gene ID (775
  panel symbols are Ensembl-ambiguous and 1,373 have no Ensembl gene
  under that symbol — both classes excluded from the shared universe
  and listed in the data store).
- Mouse detectable universe: tximport lengthScaledTPM gene counts
  (GENCODE M25) filtered with edgeR filterByExpr defaults under the
  six-stage design keeps 16,571 of 55,401 genes. **Resolved (discrepancy DV-1), with the canonical R implementation governing.** Stage-by-stage numerical agreement between the Python replication and R tximport 1.42.0 (34,873 genes × 43 samples):

| Stage | Quantity | Agreement |
|---|---|---|
| 1. Transcript aggregation | Gene counts = Σ NumReads | Exact (max rel. diff 5.0e-15) |
| 2. Abundance | Gene TPM = Σ TPM | Exact (max rel. diff 4.9e-15) |
| 3. Average transcript length | Exported length = TPM-weighted mean EffectiveLength per sample | Exact for expressed genes; **but tximport's counts use rowMeans(length) across samples** (`makeCountsFromAbundance`), not the per-sample matrix |
| 4. Library scaling | Columns scaled to raw-count library sizes | Exact (column sums identical) |
| 5. Filtering | edgeR::filterByExpr on the counts | Canonical R: **16,559 genes**. The Python filter port, run on the corrected counts, keeps 16,918 — a strict superset (+359, 2.1%); the port is not bit-exact and the R result governs |

The original Python replication used per-sample lengths at stage 3, producing a median per-gene maximum relative difference of 22.4% against tximport. Substituting rowMeans(length) makes the replication **exact** (median relative difference 1.3e-15; maximum 2.4e-14; 100.00% of entries within 0.1%).

**Recalculated canonical results** (R tximport counts + R filterByExpr; human side unchanged):

| Quantity | Python-derived (provisional) | Canonical R | Delta |
|---|---|---|---|
| Mouse detectable genes | 16,571 | 16,559 | −12 |
| Shared detectable universe (ortholog pairs) | 9,067 | 9,078 | +11 (−9 / +20) |
| PW-01 shared genes | 192 | 192 | 0 |
| PW-02 | 51 | 51 | 0 |
| PW-03 | 84 | 84 | 0 |
| PW-04 | 18 | 18 | 0 |
| PW-05 | 265 | 264 | −1 |
| PW-06 | 0 | 0 | 0 |

PW-06 note: under the canonical filter both mouse orthologs (Scx, Bmp4) pass the mouse side; the pairs remain outside the universe on the **human** side (SCX is not on the AmpliSeq panel; BMP4 is not human-detectable under the SAP rule).

**Hypothesis and eligibility impact: none.** Eligibility (10–500 shared genes) is unchanged for all six pathways — PW-01 through PW-05 eligible, PW-06 ineligible — and no prespecified primary hypothesis is altered. The PW-05 membership change (−1 gene) does not affect its eligibility or its nested relationship to PW-01.
- **Shared detectable universe: 9,067 ortholog pairs** (committed in
  five parts as shared_universe_part1..5.tsv; assemble by
  concatenation, header in part 1).
- Final pathway memberships on the shared universe (committed as
  final_pathway_membership.tsv):

| Pathway | Source genes | Shared detectable | Eligible (10-500) |
|---|---|---|---|
| PW-01 ECM organization | 321 | 192 | yes |
| PW-02 Collagen formation | 90 | 51 | yes |
| PW-03 TGF-beta signaling | 94 | 84 | yes |
| PW-04 Hippo signaling | 20 | 18 | yes |
| PW-05 Interleukin signaling | 451 | 265 | yes |
| PW-06 tendon development | 2 | 0 | **no — ineligible, not substituted** |

PW-06 falls to zero on the shared universe: SCX is not on the panel,
and the BMP4 pair does not survive the joint detection filters.

## Salmon reference investigation

**Complete.** The deposited transcript set (111,462 transcripts) was compared against Ensembl 100 GRCm38 (98.75% coverage), GENCODE M24 (98.71%), M25 (98.67%), M26 (98.45%), and M25 BASIC (51.28%, ruled out). The exact reference is **unidentified** but immaterial: mouse detectable counts are identical under every full-length candidate at pathway level, gene-level detectable counts differ by at most 29 genes (0.18%), and a full Ensembl-100 sensitivity build reproduces the shared detectable universe exactly. GENCODE M25 is retained as primary (SAP-pinned); Ensembl 100 is prespecified as the sensitivity annotation.

## Covariates and design rank

Available covariates, from the deposited GEO metadata itself:

- Human (GSE218012): per-sample characteristics are disease, disease
  state, tissue and cell type only. **No age, no sex, no batch, no
  culture variables are deposited.** The primary donor-level model is
  therefore unadjusted by necessity; SAP v0.5's "adjust if estimable"
  has nothing to estimate from. Any demographic adjustment would
  require data outside the deposit.
- Mouse (GSE272888): time point and tissue only. Sex is balanced per
  the publication but not recorded per sample; the three sequencing
  pools are not assigned per sample (SAP v0.3 already flags this
  residual confounding). Genotype is not a variable: the atlas animals
  are the Scx-Cre;Rosa-Ai9 reporter line.
- Design rank, computed numerically from the actual tables: human
  donor-level ~ clinical_group (79 x 3) has rank 3, residual df 76 —
  full rank. Mouse ~ stage, six levels (43 x 6) has rank 6, residual
  df 37 — full rank, and the primary P35 vs P0 contrast is estimable.
  No group/batch confounding can arise from deposited variables, since
  no batch variable exists in either deposit.

## R execution environment

Executed validation environment: **R 4.6.2, Bioconductor 3.24 — tximport 1.42.0, edgeR 5.0.0, limma 4.0.0** (sessionInfo committed with this package). SAP v0.5 pins R 4.4 / Bioconductor 3.20 (tximport 1.34.0, edgeR 4.4.2) for production; the lengthScaledTPM rule below was read directly from the installed tximport 1.42.0 source (`makeCountsFromAbundance`). Confirmation under the pinned versions remains scheduled via the project's CI workflow and is recorded here as an open environment item, not assumed.

The staged GitHub Actions workflow (computational/ci/
acquire-metadata.yml) now installs the full SAP package set (GEOquery,
Biobase, limma, edgeR, tximport) under R 4.4 and records sessionInfo;
it still needs its move into .github/workflows/ and a first manual run.

## Reproducibility

`computational/metadata/reproducibility_manifest_2026-12-03.tsv`
records every artifact of this stage (both processing manifests, the
background, both detectable universes, the shared universe parts, the
final memberships, scripts) with byte sizes and MD5/SHA-256 checksums.

## Gate

All SAP v0.5 technical blockers are addressed above. Differential
expression and enrichment remain unauthorised until SAP v1.0 is frozen
and the analysis gate is explicitly released.
