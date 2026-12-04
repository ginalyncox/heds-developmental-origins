# SAP v1.0 Freeze — Final Methodological Review Outcome and Pre-Freeze Implementation Specification

Recorded 2026-12-03 (Muse) from the author's final methodological review of
the freeze-decision briefing (commit 65e2d5dcfc). **This document does not
freeze the SAP and does not release the computational gate.** Both await final
methodological review sign-off and explicit authorization.

## Review decisions

### D1 — Pinned-environment confirmation run: EXECUTED; canonical results reproduce
- Routes attempted: Posit CDN R 4.4.3 installer (three URL variants, all
  HTTP 403 — inaccessible from this environment); conda-forge exact
  Bioconductor pins (not carried); conda-forge R base + Posit Package
  Manager Bioconductor 3.20 binaries/source (successful).
- Environment achieved: **R 4.4.3, Bioconductor 3.20 — tximport 1.34.0,
  edgeR 4.4.2, limma 3.62.2** (the exact SAP v0.5 pins). Script:
  `computational/scripts/confirm_pinned_environment.R`; sessionInfo:
  `computational/metadata/sessionInfo_pinned_R44_Bioc320_2026-12-03.txt`.
- Results (GENCODE M25 tx2gene, 43 Salmon files):
  - **filterByExpr (edgeR 4.4.2, stage design): 16,559 genes — the set is
    IDENTICAL to the canonical edgeR 5.0.0 set (0 genes differ either way).**
    The canonical mouse detectable set, and everything downstream of it
    (shared universe 9,078; pathway counts; eligibility), is
    environment-invariant.
  - tximport counts differ slightly between versions: pinned 1.34.0 vs the
    verified replication of 1.42.0 — median relative difference 1.18e-04,
    90.19% of entries within 0.1%. The difference does not propagate to the
    filter set or any downstream result. Recorded as a version note.
  - Pinned filter artifact: MD5 cdcc737ef4521bafb5ecef7d8c05aa03,
    SHA-256 7fc2c2488780d798a974603fd29f77b9f204cfc3a497bf2b6e7d4109c8c53dcf.
- Consequence: no prospective environment amendment is required. Either
  environment may be named canonical at freeze; the validation results are
  the same where it matters.

### D2 — L-1: conditionally accepted (author recommendation recorded)
- CHP target identifiers, record counts, and platform annotation alignment
  confirmed from committed artifacts: the CHP-derived sample matrix carries
  **191 sample columns** (the 191 complete CHP files) across **20,812 target
  rows**, matching the deposited AmpliSeq panel annotation used throughout
  validation; per-file record counts stand in the committed processing
  manifests (v1 pre-PC-1 and v2); probe-level checks stand in
  `computational/metadata/chp_unit_validation.tsv` (prior stage).
- The transformation (log2(RPM+1); PC-1) rests on the per-file RPM sum
  invariant and Thermo Fisher vendor documentation (MAN0017343, MAN0017340).
- **The absence of independent parser validation is preserved** (affxparser
  incompatibility, correction register L-1). Conditional acceptance records
  the limitation; it does not cure it.

### D3 — Filter governance: accepted
Canonical R `edgeR::filterByExpr` governs. The Python port remains a
cross-check only (its 16,918-gene superset does not govern).

### D4 — Sensitivity specifications: as directed
- **Technical-replicate sensitivity (rc1 specification retained):** the
  same-cohort 76-donor sensitivity (17 hEDS / 19 HSD / 40 controls) — omit all
  technical files, recompute donor means; and the same 76 donors using all
  eligible files, to separate cohort from aggregation effects. Ambiguous
  duplicate assignments are evaluated separately; **identical duplicated
  measurements are never counted as independent donor evidence** (primary
  analysis excludes both DI-3 files, per the SAP amendment).
- **Ensembl 100 mapping sensitivity:** executed against the canonical sets
  (run in progress at the time of this record; results appended on
  completion). GENCODE M25 remains primary.
- **PW-02:** nested within PW-01; no independent-confirmation claim.
- **Superseded pre-PC-1 matrices:** diagnostic robustness exercise only;
  they remain marked do-not-use for any primary purpose.

### D5 — PW-06: confirmed ineligible, no replacement.

## Pre-freeze implementation specification (for the frozen SAP)

### Inputs (canonical, checksum-verified 2026-12-03)
- Human: donor-mean RPM matrix (79 donors), detection rule RPM >= 1 in
  >= 20 of 79 donors; input values log2(mean RPM + 1).
- Mouse: tximport lengthScaledTPM counts (GENCODE M25), 43 samples, six-stage
  factor (P0, P7, P14, P21, P28, P35); primary contrast P35 vs P0.
- Shared universe: 9,078 one-to-one ortholog pairs (canonical). Pathway
  register: PW-01 R-HSA-1474244 (192), PW-02 R-HSA-1474290 (51, nested in
  PW-01), PW-03 R-HSA-170834 (84), PW-04 R-HSA-2028269 (18),
  PW-05 R-HSA-449147 (264), PW-06 GO:0035989 (0, ineligible).
- Checksum verification: all canonical local artifacts match the committed
  reproducibility manifest (bytes, MD5, SHA-256); the committed repo
  part-files reconstruct the canonical universe byte-exactly (9,078 rows).

### Models and tests (exact implementation)
- Human: `limma::lmFit` on log2(mean RPM + 1), design ~ group (3 levels;
  rank 3, residual df 76), `limma::eBayes(trend = TRUE)`; equal donor weights.
- Mouse: `edgeR::DGEList` on tximport counts; `edgeR::calcNormFactors`
  (TMM); `limma::voom(dge, design)`; `lmFit`; `eBayes(trend = TRUE)`.
  No additional length offset for the abundance-derived counts (per SAP).
- Filtering defaults: mouse `edgeR::filterByExpr(counts, design = stage
  design)` with package defaults (min.count = 10, min.total.count = 15,
  large.n = 10, min.prop = 0.7) — the call that produced the canonical
  16,559-gene set in both edgeR 4.4.2 and 5.0.0.
- Gene-set testing: `limma::camera` per species on the shared-universe
  indices, set-specific inter-gene correlation estimated by the function
  (inter.gene.cor = NA, per Wu & Smyth 2012), two-sided. Conjunction
  p = max(p_human, p_mouse) per pathway/contrast. Multiplicity: **BY primary**
  across all eligible pathway x human-contrast pairs (up to ten); BH
  secondary. Directions reported separately; no direction-concordance
  significance claim from the two-sided conjunction.

### Package versions
- Pinned (SAP v0.5): R 4.4.3 / Bioc 3.20 — tximport 1.34.0, edgeR 4.4.2,
  limma 3.62.2 (confirmation environment, this record).
- Executed validation: R 4.6.2 / Bioc 3.24 — tximport 1.42.0, edgeR 5.0.0,
  limma 4.0.0 (sessionInfo committed, ff7512b152).

### Commands (validation-stage, as run)
- Pinned confirmation: `Rscript confirm_pinned_environment.R
  pinned_counts.csv pinned_filter.txt` under the R 4.4.3 environment
  (tximport lengthScaledTPM + filterByExpr, stage design) — filter set
  identical to canonical.
- Analysis commands are those specified above; they are **not executed**
  under this record. Execution requires the SAP v1.0 freeze and a separate,
  explicit gate release.

## Status
Briefing and review outcome recorded. The SAP is not frozen; the
computational gate is not released; all existing restrictions preserved.

## Addendum (2026-12-03): D4 Ensembl 100 sensitivity — EXECUTED

Executed against the canonical sets (report:
`computational/reports/ensembl100_sensitivity_report_2026-12-03.md`). All 43
GSE272888 quant files re-acquired from the committed acquisition manifest —
43/43 MD5s match. Run in the pinned environment (R 4.4.3, tximport 1.34.0,
edgeR 4.4.2).

- Mouse detectable: Ensembl 100 **16,574** vs canonical M25 16,559 — a strict
  superset (+15 genes; 0 M25-only). All 15 extra genes are absent from the
  one-to-one ortholog background, so none enters the universe.
- **Shared universe: 9,078 pairs under both annotations — set-identical
  (gained 0, lost 0).**
- Pathway shared counts identical: PW-01 192, PW-02 51, PW-03 84, PW-04 18,
  PW-05 264, PW-06 0. **Eligibility under the 10–500 rule unchanged.**
- Control: rebuilding the canonical universe from its parts reproduced the
  committed canonical file exactly, and the pathway recount reproduced the
  canonical counts — the comparison machinery is verified, not assumed.
- Annotation-content note: 1,397 quant transcripts are absent from the
  Ensembl 100 GTF and were dropped by tximport; no effect on any result.

With this, every pre-freeze item in the freeze-readiness memo and this review
is resolved or formally recorded. Remaining steps are the SAP v1.0 freeze
itself and, separately, the gate release — neither taken here.
