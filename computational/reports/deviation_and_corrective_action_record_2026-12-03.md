# Post-outcome deviation and corrective action record

Dated 2026-12-03. Prepared by Muse (execution agent) under the author's
explicit authorization of corrective actions C1–C4, following independent
methodological audit pass 01 (`independent-audit-pass-01-2026-12-03.md`)
and the response record (`audit_pass_01_response_2026-12-03.md`).
**The frozen SAP v1.0 is unchanged. All original execution artifacts are
preserved unchanged.** Corrected outputs are archived separately under
`computational/results/2026-12-03-corrections/` and are distinguished
from original results throughout.

## Deviations confirmed

- **A01 (BH family scope).** Gene-level BH was applied within each
  contrast; the frozen SAP specifies BH across gene-by-primary-contrast
  tests within each species, secondary tests in a separate labeled
  family. Deviation confined to the two human primary contrasts.
- **A02 (uncertainty reporting).** Archived gene-level tables lacked
  standard errors and confidence intervals required by the SAP's
  reporting specification.
- **A03 (sensitivity scope).** The Ensembl 100 sensitivity had been
  executed at mapping/universe level only; no outcome-level run existed.
- **A04 (narrative error).** The execution report stated human pathway
  directions as 9 Up / 1 Down; the archived tables show 8 Up / 2 Down.

## Verification before correction (safeguard)

All 14 gene-level fits were regenerated in the pinned environment
(R 4.4.3, tximport 1.34.0, edgeR 4.4.2, limma 3.62.2) and compared with
the original archived tables under a documented tolerance of
|delta logFC| <= 1e-8 and relative |delta p| <= 1e-6. **Observed maxima
across all 14 tables: |delta logFC| <= 5.4e-15; relative |delta p| <=
5.1e-15** — machine precision, far inside tolerance. No discrepancy
required investigation. Machine-readable record:
`results/2026-12-03-corrections/verification_regenerated_vs_archived.tsv`.

## Corrections applied

- **C1 (A01).** Corrected human primary tables carry BH adjusted
  p-values computed across the gene-by-primary-contrast family
  (12,462 genes x 2 contrasts = 24,924 tests), with the original
  within-contrast values retained in a labeled column. Corrected
  FDR < 0.05 counts: **hEDS vs control 1,776** (original report: 1,256);
  **HSD vs control 3,845** (original: 4,256). Family verification for the
  remaining contrasts: mouse primary family is the single primary
  contrast (16,559 tests — values unchanged); human secondary contrasts
  (hEDS vs HSD; pooled) and mouse secondary contrasts (five adjacent)
  form the separate labeled secondary family with within-contrast BH
  (values verified equal to the originals); sensitivity contrasts use
  within-contrast BH as a labeled sensitivity family.
- **C2 (A02).** Every gene-level contrast table (human primary and
  secondary, mouse primary and secondary, and the four sensitivity
  tables) was regenerated with standard errors and 95% confidence
  intervals. **Uncertainty method:** for each contrast coefficient, the
  standard error is the limma moderated standard error,
  SE = stdev.unscaled x sqrt(s2.post) from the empirical-Bayes fit
  (trend = TRUE); the 95% interval is logFC +/- t(0.975, df.total) x SE
  with df.total = df.residual + df.prior — the interval `limma::topTable`
  reports with confint = TRUE.
- **C3 (A03).** Outcome-level Ensembl 100 sensitivity executed (primary
  annotation, pathway definitions and thresholds unchanged): mouse
  tximport + filterByExpr under Ensembl 100 (16,574 genes), TMM + voom,
  primary-contrast DE (7,618 of 16,574 at FDR < 0.05 vs 7,613 of 16,559
  primary), CAMERA on the set-identical shared universe, and conjunctions
  recomputed with the unchanged human results. Mouse CAMERA p-values move
  only in the third decimal; **all ten conjunctions remain null**
  (BY = 1.000 throughout; BH = 0.969). The primary conclusion is
  insensitive to the annotation choice at outcome level as well.
- **C4 (A04).** Narrative erratum appended as
  `computational/reports/execution_report_erratum_2026-12-03.md`.

## Distinction of records
Original results: `computational/results/2026-12-03/` (unchanged).
Corrected and supplementary results:
`computational/results/2026-12-03-corrections/` (tables suffixed
_CORRECTED or _SENSITIVITY, each carrying its BH family label and, for
the human primaries, the original within-contrast adjusted values).
Where the two disagree (human primary adjusted p-values and derived
counts), the corrected archive governs under the frozen SAP.
