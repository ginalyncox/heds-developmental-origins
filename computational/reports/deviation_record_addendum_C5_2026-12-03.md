# Addendum C5 to the deviation and corrective action record

Dated 2026-12-03. Incorporates corrective action **C5** (authorized by
the author after the methodological clarifications of the same date)
into `deviation_and_corrective_action_record_2026-12-03.md`. That record
and all original and previously corrected artifacts are preserved
unchanged; C5 outputs are archived alongside them under
`computational/results/2026-12-03-corrections/` with the suffix `_C5`.

## C5 — Pooled gene-by-secondary-contrast BH families

- **Interpretation (from the clarifications document):** the frozen
  SAP's "secondary tests labeled separately" is read by parallel
  construction with the primary family as a separate family pooling
  gene-by-secondary-contrast tests within each species.
- **Families, verified by automated assertion in the execution script:**
  human secondary = 2 contrasts x 12,462 genes = **24,924 tests**;
  mouse secondary = 5 contrasts x 16,559 genes = **82,795 tests**.
  (Primary-family control assertions also run: human 24,924; mouse
  16,559 — primaries untouched by C5.)
- **Method:** raw p-values, point estimates, standard errors and
  confidence intervals are carried over from the C1/C2 corrected tables
  **unchanged** — asserted in code against those tables at tolerance
  1e-12 (SE, CI, logFC, p) before any C5 table was written. Only the
  adjusted p-values change; each C5 table retains the superseded
  within-contrast values in the labeled column
  `adj.P.Val.within_contrast_C2`, and its governing family in
  `bh_family`.
- **Superseded significance counts (FDR < 0.05), within-contrast (C2)
  -> pooled family (C5):** human hEDS vs HSD 706 -> **1,065**; human
  pooled vs control 4,076 -> **3,542**; mouse P7 vs P0 2,688 -> **1,598**;
  P14 vs P7 1,419 -> **1,065**; P21 vs P14 161 -> **324**; P28 vs P21
  35 -> **259**; P35 vs P28 2 -> **165**. Where the C2 and C5 tables
  disagree, the C5 tables govern for secondary contrasts under the
  frozen SAP.
- **Recurrence prevention:** the C5 script asserts multiplicity family
  sizes and the required output columns (identifier, logFC, SE, CI.L,
  CI.R, AveExpr, t, P.Value, adj.P.Val, bh_family, superseded-value
  column) before writing any table; an assertion failure halts
  execution. (One assertion did fire during C5 preparation — a column-
  name mismatch in the mouse table builder — and was corrected before
  any output was produced; see correction_C5_log.txt.)

## CI verification — actual fitted df.total for every model

Each fitted object's own `df.total` was read directly and checked
elementwise against df.residual + df.prior; no cap is applied in any
fit (df.total never below the sum). Archived intervals were compared
against `limma::topTable(confint = TRUE)` for every contrast of every
model; all within 1e-8 (observed at machine precision). Full table:
`results/2026-12-03-corrections/ci_df_verification_all_models.tsv`.

| Model | df.residual | df.total | Cap |
|---|---|---|---|
| Human donor (primary + secondary) | 76 | 80.2831 | none |
| Mouse stage (primary + secondary) | 37 | 41.6347 | none |
| Human sensitivity A (no technical) | 73 | 77.3491 | none |
| Human sensitivity B (all eligible) | 73 | 77.2148 | none |
| Mouse Ensembl 100 sensitivity | 37 | 41.6291 | none |

(df.total is constant across genes within each fit under the trend
model; ranges in the archived table.)
