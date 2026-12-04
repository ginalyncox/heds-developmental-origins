# Methodological clarifications — secondary BH families and CI degrees of freedom

Prepared 2026-12-03 by Muse at the author's request, for inclusion with
the final archive confirmation of corrective actions C1–C4. All existing
artifacts are preserved; no analytical output is modified by this
document, and no further corrective execution has been performed.

## Clarification 1 — Secondary BH correction families

**SAP text.** Frozen SAP v1.0 defines the primary family explicitly —
"BH FDR across gene-by-primary-contrast tests within each species" — and
states only that "secondary tests [are] labeled separately", without a
separate sentence defining the secondary family's construction.

**Interpretation.** By parallel construction with the primary family's
definition, the separate secondary family pools **gene-by-secondary-
contrast tests within each species**: human secondary family = 2
contrasts (hEDS vs HSD; pooled cases vs control) x 12,462 genes =
24,924 tests; mouse secondary family = 5 adjacent-stage contrasts x
16,559 genes = 82,795 tests. Corrective action C1 applied within-
contrast BH to the secondaries; under this interpretation that is a
discrepancy in the secondary tables. The primary family, the ten
conjunction tests, and every primary conclusion are unaffected. The
76-donor sensitivity contrasts are not placed in either family by the
SAP; they remain a separately labeled sensitivity family
(within-contrast), as archived.

**Quantified discrepancy** (recomputed from the archived raw p-values;
artifacts unchanged). FDR < 0.05 counts, within-contrast as archived vs
pooled secondary family:

| Contrast | Within-contrast | Pooled family |
|---|---|---|
| Human hEDS vs HSD | 706 | 1,065 |
| Human pooled vs control | 4,076 | 3,542 |
| Mouse P7 vs P0 | 2,688 | 1,598 |
| Mouse P14 vs P7 | 1,419 | 1,065 |
| Mouse P21 vs P14 | 161 | 324 |
| Mouse P28 vs P21 | 35 | 259 |
| Mouse P35 vs P28 | 2 | 165 |

**Proposed further corrective execution (awaiting authorization):**
supplementary secondary tables carrying the pooled-family adjusted
p-values, published alongside the existing tables with a dated record,
mirroring the C1 pattern. No secondary result bears on the primary
pathway conclusions under either family definition.

## Clarification 2 — Confidence intervals use the fitted object's df.total

Verified directly against the limma fitted objects (script archived with
the corrections):

- The `eBayes` fitted object carries a `df.total` component, and it is
  **elementwise identical** to df.residual + df.prior for every gene
  (human fit: df.residual = 76, df.prior = 4.283, df.total max = 80.283).
- **No cap is applied**: df.total is never less than the sum in these
  fits; the reconstruction and the object's own value coincide exactly.
- The archived 95% intervals were compared with `limma::topTable
  (confint = TRUE)` — limma's own interval computed from the fitted
  object — for the human primary contrasts: maximum absolute difference
  in CI bounds <= 5.1e-15, and in standard errors <= 5.6e-16. The
  archived intervals are therefore the fitted object's intervals, not an
  approximation of them.

No correction arises from Clarification 2.
