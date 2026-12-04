# Response to independent methodological audit — pass 01

Prepared 2026-12-03 by Muse (execution agent) in response to
`computational/reports/independent-audit-pass-01-2026-12-03.md`.
All findings below were verified against the archived artifacts. **No
analytical output has been modified by this response; all original
execution artifacts are preserved.** Corrective actions are proposed,
not executed, pending author approval.

## Item 1 / A01 — Gene-level BH family scope: CONFIRMED DEVIATION

- Frozen SAP v1.0: "BH FDR across gene-by-primary-contrast tests within
  each species", with secondary tests in a separate labeled family.
- As executed: BH was applied **within each contrast separately**
  (limma `topTable` default), as the execution report states.
- Scope of the deviation: the two **human primary contrasts** only.
  The mouse has a single primary contrast (P35 vs P0), so the two scopes
  coincide there and the mouse numbers are unaffected. Human secondary
  contrasts (hEDS vs HSD; pooled) were labeled separately, consistent
  with the SAP's secondary family.
- Quantified impact (recomputed from the archived p-values; the archived
  tables themselves are unchanged): under the SAP family (BH across
  12,462 genes x 2 primary contrasts = 24,924 tests), the FDR < 0.05
  counts are **hEDS vs control 1,776** (vs 1,256 as reported) and
  **HSD vs control 3,845** (vs 4,256 as reported). The pooled family's
  effect differs by contrast, as expected when families with different
  signal densities are combined.
- **Until corrective action C1 is executed, the reported human primary
  DE counts (1,256 and 4,256) must not be treated as SAP-compliant.**
  The pathway-level primary results are unaffected: the audit
  independently verified all ten conjunction p-values and their BY/BH
  corrections.

## Item 2 / A02 — Standard errors and confidence intervals: CONFIRMED ABSENT

- Archived gene-level tables carry: gene id, logFC, AveExpr, t, P.Value,
  adj.P.Val, B. **No standard errors and no confidence intervals** are
  present in any archived contrast table.
- The frozen SAP requires reporting "log fold changes, uncertainty,
  p-values and BH FDR"; the audit reads the uncertainty requirement as
  SE and CI. The archived tables satisfy it only partially (t and B are
  reported; SE and CI are not).

## Item 3 / A03 — Ensembl 100 sensitivity scope: FACT CONFIRMED

- What was executed (freeze-review D4, as specified there): a **mapping
  sensitivity** — tximport and filterByExpr under the Ensembl 100
  annotation, shared-universe construction, and pathway membership
  counts. Result: mouse detectable 16,574 vs 16,559 (superset, +15);
  universe set-identical (9,078); pathway counts identical.
- **No outcome-level Ensembl 100 sensitivity exists**: differential
  expression and CAMERA were not run under the Ensembl 100 annotation.
- Wording qualification (audit A03): the execution report's phrase that
  the annotation sensitivity "left every universe-level quantity
  unchanged" is imprecise — the mouse detectable **set** changed (+15
  genes); what is unchanged is the shared universe and every quantity
  derived from it. The erratum (C4) records the qualified wording.

## Item 4 / A04 — Human direction count: CONFIRMED ERROR (8 Up / 2 Down)

Verified from the archived CAMERA tables: hEDS vs control — 5 Up;
HSD vs control — PW-01, PW-02, PW-05 Up and **PW-03, PW-04 Down**.
Total **8 Up / 2 Down**, as the audit states. The execution report's
"9 of 10" is a narrative counting error in the report text only; the
underlying tables and the conjunction computation are correct (and were
independently verified by the audit).

## Proposed corrective actions (awaiting author approval)

- **C1 (A01):** SAP-compliant correction archive — supplementary tables
  for the two human primary contrasts carrying BH adjusted p-values
  computed across the 24,924-test gene-by-contrast family, published
  alongside (never replacing) the original tables, with a dated
  post-outcome deviation record. Secondary contrasts unchanged.
- **C2 (A02):** Regenerate all gene-level contrast tables with standard
  errors and 95% confidence intervals added (deterministic rerun of the
  identical fits; point estimates and p-values verified against the
  archived tables to full precision as the correction's own preflight),
  archived as a supplementary set with originals preserved.
- **C3 (A03):** Execute the outcome-level Ensembl 100 sensitivity:
  mouse tximport/filterByExpr/voom under Ensembl 100, mouse primary DE
  and CAMERA on the (identical) shared universe, conjunctions
  recomputed with the unchanged human results; archived as a labeled
  sensitivity set with a comparison against the primary results.
- **C4 (A04 + A03 wording):** Narrative erratum appended to the
  execution record correcting the human direction count to 8 Up / 2
  Down and qualifying the Ensembl 100 wording as above. The original
  report is not altered.

## Status
Primary pathway arithmetic: verified by the audit. Deviations A01 and
A02 confirmed; A03 fact confirmed; A04 confirmed. Full methodological
sign-off remains withheld (audit) pending the corrective actions above
and the audit's own A05 inspection. The frozen SAP is unchanged; no
exploratory tests have been added.
