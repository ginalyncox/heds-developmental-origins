# Erratum to the computational execution report of 2026-12-03

Appended 2026-12-03 under corrective action C4. The original report
(`computational/reports/execution_report_2026-12-03.md`) is preserved
unchanged; this erratum corrects its narrative only. The underlying
archived tables were always correct on both points.

1. **Human pathway directions.** The report states human sets trend Up
   in "9 of 10" contrast-pathway combinations. The correct count from
   the archived CAMERA tables is **8 Up / 2 Down**: in HSD vs control,
   PW-03 and PW-04 trend Down; all other human combinations trend Up.
2. **Ensembl 100 wording.** The report states the annotation sensitivity
   "left every universe-level quantity unchanged." Qualified: the mouse
   detectable **set** changed under Ensembl 100 (16,574 vs 16,559, a
   superset); the shared universe (9,078 pairs, set-identical) and every
   quantity derived from it are unchanged. The outcome-level sensitivity
   has since been executed (corrective action C3); all ten conjunctions
   remain null.
3. **Gene-level counts.** The human primary DE counts quoted in the
   report (1,256 and 4,256 at FDR < 0.05) used within-contrast BH and
   are superseded by the SAP-family corrected counts (**1,776** and
   **3,845**) in `computational/results/2026-12-03-corrections/`; see
   the deviation and corrective action record of the same date.
