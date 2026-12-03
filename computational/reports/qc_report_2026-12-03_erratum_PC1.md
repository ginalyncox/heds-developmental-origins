# Erratum to qc_report_2026-12-03.md (issued 2026-12-03, validation stage)

The QC report states the CHP inverse transform as RPM = 2^value and
describes the per-file back-transformed sum as ~1.02 x 10^6. Both are
superseded: the stored CHP value is **log2(RPM + 1)** and the correct
inverse is **RPM = 2^value - 1**, under which every complete file sums
to 1,000,000 within float32 rounding (999,998.9-1,000,000.7). The first
extractor therefore emitted RPM + 1; all matrices were rebuilt with the
corrected transform on 2026-12-03 and the processing manifest
superseded by the reproducibility manifest in
computational/reports/validation_report_2026-12-03.md. Findings DI-1,
DI-2 and DI-3, the parentage analysis (computed on the stored values)
and all cohort counts are unaffected.
