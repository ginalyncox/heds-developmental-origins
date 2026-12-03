# Correction and integrity register — Beyond Genetics

Opened 2026-12-03. Two classes of entry, kept distinct: **DI** =
deposited-data integrity findings (defects in the public deposits,
not in our processing); **PC** = processing corrections (defects in
our own pipeline, found by validation).

| ID | Class | Finding | Status / disposition |
|---|---|---|---|
| DI-1 | Deposited data | 9 of 200 GSE218012 CHP payloads truncated inside intact .gz files (GEO filelist sizes match the deposit byte-for-byte). Donor P4 (hEDS) has no complete file; P5, P7, H12 survive via single technical-replicate files. | Files excluded (GSE218012_exclusion_log.tsv). Cohort 79 donors (19 hEDS / 20 HSD / 40 controls). Sensitivity lists committed. Open only in the sense that a repaired GEO deposit would supersede it. |
| DI-2 | Deposited data | GSE272888 publication reports 46 RNA-seq samples passing QC; GEO deposits 43 (P14 has 6, below the paper's 7-9 per stage). | Preserved as a discrepancy in all reports. Analysis proceeds on the 43 deposited samples; no samples invented. |
| DI-3 | Deposited data | Technical-replicate CHP files for C11 (GSM6732622) and C31 (GSM6732672) are byte-identical duplicates; true donor indeterminate. | Both copies excluded from donor means and from inferential inputs; retained flagged in the sample matrix. |
| PC-1 | Processing | CHP inverse transform: the first extractor used RPM = 2^value; the stored value is log2(RPM + 1), so all first-generation matrices held RPM + 1. Found by the SAP v0.5 vendor-validation requirement; proven by the exact per-file sum invariant (1,000,000 within float rounding on all 191 complete files) and the vendor log2(RPM + 1) convention. | Corrected extractor committed; all matrices rebuilt; original processing manifest preserved as processing_manifest_v1_pre_PC1.tsv, corrected as processing_manifest_v2.tsv; obsolete matrices archived under a do-not-use marker in the data store. QC report erratum issued. Closed. |

Entries are appended, never rewritten. A finding moves to closed only
with its evidence and remedy recorded.

| DV-1 | Validation discrepancy | The Python replication of tximport lengthScaledTPM used per-sample average transcript lengths; tximport's makeCountsFromAbundance() uses rowMeans(length) across samples. Median per-gene maximum relative difference 22.4% before correction; exact after (median 1.3e-15). Canonical mouse detectable set (R tximport + R edgeR::filterByExpr): 16,559 genes (Python provisional: 16,571). Shared universe 9,067 -> 9,078. PW-05 265 -> 264; all other pathway counts unchanged; no eligibility or hypothesis change. Python filter port is a 359-gene superset of the canonical filter and does not govern. | Resolved 2026-12-03; canonical R implementation governs; see validation report section 5 |
| L-1 | Unresolved limitation | affxparser 1.86.0 cannot parse the ampliSeqRNA CHP files (native ParameterMismatchException; R process crash; log preserved). No independent-parser cross-check of the CHP transformation (PC-1) is available via this route. The transformation is NOT described as independently parser-validated; it rests on the per-file RPM sum invariant and Thermo Fisher vendor documentation. | Open limitation, recorded 2026-12-03 |
