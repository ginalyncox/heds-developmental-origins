# Independent methodological audit — pass 01
2026-12-03. AI-assisted reviewer distinct from execution agent; not external expert review or independent computational replication.
Inspected execution report blob ba064ae8b71cd06f76e97831b39f24774139d3d0, conjunction table e3fdc903d14c5e7ca43d42c8fc877ccbba93c2a2, frozen SAP d1786b614696684f72a4e589b05400cd106e7c26.
## Verified from archived table
Ten distinct pathway/contrast combinations; max of species p-values matches each conjunction. Recomputed BH step-up and BY using harmonic factor H10: all BH 0.969391763044563, all BY 1. No primary rejection. Human directions are 8 Up and 2 Down (PW03 and PW04 HSD), not 9 Up as reported. Mouse 4 Down, 1 Up across five unique sets. Correct narrative without altering original archive.
## Open discrepancies
A01: execution report explicitly says gene-level BH within contrast; SAP requires BH across gene-by-primary-contrast tests within species, secondary family separate. Inspect code and tables; if confirmed, preserve original and perform SAP-compliant correction with dated post-outcome deviation record. Do not treat reported DE counts as SAP-compliant until resolved.
A02: report lists logFC, AveExpr, t, p, BH FDR, but SAP also requires SE and CI. Verify tables and add if missing.
A03: report describes Ensembl100 universe-level sensitivity, not outcome sensitivity required by SAP. Verify whether outcome run exists. Earlier freeze record states 16574 vs 16559 detectable mouse genes, shared universe unchanged; report wording 'every universe-level quantity unchanged' needs qualification.
A04: direction summary discrepancy above.
A05: inspect scripts, logs, bug fixes, package sessionInfo, manifest and input checksums; sensitivity tables not yet independently inspected. No independent rerun.
Primary arithmetic verified, full methodological sign-off withheld. No frozen SAP or original execution artifacts changed.
