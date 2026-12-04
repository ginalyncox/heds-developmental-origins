# SAP v1.0 Freeze Decisions — Briefing with Artifact References

Prepared 2026-12-03 (Muse) at the author's request. This briefing supports the
final methodological review. **It does not freeze the SAP and does not release
the computational gate.** Companion document:
`computational/reports/sap_v1_freeze_readiness_2026-12-03.md` (commit 706a26739b).

## Canonical universe verification (summary)

- Stage-by-stage agreement between the Python replication and R tximport
  1.42.0 (34,873 genes x 43 samples): transcript aggregation exact
  (max rel. diff 5.0e-15); abundance exact (4.9e-15); average-length stage
  identified as the DV-1 locus (tximport uses rowMeans(length) across
  samples in makeCountsFromAbundance); library scaling exact. Corrected
  replication: median relative difference 1.3e-15, 100% of entries within 0.1%.
- Canonical mouse detectable set: 16,559 genes (edgeR::filterByExpr on R
  tximport counts). Canonical shared universe: 9,078 ortholog pairs
  (provisional 9,067; delta -9/+20). Pathway recount: PW-01 192, PW-02 51,
  PW-03 84, PW-04 18, PW-05 264 (provisional 265), PW-06 0.
  **No eligibility change (10-500 rule) and no primary-hypothesis change.**
- Artifacts: validation report (commit b6b80d3dd4), correction register incl.
  DV-1 (b6b80d3dd4), canonical universe parts and mouse detectable parts
  (c1987edc1e; 79d30f6a85; 254e3b4928), canonical pathway counts/membership
  (a0d4fd54ff), reproducibility manifest, 28 artifacts (9e3372ec48).

## The five freeze decisions

### D1. Governing software environment
- Executed validation environment: R 4.6.2 / Bioconductor 3.24, tximport
  1.42.0, edgeR 5.0.0, limma 4.0.0. Artifact:
  `computational/metadata/sessionInfo_2026-12-03.txt` (commit ff7512b152).
- SAP v0.5 pinned environment: R 4.4 / Bioc 3.20, tximport 1.34.0,
  edgeR 4.4.2. Artifact: `computational/statistical-analysis-plan.md`
  (commit 0268532).
- **Pinned-environment execution status: NOT executed.** The Posit R 4.4
  installer route failed (CDN access denied). The CI workflow is staged at
  `computational/ci/acquire-metadata.yml` (commit a0d4fd54ff) but has not been
  relocated to `.github/workflows/` (requires a full-git push) and has never
  run; `acquire_metadata.R` remains unexecuted in any environment.
- Decision required: (a) adopt the executed environment as canonical for
  v1.0, or (b) require a pinned-environment confirmation run before freeze.

### D2. Acceptance of limitation L-1 (no independent parser validation)
- affxparser 1.86.0 crashes natively on the ampliSeqRNA CHP files
  (ParameterMismatchException). Artifacts:
  `computational/metadata/affxparser_error_log_2026-12-03.txt` (ff7512b152);
  correction register entry L-1 (b6b80d3dd4).
- PC-1 (CHP values are log2(RPM+1)) rests on the per-file RPM sum invariant
  (median exactly 1,000,000.0 across 191 files) and Thermo Fisher vendor
  documentation (MAN0017343, MAN0017340). The transformation is not described
  as independently parser-validated anywhere in the package.
- Decision required: accept L-1 into v1.0 as a stated limitation, or specify
  an alternative independent cross-check before freeze.

### D3. Filter governance
- Canonical: R edgeR::filterByExpr on R tximport counts = 16,559 genes.
  The Python filter port on corrected counts keeps 16,918 (a strict superset,
  +359) and is not bit-exact. Artifacts: canonical mouse detectable parts
  (79d30f6a85, 254e3b4928); validation report stage table (b6b80d3dd4).
- Decision required: v1.0 states that all filtering uses the R
  implementation; the Python port is a cross-check only.

### D4. Sensitivity-analysis specifications (proposed for v1.0)
1. **Technical-replicate sensitivity.** Repeat the primary conjunction
   analysis with the DI-3 duplicate-file handling varied (both C11/C31 TR
   files excluded from donor means in the primary; sensitivity: retain one
   designated file per donor). Rationale: per-sample parentage was
   inconclusive; aggregate parentage was sound.
2. **Annotation sensitivity.** Repeat the primary analysis with the Ensembl
   100 GRCm38 annotation in place of GENCODE M25. The Ensembl-100 build
   reproduced the provisional universe exactly; under the canonical sets this
   sensitivity is to be executed, not assumed. The deposited Salmon reference
   remains unidentified (limitation recorded).
3. **PW-02 nested interpretation.** PW-02 is a subset of PW-01; it is
   reported as a nested subset analysis only, with no independent-confirmation
   claim (per SAP v0.5).
4. **PC-1 robustness.** Report the primary result alongside the donor-mean
   matrix built under the archived pre-PC-1 transform flagged as superseded,
   solely as a bounded robustness note (the superseded matrices are retained
   under matrices_superseded_PC1/ with do-not-use marking; this sensitivity
   does not rehabilitate them for any primary use).

### D5. PW-06 disposition
- Canonical recount: 0 shared detectable genes; ineligible under the 10-500
  rule; no substitution (SAP v0.5). Both mouse orthologs (Scx, Bmp4) pass
  the canonical mouse filter; the exclusion is human-side (SCX absent from
  the AmpliSeq panel; BMP4 not human-detectable under the SAP rule).
- Decision required: confirm PW-06 stands as ineligible in v1.0.

## Status

Briefing only. The SAP is not frozen and the computational gate is not
released. Both await final methodological review and explicit authorization.
