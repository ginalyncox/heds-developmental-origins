# SAP v1.0 Freeze Readiness — Review of Outstanding Validation Requirements

Prepared 2026-12-03 (Muse), for team review. This memo inventories what the
validation stage resolved, what remains open, and the decisions required to
freeze SAP v1.0. **No analysis is authorized by this memo.** The gate stands:
no differential expression, CAMERA, enrichment, or outcome-dependent pathway
selection until the validation package has been reviewed and SAP v1.0 is
formally frozen, and the gate is explicitly released thereafter.

## Resolved by the validation package (committed 2026-12-03)

- Cohort and data integrity: DI-1 (9 truncated CHP payloads; 79-donor cohort),
  DI-2 (46 vs 43 mouse RNA samples), DI-3 (duplicate TR files) — correction
  register, commits b6b80d3dd4 and predecessors.
- PC-1 CHP transformation: RPM = 2^v - 1, proven by the per-file sum invariant
  and vendor documentation; matrices rebuilt; erratum issued.
- DV-1 tximport discrepancy: resolved at the average-length stage
  (tximport uses rowMeans(length)); Python replication now exact
  (median relative difference 1.3e-15). Canonical R implementation governs.
- Canonical universes: mouse detectable 16,559 (R filterByExpr); shared
  universe 9,078 pairs; pathway counts PW-01 192, PW-02 51, PW-03 84,
  PW-04 18, PW-05 264, PW-06 0. **No eligibility or primary-hypothesis change.**
- Salmon reference: exact reference unidentified but immaterial (sensitivity
  build reproduces the universe exactly); GENCODE M25 retained as primary,
  Ensembl 100 prespecified as sensitivity annotation.

## Open items requiring decision at the SAP v1.0 freeze

1. **Governing software environment.** Validation executed on R 4.6.2 /
   Bioconductor 3.24 (tximport 1.42.0, edgeR 5.0.0). SAP v0.5 pins R 4.4 /
   Bioc 3.20 (tximport 1.34.0, edgeR 4.4.2). The freeze must either (a) adopt
   the executed environment as canonical, or (b) require a pinned-environment
   confirmation run. The staged CI workflow (computational/ci/acquire-metadata.yml)
   still needs relocation to .github/workflows/ via a full-git push and its
   first run; acquire_metadata.R remains unexecuted.
2. **Independent-parser limitation L-1.** affxparser cannot parse the
   ampliSeqRNA CHP files (log committed). The freeze should record acceptance
   of PC-1 resting on the sum invariant + vendor documentation, or specify an
   alternative cross-check.
3. **Filter governance.** The Python filterByExpr port is a 359-gene superset
   of the canonical R result and does not govern; the freeze should state that
   all filtering uses the R implementation.
4. **Sensitivity analyses to prespecify in v1.0:** technical-replicate
   sensitivity (parentage verdict), Ensembl 100 annotation sensitivity,
   PW-02-nested-in-PW-01 interpretation (no independent-confirmation claim).
5. **PW-06.** Ineligible (0 shared genes); no substitution, per SAP v0.5. The
   freeze should confirm this stands under the canonical universe.

## Freeze procedure (proposed)

1. Team reviews the validation package (report + correction register +
   reproducibility manifest, 28 artifacts).
2. Decisions on items 1–5 recorded in SAP v1.0 changelog.
3. SAP v1.0 committed and tagged as frozen.
4. Gate release is a separate, explicit step after the freeze — it is not
   implied by the freeze itself.
