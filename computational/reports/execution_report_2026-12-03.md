# Computational execution report — frozen SAP v1.0

Executed 2026-12-03 by Muse under the author's explicit gate release
(freeze commit 750fe62bb0c0; gate release commit 21aae6a41125).
Environment: pinned R 4.4.3 / Bioconductor 3.20 (tximport 1.34.0,
edgeR 4.4.2, limma 3.62.2), verified by preflight assertion.
Results archive: `computational/results/2026-12-03/` (full tables, including
all nonsignificant findings; reproducibility manifest with MD5/SHA-256 for
inputs, outputs, scripts and logs). Gene-level tables are split into headed
part files (connector size limit); concatenate the parts in order, dropping
repeated header lines, to reconstruct each table.

## Preflight safeguards — all passed
Pinned package versions; human input checksums and alignment (79 donors,
19 hEDS / 20 HSD / 40 controls; detection rule reproduces 12,462 genes);
mouse alignment (43 samples, stage map); design ranks (human 3, mouse 6);
pathway membership against the canonical universe (192 / 51 / 84 / 18 / 264;
PW-06 = 0, ineligible). No safeguard failed; the frozen protocol was not
modified; no unplanned analyses were introduced. (Comparator gene sets named
generically in the SAP sensitivity paragraph were never frozen with
identifiers, so none were tested.)

## Primary result — the ten conjunction tests are all null
CAMERA per species on the frozen shared universe (9,078 pairs), set-specific
inter-gene correlation estimated, two-sided; conjunction p = max(p_human,
p_mouse); BY primary, BH secondary.

| Pathway | Contrast | p human | p mouse | p conj | BY | BH |
|---|---|---|---|---|---|---|
| PW-05 | HSD vs control | 0.498 | 0.152 | 0.498 | 1.000 | 0.969 |
| PW-04 | hEDS vs control | 0.277 | 0.508 | 0.508 | 1.000 | 0.969 |
| PW-05 | hEDS vs control | 0.531 | 0.152 | 0.531 | 1.000 | 0.969 |
| PW-03 | hEDS vs control | 0.712 | 0.665 | 0.712 | 1.000 | 0.969 |
| PW-02 | hEDS vs control | 0.141 | 0.857 | 0.857 | 1.000 | 0.969 |
| PW-02 | HSD vs control | 0.159 | 0.857 | 0.857 | 1.000 | 0.969 |
| PW-01 | hEDS vs control | 0.558 | 0.863 | 0.863 | 1.000 | 0.969 |
| PW-01 | HSD vs control | 0.410 | 0.863 | 0.863 | 1.000 | 0.969 |
| PW-03 | HSD vs control | 0.947 | 0.665 | 0.947 | 1.000 | 0.969 |
| PW-04 | HSD vs control | 0.969 | 0.508 | 0.969 | 1.000 | 0.969 |

No pathway shows joint enrichment in either species pair. Within species,
no CAMERA test approaches significance either (human FDR >= 0.69 in both
contrasts; mouse FDR >= 0.76). Directions, reported separately as specified:
human sets trend Up in 9 of 10 contrast-pathway combinations; mouse sets
trend Down in 4 of 5 (PW-05 Up). Opposite direction is not concordance, and
no direction-concordance claim is made.

## Gene-level differential expression (BH FDR within contrast)
- Human hEDS vs control: 1,256 of 12,462 genes at FDR < 0.05.
- Human HSD vs control: 4,256 of 12,462.
- Human hEDS vs HSD (secondary): 706. Pooled cases vs control (secondary): 4,076.
- Mouse P35 vs P0 (primary): 7,613 of 16,559.
- Mouse adjacent (secondary): P7 vs P0 2,688; P14 vs P7 1,419; P21 vs P14 161;
  P28 vs P21 35; P35 vs P28 2.
Full per-gene tables (logFC, AveExpr, t, p, BH FDR) are archived for every
contrast, significant and not.

## Sensitivity analyses (prespecified)
- Technical-replicate cohort (76 donors; P5, P7, H12 excluded): variant A
  (primary + biological files only) and variant B (all eligible files).
  All 20 sensitivity conjunctions remain null (range 0.499–0.986); several
  are mouse-bound, i.e. identical to the primary because the mouse p-value
  is the maximum. The primary conclusion is insensitive to the replicate
  aggregation choice.
- Donor influence (descriptive, no exclusions): largest donor maximum
  |standardized residual| across universe genes is 6.70 (donor C23,
  control); no donor is an extreme outlier (table archived).
- Superseded pre-PC-1 matrices (diagnostic, count level only, no tests):
  the same detection rule on the superseded scale yields 14,359 genes
  versus the correct 12,462 — recorded solely as documentation of the
  processing correction's materiality.

## Limitations carried into the record
L-1 stands (no independent parser validation of the CHP transformation;
conditional acceptance recorded at freeze review). No covariates were
available for either dataset (human age/sex/batch and mouse sex/pool are
not in the deposited metadata); primary models are unadjusted, as the SAP
specifies in that circumstance. DI-2 stands (43 deposited vs 46 published
mouse RNA samples). The exact Salmon reference remains unidentified;
the annotation sensitivity (Ensembl 100 vs GENCODE M25) left every
universe-level quantity unchanged. Gene-level signal in both datasets is
substantial; the frozen pathway-level hypothesis — joint cross-species
enrichment of the five prespecified sets — is not supported by these data.

## Execution integrity notes
Two implementation bugs in post-primary code halted early runs (a type
coercion in the sensitivity sample map; a limma object component in the
descriptive influence block). Both were fixed without touching any
prespecified quantity; the full script was rerun cleanly and all archived
primary outputs come from that rerun. The complete log, including the
halts, is archived with a post-log explanation.
