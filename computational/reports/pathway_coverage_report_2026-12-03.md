# Pathway membership and orthology mapping — coverage report, 2026-12-03

Scope: database acquisition, identifier mapping and outcome-independent
coverage assessment for the six primary pathways. **No differential
expression and no pathway enrichment were run.** Eligibility window:
10-500 eligible genes per pathway and universe; ineligible pathways are
reported as-is and were not substituted.

## Versions and sources

| Resource | Version | Source |
|---|---|---|
| Reactome | **version 98** (GMT file dated 2026-10-19) | reactome.org/download/current/ReactomePathways.gmt.zip |
| Gene Ontology | ontology release **2026-07-26** (go-basic.obo, data-version releases/2026-07-26) | current.geneontology.org/ontology/go-basic.obo |
| GO annotations | GOA human GAF 2.2, generated **2026-05-21** | current.geneontology.org/annotations/goa_human.gaf.gz |
| Orthology | **Ensembl Compara release 116** (BioMart, jun2026 archive; Ensembl REST /info/data confirms release 116) | ensembl.org/biomart, hsapiens_gene_ensembl |
| Human universe | AmpliSeq Transcriptome 21K panel, 20,812 gene symbols (GSE218012) | QC stage matrices |
| Mouse universe | GENCODE M25 genes with >= 1 quantified transcript, 55,401 genes | tx2gene from QC stage |

Checksums (MD5/SHA-256), byte sizes and retrieval date (2026-12-03) for
every downloaded file are in `pathway_source_manifest.tsv`.

## Methods in brief

- Reactome membership is taken from Reactome's own distributed gene
  sets (one row per pathway, HGNC symbols, sub-pathway genes rolled up).
- PW-06 membership = human genes annotated in GOA (NOT qualifiers
  excluded) to GO:0035989 or any descendant term under the standard
  **is_a / part_of** propagation rule. The descendant set has 4 terms:
  GO:0035989 tendon development, GO:0035992 tendon formation,
  GO:0035990 tendon cell differentiation, GO:0002932 tendon sheath
  development (`go_0035989_descendant_terms.tsv`).
- Orthology is restricted to Ensembl Compara **ortholog_one2one** pairs.
- Mouse reconciliation is by Ensembl gene ID against the GENCODE M25
  quantified gene set (symbol fallback available; never needed).

## Membership counts before and after mapping

| Pathway | Source genes | Eligible human (panel) | Eligible mouse (M25) | Verdict |
|---|---|---|---|---|
| PW-01 R-HSA-1474244 Extracellular matrix organization | 321 | 309 | 276 | eligible / eligible |
| PW-02 R-HSA-1474290 Collagen formation | 90 | 82 | 78 | eligible / eligible |
| PW-03 R-HSA-170834 Signaling by TGF-beta Receptor Complex | 94 | 93 | 91 | eligible / eligible |
| PW-04 R-HSA-2028269 Signaling by Hippo | 20 | 20 | 18 | eligible / eligible |
| PW-05 R-HSA-449147 Signaling by Interleukins | 451 | 430 | 385 | eligible / eligible |
| PW-06 GO:0035989 tendon development | 2 | 1 | 2 | **INELIGIBLE / INELIGIBLE** |

## PW-06 is ineligible — reported, not substituted

Human GO annotation for tendon development is genuinely sparse: 6 GOA
annotations across the 4-term descendant set, covering 2 genes (BMP4,
SCX). SCX is not on the AmpliSeq panel, leaving 1 human-eligible gene;
both genes have 1:1 mouse orthologs in M25, leaving 2 mouse-eligible
genes. Both counts are far below the minimum of 10.

Robustness check: QuickGO's broader descendant usage (which also
follows `regulates` links, e.g. GO:2001051 positive regulation of
tendon cell differentiation, and aggregates annotation sources beyond
the GOA file — it adds COMP, annotated to GO:0035989 outside GOA, plus
GDF7 and NR5A2) yields 5 distinct human genes in total. PW-06 is
ineligible under either definition.

## Loss accounting (per pathway, from `pathway_membership.tsv`)

| Pathway | Not on panel | Ambiguous symbol | Unmapped symbol | No mouse ortholog | Non-1:1 orthology | Ortholog absent from M25 |
|---|---|---|---|---|---|---|
| PW-01 | 12 | 22 | 0 | 16 | 7 | 0 |
| PW-02 | 8 | 4 | 0 | 8 | 0 | 0 |
| PW-03 | 1 | 1 | 0 | 0 | 2 | 0 |
| PW-04 | 0 | 2 | 0 | 0 | 0 | 0 |
| PW-05 | 21 | 35 | 3 | 15 | 13 | 0 |
| PW-06 | 1 | 0 | 0 | 0 | 0 | 0 |

Notes on the loss categories:

- **Ambiguous symbols (60 unique):** symbols mapping to more than one
  Ensembl gene in Compara release 116 (e.g. ACTG1, CCL3, CCL4, CCL5).
  They are excluded from orthology rather than guessed; each is flagged
  per gene in the membership table. They remain human-panel-eligible
  where the panel carries them — the ambiguity affects only the mouse
  mapping.
- **Unmapped symbols (3):** CCL3L1 (no Ensembl gene under that symbol
  in release 116) and two artefact tokens, "8" and "N", which appear
  literally as gene entries in Reactome v98's GMT row for
  R-HSA-449147. They are source-file artefacts, recorded here rather
  than silently dropped.
- **Not on panel:** includes biologically real absences worth knowing
  for PW-02 — COL26A1, COLGALT1, COLGALT2, P3H1, P3H2, P3H3, CTSL, CTSV
  are collagen-pathway genes the AmpliSeq 21K panel does not measure.
- **Mouse side is clean:** every one-to-one ortholog (850 genes across
  the six pathways) was found in the GENCODE M25 quantified gene set by
  Ensembl ID; zero required the symbol fallback and zero were absent.

## Pathway overlap (Jaccard similarity)

Computed on three set definitions (full matrices in
`pathway_jaccard.tsv`). The structure is stable across definitions:

- PW-01 / PW-02 overlap most (J = 0.28 on source sets, 0.27 panel,
  0.28 mouse) — expected, since Collagen formation is a child of
  Extracellular matrix organization; in fact **all 90 of PW-02's source
  genes are contained in PW-01** (strict subset; the Jaccard value
  reflects the size difference, 90 vs 321).
- All other pairs are near-disjoint (J <= 0.055): PW-01/PW-03 0.048,
  PW-03/PW-05 0.026, PW-01/PW-05 0.028, PW-04 against everything
  <= 0.009.
- PW-06 overlaps nothing materially (J <= 0.004; it shares BMP4 with
  PW-01 only).

## Deliverables

- `computational/scripts/build_pathway_mappings.py` — the build script.
- `computational/pathways/pathway_membership.tsv` — one row per source
  gene (978 rows) with Ensembl IDs, panel membership, orthology type,
  mouse mapping basis and both eligibility flags (pathway names and
  sources are keyed by pathway_id in `pathway_counts.tsv`).
- `computational/pathways/pathway_counts.tsv` — counts and verdicts.
- `computational/pathways/pathway_jaccard.tsv` — overlap matrices.
- `computational/pathways/go_0035989_descendant_terms.tsv`.
- `computational/pathways/pathway_source_manifest.tsv` — versions,
  URLs, checksums.

## Gate

This stage ends at versioned membership and mapping resources plus
coverage assessment. Differential expression and pathway enrichment
remain gated until the revised Statistical Analysis Plan is finalised.
