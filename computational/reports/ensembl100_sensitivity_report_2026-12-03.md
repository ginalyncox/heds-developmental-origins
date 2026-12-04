# Ensembl 100 Annotation Sensitivity — Executed Against Canonical Sets

**Project:** Beyond Genetics (ginalyncox/heds-developmental-origins)
**Stage:** Validation — mapping/universe sensitivity only. No differential expression, no CAMERA, no enrichment was performed.
**Direction:** SAP v1.0 final methodological review, decision D4 — "Execute Ensembl 100 mapping sensitivity against canonical sets."
**Date executed:** 2026-12-03
**Working directory (durable):** `~/workspace/bg-ensembl100/`
**Verdict:** The Ensembl 100 annotation sensitivity **reproduces the canonical shared universe exactly** (9,078 pairs; gained 0, lost 0) and leaves every pathway shared count and every eligibility call unchanged.

## 1. Methods

1. **Quant re-acquisition.** The 43 GSE272888 Salmon `quant.sf.gz` files (GSM8414093–GSM8414135) were re-downloaded from the per-sample GEO supplementary URLs listed in the committed acquisition manifest (`computational/metadata/acquisition_manifest.tsv`, retrieved 2026-12-03). All 43 files' MD5s match the manifest exactly (see `quant_checksums.tsv`).
2. **Sample stages.** Taken from the committed `computational/metadata/GSE272888_sample_stage_map.tsv`: all 43 RNA-seq samples matched, all marked "include"; stage counts P0 = 8, P7 = 7, P14 = 6, P21 = 7, P28 = 7, P35 = 8 (see `sample_table.tsv`).
3. **Ensembl 100 tx2gene.** Built from the Ensembl release-100 GRCm38 GTF (`Mus_musculus.GRCm38.100.gtf.gz`) by `build_tx2gene_ensembl100.py`, mirroring the GENCODE M25 construction: one row per `transcript` feature, columns `transcript_id / gene_id / gene_name`, version suffixes stripped, sorted by transcript ID. Result: 142,699 transcripts → 55,487 genes (M25 tx2gene: 142,604 transcripts).
4. **Mouse detectable set (R governs).** `run_ensembl100_sensitivity.R`: `tximport(files, type = "salmon", tx2gene = <Ensembl 100>, countsFromAbundance = "lengthScaledTPM", ignoreTxVersion = TRUE, dropInfReps = TRUE)`, then `edgeR::filterByExpr(counts, design = model.matrix(~stage))` — the canonical settings, with only the annotation swapped. tximport reported 1,397 quant transcripts absent from the Ensembl 100 tx2gene (dropped, standard behaviour) and returned 34,952 genes × 43 samples.
5. **Universe construction.** Identical to the canonical construction: pairs from the genome-wide unique 1:1 ortholog background (`ortholog_background_1to1.tsv`, 17,146 pairs) whose human gene is in the canonical human detectable set (10,314 genes) and whose mouse gene is in the mouse detectable set under test. Method validation: rebuilding the canonical universe from its parts reproduces the committed `shared_detectable_universe_canonical.tsv` **exactly** (9,078 pairs, set-identical), and recounting pathway membership on it reproduces the stated canonical counts (192/51/84/18/264/0).
6. **Pathway recount.** Project definition: for each pathway, count the pairs listed in `final_pathway_membership.tsv` that belong to the universe under test. PW-06 has no pairs in the membership file, so its count is 0 under both annotations by construction.

## 2. Environment

Executed with the SAP-pinned environment found on this machine: **R 4.4.3, tximport 1.34.0, edgeR 4.4.2, limma 3.62.2** (Bioconductor 3.20 stack; full sessionInfo in `results/sessionInfo_ensembl100.txt`). The task brief referenced an R 4.6.2 install; no such install exists on this machine — the pinned 4.4.3 environment was used instead and is recorded here as the executed environment.

## 3. Results

### 3.1 Mouse detectable genes

| Set | Count |
|---|---|
| Canonical (GENCODE M25 tx2gene) | 16,559 |
| Sensitivity (Ensembl 100 tx2gene) | **16,574** |
| Intersection | 16,559 |
| M25-only | 0 |
| Ensembl-100-only | 15 |

The Ensembl 100 detectable set is a strict superset of the canonical set (+15 genes, +0.09%). All 15 additional genes (incl. Vamp7, Spry3, Tmlhe, the Ccl21a/b/c copies, Il11ra2 copies, and several clone-accession loci) are **absent from the 1:1 ortholog background**, so none can enter the shared universe.

### 3.2 Shared detectable universe

| Universe | Pairs | Δ vs canonical |
|---|---|---|
| Canonical (M25) | 9,078 | — |
| Sensitivity (Ensembl 100) | **9,078** | gained 0, lost 0 — **identical set** |

### 3.3 Pathway shared counts and eligibility (10–500 rule)

| Pathway | Membership pairs | Canonical | Ensembl 100 | Eligible (canonical) | Eligible (Ensembl 100) |
|---|---|---|---|---|---|
| PW-01 | 192 | 192 | 192 | yes | yes |
| PW-02 | 51 | 51 | 51 | yes | yes |
| PW-03 | 84 | 84 | 84 | yes | yes |
| PW-04 | 18 | 18 | 18 | yes | yes |
| PW-05 | 265 | 264 | 264 | yes | yes |
| PW-06 | 0 | 0 | 0 | **no** | **no** |

**Eligibility impact: none.** Every pathway's shared count is identical under the two annotations; PW-06 remains ineligible (0 shared genes, no substitution), consistent with decision D5.

## 4. File manifest (checksums)

| File | Bytes | MD5 | SHA-256 |
|---|---|---|---|
| `Mus_musculus.GRCm38.100.gtf.gz` (Ensembl release-100, via https://ftp.ensembl.org/pub/release-100/gtf/mus_musculus/) | 33,443,321 | 845dcd105141f6135d7ea0008946fe6a | 8321415404aaf788c7da79774488ff227ac006d09a57ce6c616573a510338f64 |
| `tx2gene_ensembl100.tsv.gz` | 1,318,459 | 1235343fe037af5671b302d1d514b7cf | bd58f2510aa220c001ae4246f50e17aa75e042b735896cbfbcca7744908b63f4 |
| `results/mouse_detectable_genes_ensembl100.tsv` (16,574 genes + header) | 314,923 | 4d466c3bfddc3eba48f6a235a9e5b33d | — |
| `results/shared_detectable_universe_ensembl100.tsv` (9,078 pairs + header) | 441,406 | a3f16a9b3415225e423a3ea353a7ada7 | — |
| `results/pathway_counts_comparison.tsv` | 291 | bc4f074c6fd6ca82d875f730b56c3a7c | — |

The 43 re-acquired quant files are listed with bytes, MD5, and SHA-256 in `quant_checksums.tsv`; every MD5 matches the committed acquisition manifest. Scripts: `build_tx2gene_ensembl100.py`, `run_ensembl100_sensitivity.R`, `compare_universes.py`. Machine-readable summary: `results/comparison_summary.json`; pair-level delta (empty — no gains/losses): `results/universe_delta.tsv`. Full tximport count matrix: `results/tximport_counts_ensembl100.csv`.

## 5. Problems encountered

1. **FTP protocol failed** for the Ensembl download (no file produced); the identical file was retrieved over HTTPS from the same Ensembl host and path. No substitute release or mirror was used. Gzip integrity verified (`gzip -t`).
2. **Environment naming:** the brief's stated R 4.6.2 was not present; the SAP-pinned R 4.4.3 / Bioconductor 3.20 environment was used and is documented in §2.
3. **1,397 quant transcripts** have no entry in the Ensembl 100 GTF transcript set and were dropped by tximport before gene summarisation; this is an annotation-content difference, recorded here, and it did not affect any detectable-universe or pathway result.
4. Nothing else. No analysis beyond mapping/universe construction was performed; the computational gate is untouched by this run.
