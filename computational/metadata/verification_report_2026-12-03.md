# Verification report — GEO acquisition, Beyond Genetics
Date: 2026-12-03 (America/Chicago). Verifier: Muse, independently of the
original retrieval attempts. Scope: GSE218012 (human) and GSE272888 (mouse).
No differential expression or pathway analysis was performed.

## Method
Both series were retrieved in full through NCBI's programmatic route
(GEO `acc.cgi` SOFT full text: series + all sample records) and the GEO FTP
supplementary tree. No browser session was used; the browser verification
challenge reported earlier does not apply to this route, and neither
accession failed to retrieve. Sample-level fields below come from the SOFT
records themselves; checksums were computed on the downloaded files
(see `acquisition_manifest.tsv`).

## GSE218012 — human hEDS/HSD dermal fibroblast RNA-seq
- **Counts reconciled.** 200 sample records; **80 independent donors**:
  20 hEDS (P1–P20), 20 HSD (H1–H20), 40 controls (C1–C40). Matches the
  dataset manifest and the series design statement.
- **Replicate structure (from sample titles).** Every donor has a primary
  sample and a biological replicate (160 samples). 40 donors — 20 controls,
  10 hEDS, 10 HSD — additionally have a technical replicate (40 samples).
  The independent unit is the donor (n = 80), never the sample (n = 200).
  Full mapping: `GSE218012_sample_donor_map.tsv` (200 rows).
- **Platform.** Ion Torrent S5 (GPL23934), Ion AmpliSeq Transcriptome 21K
  targeted amplicon panel, hg19. This is an amplicon panel assay, not
  conventional whole-transcriptome RNA-seq library preparation.
- **Supplementary CSV inspected (item 4).** 
  `GSE218012_hg19_AmpliSeq_Transcriptome_21K_v1.transcript.csv.gz` contains
  **transcript annotations only — no expression values and no sample
  columns.** 20,812 data rows × 18 annotation columns (transcript_cluster_id,
  probeset_id, genomic coordinates, gene_assignment, mrna_assignment, GO
  terms, pathway, protein domains, category).
- **Expression values and units (item 5).** Expression lives in the 200
  per-sample CHP files inside `GSE218012_RAW.tar` (26,060,800 bytes; one CHP
  per sample, named by GSM and donor/replicate suffix). A CHP file was
  extracted and inspected directly: header records the Thermo Fisher
  `ampliSeqRNA` quantification analysis v5.12.0.1 with **RPM-normalized**
  values (fields include RPM and log2 scaled-RPM). Units are therefore
  **normalized RPM, not raw counts**; count-based differential expression
  models (e.g., DESeq2 on raw counts) are not applicable to these values.
- **Identifiers and annotation (item 5).** CHP rows are keyed by gene symbol.
  The supplementary CSV is the panel annotation (hg19 AmpliSeq Transcriptome
  21K v1): its `mrna_assignment`/`gene_assignment` fields map each transcript
  cluster to RefSeq accessions (NM_/NR_). The GPL23934 platform record is the
  second annotation source. No other annotation file is deposited.
- **No series matrix file exists** for this series (GEO matrix/ directory is
  empty) — the reason the acquisition script no longer uses the matrix route.

## GSE272888 — mouse postnatal tendon RNA-seq and ATAC-seq
- **Counts established** (manifest previously had NA): **54 samples —
  43 RNA-seq + 11 ATAC-seq.** RNA-seq: tendon at P0/P7/P14/P21/P28/P35 with
  8/7/6/7/7/8 biological replicates. ATAC-seq: 2 replicates at each of
  P0/P7/P14/P28/P35 (**no P21 ATAC-seq**) plus 1 naked genomic DNA control
  (tail tissue). Full mapping: `GSE272888_sample_stage_map.tsv` (54 rows).
- **Processed formats.** RNA-seq: per-sample Salmon `quant.sf.gz`
  (columns Name/Length/EffectiveLength/TPM/NumReads; Ensembl transcript IDs,
  ENSMUST). ATAC-seq: per-sample MACS2 narrowPeak-style BED files. All 54
  per-sample files were downloaded and checksummed
  (`acquisition_manifest.tsv`); the 43 RNA-seq files are indexed for
  tximport in `tximport_files_GSE272888.tsv` with stage/replicate sample
  names. The series-level `GSE272888_RAW.tar` (86,517,760 bytes) is recorded
  in the manifest but was not downloaded; no series matrix file exists.
- **Pooling, independence, genotype — checked against the publication**
  (item 6; Dingwall et al., PLoS Genet 21(11): e1011902, 2025):
  - RNA-seq biological replicates are **tendon RNA from independent mice**
    (Methods, verbatim: "biological replicates (i.e., tendon RNA from
    independent mice)"). Pooling is **within** one animal (its fore- and
    hindlimb tendons combined), never across animals — the Limitations
    section states the assays were deliberately run on samples originating
    from a single animal because pooling individuals obscures biological
    variation. Replicates are therefore independent animals.
  - ATAC-seq was performed on FACS-sorted Scx-lineage cells, 5,000 cells per
    replicate, n = 2 per time point (matches GEO). The GEO genomic DNA
    control corresponds to the paper's parallel naked-DNA tagmentation
    controls (50 ng).
  - **Genotype:** the time-course animals are the **Scx-Cre;Rosa-Ai9
    (TdTomato) reporter line** (Methods: the RNA-seq libraries and ATAC
    sorting used Scx-Cre;TdTm mice). There is **no experimental or knockout
    genotype in GSE272888** — the paper's Yap conditional-knockout
    experiments are not part of this GEO series — and no genotype variable
    exists in the GEO metadata. "Wild-type" is accurate only in the limited
    sense of "no gene disrupted"; the line is a Cre/reporter transgenic,
    not plain C57BL/6J (C57Bl/6J appears only in the GEO title of the gDNA
    control sample).
  - **Discrepancy flagged:** the paper reports 46 RNA-seq samples passing
    QC (7–9 per time point); GEO deposits 43 (P14 has 6). The deposited set
    is the analyzable one; the 3-sample difference is unexplained by the
    records and is recorded here rather than resolved by assumption.
  - Sex was balanced across experiments per the paper but is **not recorded
    per sample** in GEO, so it cannot be modelled from the metadata. Batch:
    single library-preparation batch; three sequencing pools of 16 (pool
    assignments not deposited; the paper reports pool did not drive
    clustering).

## Files committed with this report
- `computational/scripts/acquire_metadata.R` — rewritten for the SOFT +
  supplementary-file route (no series matrix), with provenance recording.
- `computational/metadata/GSE218012_sample_donor_map.tsv`
- `computational/metadata/GSE272888_sample_stage_map.tsv`
- `computational/metadata/tximport_files_GSE272888.tsv`
- `computational/metadata/acquisition_manifest.tsv` — source URLs, byte
  sizes, MD5 and SHA-256 checksums, retrieval date (2026-12-03) for every
  acquired file. Downloaded data files themselves are not committed to git.

## Gate status
Metadata acquisition and verification are complete for both datasets.
Per the Statistical Analysis Plan, no differential expression or pathway
enrichment has been run. Remaining known limitations before analysis:
human expression values are RPM (not counts) from a targeted amplicon panel;
mouse RNA-seq deposited n (43) differs from the paper's analysis n (46);
mouse sex and sequencing-pool assignments are unavailable per sample.
