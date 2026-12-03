# Run from repository root: Rscript computational/scripts/acquire_metadata.R
# Acquires GEO SOFT metadata and supplementary files for GSE218012 and GSE272888.
#
# Route (revised 2026-12-03): SOFT full text + supplementary files.
# The series-matrix route is NOT used: neither series deposits a series matrix
# file (the GEO matrix/ directories for both accessions are empty), so
# getGEO(..., GSEMatrix=TRUE) returns no expression data for these datasets.
# Metadata are parsed from the SOFT records; processed files are downloaded
# from the GEO FTP supplementary paths recorded in those records.
#
# Requires GEOquery and Biobase from Bioconductor. digest is used for SHA-256
# when available; otherwise SHA-256 is recorded as NA and MD5 still is.
# Not yet executed in a tested R environment. Metadata and files only:
# this script performs no statistical analysis.

stopifnot(requireNamespace("GEOquery", quietly = TRUE),
          requireNamespace("Biobase", quietly = TRUE))

out_meta <- "computational/metadata"
out_data <- "data"
dir.create(out_meta, recursive = TRUE, showWarnings = FALSE)
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)

accessions <- c("GSE218012", "GSE272888")
soft_url <- function(acc)
  sprintf("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=%s&targ=all&form=text&view=full", acc)
https <- function(u) sub("^ftp://", "https://", u)

sha256 <- function(path) {
  if (requireNamespace("digest", quietly = TRUE))
    digest::digest(file = path, algo = "sha256")
  else NA_character_
}

provenance <- list()
record <- function(acc, gsm, path, url) {
  provenance[[length(provenance) + 1]] <<- data.frame(
    accession = acc, sample_accession = gsm, file = basename(path),
    source_url = url, bytes = unname(file.info(path)$size),
    md5 = unname(tools::md5sum(path)), sha256 = sha256(path),
    retrieved = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), stringsAsFactors = FALSE)
}

for (acc in accessions) {
  ## 1. SOFT full text (series + all samples) -------------------------------
  soft_path <- file.path(out_data, acc, paste0(acc, "_SOFT.txt"))
  dir.create(dirname(soft_path), recursive = TRUE, showWarnings = FALSE)
  download.file(soft_url(acc), soft_path, mode = "wb", quiet = TRUE)
  record(acc, "", soft_path, soft_url(acc))

  gse <- GEOquery::getGEO(filename = soft_path, GSEMatrix = FALSE, getGPL = FALSE)
  samples <- GEOquery::GSMList(gse)
  stopifnot(length(samples) > 0)

  meta <- do.call(rbind, lapply(samples, function(g) {
    m <- GEOquery::Meta(g)
    ch <- if (length(m$characteristics_ch1)) paste(m$characteristics_ch1, collapse = "; ") else ""
    data.frame(
      accession = acc,
      sample_accession = m$geo_accession,
      title = if (length(m$title)) m$title else "",
      library_strategy = if (length(m$library_strategy)) m$library_strategy else "",
      characteristics = ch,
      supplementary_file = if (length(m$supplementary_file_1)) m$supplementary_file_1 else "",
      stringsAsFactors = FALSE)
  }))
  stopifnot(!anyDuplicated(meta$sample_accession))
  dest <- file.path(out_meta, paste0(acc, "_samples_soft.tsv"))
  write.table(meta, dest, sep = "\t", quote = TRUE, row.names = FALSE, na = "")

  ## 2. Supplementary files ---------------------------------------------------
  # Series-level processed files (human dataset: panel annotation CSV and the
  # RAW.tar of per-sample CHP files; mouse series archive is recorded in the
  # verification report and intentionally not re-downloaded here).
  if (identical(acc, "GSE218012")) {
    series_files <- c(
      "GSE218012_hg19_AmpliSeq_Transcriptome_21K_v1.transcript.csv.gz",
      "filelist.txt")
    for (f in series_files) {
      u <- sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE218nnn/GSE218012/suppl/%s", f)
      p <- file.path(out_data, acc, "suppl", f)
      dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
      download.file(u, p, mode = "wb", quiet = TRUE)
      record(acc, "", p, u)
    }
  }
  # Per-sample supplementary files (mouse dataset: Salmon quant.sf for RNA-seq,
  # MACS2 peak BED files for ATAC-seq, one genomic DNA control file).
  for (i in seq_len(nrow(meta))) {
    u <- https(meta$supplementary_file[i])
    if (!nzchar(u)) next
    p <- file.path(out_data, acc, "suppl", basename(u))
    dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
    if (!file.exists(p)) download.file(u, p, mode = "wb", quiet = TRUE)
    record(acc, meta$sample_accession[i], p, u)
  }
}

prov <- do.call(rbind, provenance)
write.table(prov, file.path(out_meta, "acquisition_manifest.tsv"),
            sep = "\t", quote = TRUE, row.names = FALSE, na = "")
capture.output(sessionInfo(), file = file.path(out_meta, "session-info.txt"))
message("SOFT metadata and supplementary files acquired with provenance. ",
        "Donor, stage and replicate mappings must be reviewed against the ",
        "verification report before any analysis. No analysis performed.")
