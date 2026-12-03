# Run from repository root: Rscript computational/scripts/acquire_metadata.R
# Requires GEOquery and Biobase from Bioconductor. Not yet executed.
stopifnot(requireNamespace("GEOquery", quietly=TRUE), requireNamespace("Biobase", quietly=TRUE))
out <- "computational/metadata"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
for (acc in c("GSE218012", "GSE272888")) {
  sets <- GEOquery::getGEO(acc, GSEMatrix=TRUE, getGPL=FALSE)
  stopifnot(length(sets)>0)
  for (i in seq_along(sets)) {
    p <- Biobase::pData(sets[[i]])
    stopifnot(nrow(p)>0, !anyDuplicated(rownames(p)))
    p <- cbind(sample_accession=rownames(p), p)
    dest <- file.path(out, paste0(acc,"_platform",i,".tsv"))
    write.table(p, dest, sep="\t", quote=TRUE, row.names=FALSE, na="")
    write.table(data.frame(file=basename(dest), md5=unname(tools::md5sum(dest)), retrieved_utc=format(Sys.time(),tz="UTC",usetz=TRUE)), paste0(dest,".provenance.tsv"), sep="\t", row.names=FALSE)
  }
}
capture.output(sessionInfo(), file=file.path(out,"session-info.txt"))
message("Metadata exported. Manual donor, assay and stage verification required before analysis.")
