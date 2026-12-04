args <- commandArgs(trailingOnly = TRUE)
suppressMessages({library(tximport); library(edgeR)})
qdir <- "/home/hatch/workspace/bg-ensembl100/quants"
files <- sort(list.files(qdir, pattern = "quant.sf.gz$", full.names = TRUE))
names(files) <- sub("_.*", "", basename(files))
tx2gene <- read.delim(gzfile("/home/hatch/workspace/beyond-genetics-data/GSE272888/tx2gene_gencode_M25.tsv.gz"), stringsAsFactors = FALSE)
txi <- tximport(files, type = "salmon", tx2gene = tx2gene, countsFromAbundance = "lengthScaledTPM", ignoreTxVersion = TRUE, dropInfReps = TRUE)
write.csv(txi$counts, args[1])
smap <- read.delim("/home/hatch/workspace/bg-ensembl100/GSE272888_sample_stage_map.tsv", stringsAsFactors = FALSE)
smap <- smap[grepl("RNA", smap$assay), ]
stage <- smap$developmental_stage[match(names(files), smap$sample_accession)]
stopifnot(!any(is.na(stage)))
design <- model.matrix(~ factor(stage, levels = c("P0","P7","P14","P21","P28","P35")))
keep <- filterByExpr(txi$counts, design = design)
writeLines(sort(rownames(txi$counts)[keep]), args[2])
cat("pinned run:", nrow(txi$counts), "genes; filter kept", sum(keep), "\n")
print(sessionInfo())
