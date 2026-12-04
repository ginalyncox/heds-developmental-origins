suppressMessages(library(limma))
EX <- "/home/hatch/workspace/bg-exec"; VD <- "/home/hatch/workspace/beyond-genetics-data/validation"
MD <- "/home/hatch/workspace/beyond-genetics-data/GSE218012/matrices"
donor_groups <- read.delim(file.path(EX, "inputs/donor_groups.tsv"), stringsAsFactors = FALSE)
log2mat <- read.csv(gzfile(file.path(MD, "GSE218012_donor_mean_log2RPMp1.csv.gz")), row.names = 1, check.names = FALSE)
universe <- read.delim(file.path(VD, "shared_detectable_universe_canonical.tsv"), stringsAsFactors = FALSE)
grp <- factor(donor_groups$group[match(colnames(log2mat), donor_groups$donor)], levels = c("control", "hEDS", "HSD"))
design_h <- model.matrix(~ grp)
exprs_u <- as.matrix(log2mat[universe$human_symbol, ])
fit0 <- lmFit(exprs_u, design_h)
fitted <- fit0$coefficients %*% t(design_h)
resid_sd <- (exprs_u - fitted) / fit0$sigma
infl <- data.frame(donor = colnames(exprs_u), group = as.character(grp),
                   max_abs_std_resid = apply(abs(resid_sd), 2, max),
                   mean_abs_std_resid = apply(abs(resid_sd), 2, mean))
write.table(infl[order(-infl$max_abs_std_resid), ], file.path(EX, "results/donor_influence_descriptive.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("influence table written;", nrow(infl), "donors; max overall:", max(infl$max_abs_std_resid), "\n")
