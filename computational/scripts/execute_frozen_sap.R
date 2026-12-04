#!/usr/bin/env Rscript
## Beyond Genetics — frozen SAP v1.0 execution (gate released 2026-12-03, commit 21aae6a41125)
## Environment: pinned R 4.4.3 / Bioc 3.20. Any failed stopifnot halts execution (safeguard).
suppressMessages({library(tximport); library(edgeR); library(limma)})
EX <- "/home/hatch/workspace/bg-exec"; VD <- "/home/hatch/workspace/beyond-genetics-data/validation"
MD <- "/home/hatch/workspace/beyond-genetics-data/GSE218012/matrices"
dir.create(file.path(EX, "results"), showWarnings = FALSE)
log <- function(...) cat(..., "\n")

## ---------- PREFLIGHT ----------
stopifnot(as.character(packageVersion("tximport")) == "1.34.0",
          as.character(packageVersion("edgeR")) == "4.4.2",
          as.character(packageVersion("limma")) == "3.62.2")
log("PREFLIGHT versions OK: tximport 1.34.0, edgeR 4.4.2, limma 3.62.2, R", as.character(getRversion()))

donor_groups <- read.delim(file.path(EX, "inputs/donor_groups.tsv"), stringsAsFactors = FALSE)
log2mat <- read.csv(gzfile(file.path(MD, "GSE218012_donor_mean_log2RPMp1.csv.gz")), row.names = 1, check.names = FALSE)
rpmmat  <- read.csv(gzfile(file.path(MD, "GSE218012_donor_mean_RPM.csv.gz")), row.names = 1, check.names = FALSE)
stopifnot(identical(sort(colnames(log2mat)), sort(donor_groups$donor)), ncol(log2mat) == 79)
grp <- factor(donor_groups$group[match(colnames(log2mat), donor_groups$donor)], levels = c("control", "hEDS", "HSD"))
stopifnot(sum(grp == "hEDS") == 19, sum(grp == "HSD") == 20, sum(grp == "control") == 40)
detect <- rowSums(rpmmat >= 1) >= 20
stopifnot(sum(detect) == 12462)
log("PREFLIGHT human alignment OK: 79 donors (19/20/40); detectable genes 12,462")

universe <- read.delim(file.path(VD, "shared_detectable_universe_canonical.tsv"), stringsAsFactors = FALSE)
membership <- read.delim(file.path(VD, "final_pathway_membership.tsv"), stringsAsFactors = FALSE)
stopifnot(nrow(universe) == 9078, !any(duplicated(universe$human_symbol)), !any(duplicated(universe$mouse_ensembl_id)))
pw_ids <- c("PW-01", "PW-02", "PW-03", "PW-04", "PW-05")
expected <- c(192, 51, 84, 18, 264)
ukey <- paste(universe$human_ensembl_id, universe$mouse_ensembl_id)
idx_h <- idx_m <- list()
for (i in seq_along(pw_ids)) {
  m <- membership[membership$pathway_id == pw_ids[i], ]
  m <- m[paste(m$human_ensembl_id, m$mouse_ensembl_id) %in% ukey, ]
  stopifnot(nrow(m) == expected[i])
  idx_h[[pw_ids[i]]] <- match(m$human_symbol, universe$human_symbol)
  idx_m[[pw_ids[i]]] <- match(m$mouse_ensembl_id, universe$mouse_ensembl_id)
}
log("PREFLIGHT pathway membership OK: shared counts 192/51/84/18/264; PW-06 = 0 (ineligible)")

## ---------- HUMAN DE (primary + secondary) ----------
exprs <- as.matrix(log2mat[detect, ])
design_h <- model.matrix(~ grp)
stopifnot(qr(design_h)$rank == 3)
fit_h <- lmFit(exprs, design_h)
cm_h <- makeContrasts(hEDS_vs_control = grphEDS, HSD_vs_control = grpHSD,
                      hEDS_vs_HSD = grphEDS - grpHSD, pooled_vs_control = (grphEDS + grpHSD) / 2,
                      levels = design_h)
fit_h2 <- eBayes(contrasts.fit(fit_h, cm_h), trend = TRUE)
for (cf in colnames(cm_h)) {
  tt <- topTable(fit_h2, coef = cf, number = Inf, sort.by = "none")
  tt <- cbind(gene_symbol = rownames(tt), tt)
  write.table(tt, file.path(EX, "results", paste0("human_DE_", cf, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
}
log("HUMAN DE done: 4 contrasts x 12,462 genes")

## ---------- MOUSE DE ----------
qdir <- "/home/hatch/workspace/bg-ensembl100/quants"
files <- sort(list.files(qdir, pattern = "quant.sf.gz$", full.names = TRUE)); names(files) <- sub("_.*", "", basename(files))
smap <- read.delim("/home/hatch/workspace/bg-ensembl100/GSE272888_sample_stage_map.tsv", stringsAsFactors = FALSE)
smap <- smap[grepl("RNA", smap$assay), ]
stage <- factor(smap$developmental_stage[match(names(files), smap$sample_accession)], levels = c("P0","P7","P14","P21","P28","P35"))
stopifnot(!any(is.na(stage)), length(files) == 43)
t2g <- read.delim(gzfile("/home/hatch/workspace/beyond-genetics-data/GSE272888/tx2gene_gencode_M25.tsv.gz"), stringsAsFactors = FALSE)
txi <- tximport(files, type = "salmon", tx2gene = t2g, countsFromAbundance = "lengthScaledTPM", ignoreTxVersion = TRUE, dropInfReps = TRUE)
design_m <- model.matrix(~ stage)
stopifnot(qr(design_m)$rank == 6)
dge <- DGEList(txi$counts)
keep <- filterByExpr(dge, design = design_m)
stopifnot(sum(keep) == 16559)
dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])
v <- voom(dge, design_m)
fit_m <- lmFit(v, design_m)
cm_m <- makeContrasts(P35_vs_P0 = stageP35, P7_vs_P0 = stageP7, P14_vs_P7 = stageP14 - stageP7,
                      P21_vs_P14 = stageP21 - stageP14, P28_vs_P21 = stageP28 - stageP21, P35_vs_P28 = stageP35 - stageP28,
                      levels = design_m)
fit_m2 <- eBayes(contrasts.fit(fit_m, cm_m), trend = TRUE)
for (cf in colnames(cm_m)) {
  tt <- topTable(fit_m2, coef = cf, number = Inf, sort.by = "none")
  tt <- cbind(gene_id = rownames(tt), tt)
  write.table(tt, file.path(EX, "results", paste0("mouse_DE_", cf, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
}
log("MOUSE DE done: 6 contrasts x 16,559 genes (primary P35_vs_P0)")

## ---------- CAMERA ----------
design_h0 <- model.matrix(~ 0 + grp); colnames(design_h0) <- levels(grp)
exprs_u <- as.matrix(log2mat[universe$human_symbol, ])
rownames(exprs_u) <- universe$human_symbol
cam_h <- list()
for (cf in c("hEDS_vs_control", "HSD_vs_control")) {
  con <- if (cf == "hEDS_vs_control") c(-1, 1, 0) else c(-1, 0, 1)
  names(con) <- levels(grp)
  cam_h[[cf]] <- camera(exprs_u, idx_h, design_h0, contrast = con, inter.gene.cor = NA, sort = FALSE)
  cam_h[[cf]] <- cbind(pathway_id = pw_ids, cam_h[[cf]])
  write.table(cam_h[[cf]], file.path(EX, "results", paste0("human_CAMERA_", cf, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
}
design_m0 <- model.matrix(~ 0 + stage); colnames(design_m0) <- levels(stage)
v_u <- v[universe$mouse_ensembl_id, ]
cam_m <- camera(v_u, idx_m, design_m0, contrast = c(-1, 0, 0, 0, 0, 1), inter.gene.cor = NA, sort = FALSE)
cam_m <- cbind(pathway_id = pw_ids, cam_m)
write.table(cam_m, file.path(EX, "results", "mouse_CAMERA_P35_vs_P0.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log("CAMERA done: human 2 contrasts, mouse P35_vs_P0; inter.gene.cor estimated per set")

## ---------- CONJUNCTION (10 primary tests) ----------
rows <- list()
for (pw in pw_ids) for (cf in c("hEDS_vs_control", "HSD_vs_control")) {
  ph <- cam_h[[cf]]$PValue[cam_h[[cf]]$pathway_id == pw]
  pm <- cam_m$PValue[cam_m$pathway_id == pw]
  rows[[length(rows) + 1]] <- data.frame(pathway_id = pw, human_contrast = cf,
    p_human = ph, direction_human = cam_h[[cf]]$Direction[cam_h[[cf]]$pathway_id == pw],
    p_mouse_P35_vs_P0 = pm, direction_mouse = cam_m$Direction[cam_m$pathway_id == pw],
    p_conjunction = max(ph, pm))
}
conj <- do.call(rbind, rows)
conj$p_BY <- p.adjust(conj$p_conjunction, method = "BY")
conj$p_BH <- p.adjust(conj$p_conjunction, method = "BH")
conj <- conj[order(conj$p_conjunction), ]
write.table(conj, file.path(EX, "results", "conjunction_primary_10.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log("CONJUNCTION done: 10 primary tests, BY primary / BH secondary")

## ---------- SENSITIVITY: 76-donor technical-replicate analyses ----------
smap_h <- read.delim(file.path(EX, "inputs/GSE218012_sample_map.tsv"), stringsAsFactors = FALSE); smap_h$eligible <- as.logical(smap_h$eligible); smap_h$complete <- as.logical(smap_h$complete)
cohort76 <- readLines(file.path(EX, "inputs/sensitivity_cohort_76.tsv"))
samp <- read.csv(gzfile(file.path(MD, "GSE218012_sample_RPM.csv.gz")), row.names = 1, check.names = FALSE)
build_means <- function(donors, kinds) {
  sel <- smap_h$gsm[smap_h$eligible & smap_h$donor %in% donors & smap_h$kind %in% kinds]
  out <- sapply(donors, function(d) {
    g <- smap_h$gsm[smap_h$eligible & smap_h$donor == d & smap_h$kind %in% kinds]
    rowMeans(samp[, g, drop = FALSE])
  })
  log2(out + 1)
}
sens <- list(A_noTechnical = build_means(cohort76, c("primary", "biological")),
             B_allEligible  = build_means(cohort76, c("primary", "biological", "technical")))
g76 <- factor(substr(cohort76, 1, 1), levels = c("C", "P", "H")); g76 <- factor(c(C = "control", P = "hEDS", H = "HSD")[as.character(g76)], levels = c("control", "hEDS", "HSD"))
design_s <- model.matrix(~ g76)
sens_cam <- list()
for (nm in names(sens)) {
  e <- sens[[nm]][rownames(exprs), ]
  f2 <- eBayes(contrasts.fit(lmFit(e, design_s), cm_h[, c("hEDS_vs_control", "HSD_vs_control")]), trend = TRUE)
  for (cf in c("hEDS_vs_control", "HSD_vs_control")) {
    tt <- topTable(f2, coef = cf, number = Inf, sort.by = "none")
    write.table(cbind(gene_symbol = rownames(tt), tt), file.path(EX, "results", paste0("human_DE_sens_", nm, "_", cf, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  }
  eu <- sens[[nm]][universe$human_symbol, ]
  design_s0 <- model.matrix(~ 0 + g76); colnames(design_s0) <- levels(g76)
  for (cf in c("hEDS_vs_control", "HSD_vs_control")) {
    con <- if (cf == "hEDS_vs_control") c(-1, 1, 0) else c(-1, 0, 1); names(con) <- levels(g76)
    cc <- camera(eu, idx_h, design_s0, contrast = con, inter.gene.cor = NA, sort = FALSE)
    sens_cam[[paste(nm, cf)]] <- cbind(pathway_id = pw_ids, cc)
    write.table(sens_cam[[paste(nm, cf)]], file.path(EX, "results", paste0("human_CAMERA_sens_", nm, "_", cf, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  }
}
srows <- list()
for (nm in names(sens)) for (pw in pw_ids) for (cf in c("hEDS_vs_control", "HSD_vs_control")) {
  cc <- sens_cam[[paste(nm, cf)]]
  ph <- cc$PValue[cc$pathway_id == pw]; pm <- cam_m$PValue[cam_m$pathway_id == pw]
  srows[[length(srows) + 1]] <- data.frame(sensitivity = nm, pathway_id = pw, human_contrast = cf,
    p_human_sens = ph, direction_human_sens = cc$Direction[cc$pathway_id == pw], p_conjunction_sens = max(ph, pm))
}
write.table(do.call(rbind, srows), file.path(EX, "results", "conjunction_sensitivity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log("SENSITIVITY done: 76-donor A (no technical) and B (all eligible); DE + CAMERA + conjunction")

## ---------- DESCRIPTIVE: donor influence (no exclusions) ----------
fit0 <- lmFit(exprs_u, design_h)
resid_sd <- fit0$residuals / fit0$sigma
infl <- data.frame(donor = colnames(exprs_u), group = as.character(grp),
                   max_abs_std_resid = apply(abs(resid_sd), 2, max),
                   mean_abs_std_resid = apply(abs(resid_sd), 2, mean))
write.table(infl[order(-infl$max_abs_std_resid), ], file.path(EX, "results", "donor_influence_descriptive.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log("DONOR INFLUENCE (descriptive) done")

sink(file.path(EX, "logs/sessionInfo_execution.txt")); print(sessionInfo()); sink()
log("EXECUTION COMPLETE")
