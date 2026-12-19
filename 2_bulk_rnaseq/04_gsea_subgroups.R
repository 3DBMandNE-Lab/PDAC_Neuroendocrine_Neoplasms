#!/usr/bin/env Rscript
# Within-MC contrast: MC_5/MC_6 (SST-, poorly differentiated) vs MC_3/MC_4/MC_A9 (SST+). 2 vs 3, so descriptive.
# DESeq2 on the MC samples, then fgsea with the same sets and ranking as 03_gsea.R
# (mouse MH + M2 CP:REACTOME, sizes 10-500, Wald statistic).
suppressPackageStartupMessages({library(DESeq2); library(fgsea); library(msigdbr); library(data.table)})
set.seed(1)
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)][1])))
repo <- normalizePath(file.path(here, ".."))
data <- file.path(Sys.getenv("MC_PANNEN_DATA", file.path(dirname(repo), "Zenodo")), "bulk_rnaseq")
tab <- file.path(Sys.getenv("MC_PANNEN_OUT", file.path(repo, "output")), "bulk_rnaseq")
sym_of <- function(ids, ann) { s <- ann[ids, "symbol"]; ifelse(is.na(s) | s == "", ids, s) }

ann <- read.delim(file.path(data, "reference", "gene_annotation.tsv"), row.names = 1)
raw <- read.delim(file.path(data, "raw_counts.tsv"),
                  check.names = FALSE)
rownames(raw) <- raw$Row.names; raw$Row.names <- NULL
qc <- read.delim(file.path(tab, "sample_qc.tsv"), row.names = 1, check.names = FALSE)
counts_all <- as.matrix(raw[, qc$raw_id]); colnames(counts_all) <- rownames(qc)
cpm <- function(m) t(t(m) / colSums(m)) * 1e6

# msigdbr downloads its gene-set data once (Zenodo, MD5-checked) into the user
# cache; offline by default, so stop rather than download if that cache is absent
if (Sys.getenv("IIT_PDAC_ONLINE", "0") != "1" &&
    !length(list.files(tools::R_user_dir("msigdbr", "cache"), pattern = "summary\\.rds$")))
  stop("msigdbr gene-set cache missing and the pipeline is offline by default; set IIT_PDAC_ONLINE=1 to download it once")
H  <- msigdbr(species = "Mus musculus", db_species = "MM", collection = "MH")
CP <- msigdbr(species = "Mus musculus", db_species = "MM", collection = "M2", subcollection = "CP:REACTOME")
sets <- c(split(H$gene_symbol, H$gs_name), split(CP$gene_symbol, CP$gs_name))
sets <- sets[lengths(sets) >= 10 & lengths(sets) <= 500]
cat("gene sets:", length(sets), " (hallmark", length(unique(H$gs_name)), ")\n")

run_fgsea <- function(rk, label) {
  fg <- fgsea(sets, rk, minSize = 10, maxSize = 500, nPermSimple = 10000)
  fg <- fg[order(fg$padj), ]
  fg$leadingEdge <- vapply(fg$leadingEdge, function(x) paste(x, collapse = ";"), "")
  fg$collection <- ifelse(grepl("^HALLMARK_", fg$pathway), "Hallmark", "Reactome")
  fg$contrast <- label
  fg
}

# ---------------------------------------------------------------- (A) within MC
# histological subgroups, defined once in cohort.py (MC_SUBGROUP) and exported
# to sample_qc.tsv by 01_deconvolve.py
SST <- rownames(qc)[qc$mc_subgroup %in% "SST"]; NEC <- rownames(qc)[qc$mc_subgroup %in% "NEC"]
sub <- counts_all[, c(SST, NEC)]
MIN_WITHIN_MC <- 2   # CPM > 1 in >= 2 of the 5 MC tumours: the smaller subgroup
sub <- sub[rowSums(cpm(sub) > 1) >= MIN_WITHIN_MC, ]
meta <- data.frame(row.names = c(SST, NEC),
                   subgroup = factor(c(rep("SST", length(SST)), rep("NEC", length(NEC))),
                                     levels = c("SST", "NEC")))
dds <- DESeqDataSetFromMatrix(round(sub), meta, ~ subgroup)
dds <- DESeq(dds, quiet = TRUE)
r <- results(dds, contrast = c("subgroup", "NEC", "SST"), alpha = 0.05)
d <- as.data.frame(r); d$gene_id <- rownames(d); d$symbol <- sym_of(rownames(d), ann)
d <- d[order(d$pvalue), c("gene_id", "symbol", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
names(d)[names(d) == "stat"] <- "wald_stat"
write.table(d, file.path(tab, "de_MC_NEC_vs_SST.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("(A) within MC, NEC(2) vs SST(3): %d genes tested, %d padj<0.05\n",
            nrow(d), sum(d$padj < 0.05, na.rm = TRUE)))

mk_rank <- function(d) {
  x <- d[!is.na(d$wald_stat) & !is.na(d$symbol) & d$symbol != "" & !grepl("^ENSMUSG", d$symbol), ]
  x <- x[order(-abs(x$wald_stat)), ]; x <- x[!duplicated(x$symbol), ]
  sort(setNames(x$wald_stat, x$symbol), decreasing = TRUE)
}
fgA <- run_fgsea(mk_rank(d), "MC_NEC_vs_SST")
fwrite(fgA, file.path(tab, "gsea_MC_NEC_vs_SST.tsv"), sep = "\t")
cat(sprintf("    %d sets padj<0.05\n", sum(fgA$padj < 0.05, na.rm = TRUE)))
