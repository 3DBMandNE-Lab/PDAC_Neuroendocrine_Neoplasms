#!/usr/bin/env Rscript
# DESeq2 on the 23-sample release. One model, design ~ group, group in
# {KC, KMC, MC, MC_HET, Control}. Contrasts are tested only where both arms
# have at least four animals; MC_HET (n = 2) contributes to dispersion
# estimation but is not contrasted. Sex is inferred, not supplied, so it is not
# a covariate; sex-linked genes are flagged downstream instead.
suppressPackageStartupMessages({library(DESeq2)})
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)][1])))
repo <- normalizePath(file.path(here, ".."))
data <- file.path(Sys.getenv("MC_PANNEN_DATA", file.path(dirname(repo), "Zenodo")), "bulk_rnaseq")
tab <- file.path(Sys.getenv("MC_PANNEN_OUT", file.path(repo, "output")), "bulk_rnaseq")

raw <- read.delim(file.path(data, "raw_counts.tsv"),
                  check.names = FALSE)
rownames(raw) <- raw$Row.names; raw$Row.names <- NULL
qc <- read.delim(file.path(tab, "sample_qc.tsv"), row.names = 1, check.names = FALSE)
stopifnot(all(qc$raw_id %in% colnames(raw)))
counts <- as.matrix(raw[, qc$raw_id]); colnames(counts) <- rownames(qc)
meta <- data.frame(row.names = rownames(qc),
                   group = factor(qc$group, levels = c("KC", "KMC", "MC", "MC_HET", "Control")))
ann <- read.delim(file.path(data, "reference", "gene_annotation.tsv"), row.names = 1)
sym <- function(ids) { s <- ann[ids, "symbol"]; ifelse(is.na(s) | s == "", ids, s) }

MIN_SAMPLES_EXPRESSED <- 4   # same filter as cohort.py MIN_SAMPLES_EXPRESSED
keep <- rowSums(edgeR::cpm(counts) > 1) >= MIN_SAMPLES_EXPRESSED
counts <- counts[keep, ]
cat("genes tested:", nrow(counts), " samples:", ncol(counts), "\n")
write.table(data.frame(item = c("design", "groups", "covariates", "missing_metadata", "note"),
                       value = c("~ group", paste(levels(meta$group), collapse = ","), "none supplied",
                                 "batch,sex,RIN,library_prep,strandedness,age",
                                 "MC_HET (n=2) in the model, not contrasted; sex inferred from Xist/Y, flagged not modelled")),
            file.path(tab, "de_design_audit.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

dds <- DESeqDataSetFromMatrix(round(counts), meta, ~ group)
dds <- DESeq(dds, quiet = TRUE)
sf <- sizeFactors(dds)
write.table(data.frame(sample = names(sf), size_factor = sf), file.path(tab, "deseq_size_factors.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
disp <- as.data.frame(mcols(dds)[, c("baseMean", "dispGeneEst", "dispFit", "dispersion")])
disp$gene_id <- rownames(dds)
write.table(disp, file.path(tab, "deseq_dispersion.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
nc <- counts(dds, normalized = TRUE)
write.table(data.frame(gene_id = rownames(nc), symbol = sym(rownames(nc)), nc, check.names = FALSE),
            file.path(tab, "deseq_normalized_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
vsd <- vst(dds, blind = TRUE)
write.table(data.frame(gene_id = rownames(vsd), symbol = sym(rownames(vsd)), assay(vsd), check.names = FALSE),
            file.path(tab, "vst_matrix.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

contrasts <- list(KMC_vs_KC = c("group", "KMC", "KC"),
                  MC_vs_KC = c("group", "MC", "KC"),
                  MC_vs_KMC = c("group", "MC", "KMC"),
                  MC_vs_Islet = c("group", "MC", "Control"))
summ <- data.frame()
for (nm in names(contrasts)) {
  r <- results(dds, contrast = contrasts[[nm]], alpha = 0.05)
  s <- lfcShrink(dds, contrast = contrasts[[nm]], res = r, type = "ashr", quiet = TRUE)
  d <- as.data.frame(s)
  d$log2FoldChange_raw <- r[rownames(d), "log2FoldChange"]
  d$wald_stat <- r[rownames(d), "stat"]
  d$gene_id <- rownames(d); d$symbol <- sym(rownames(d))
  d <- d[order(d$padj, -abs(d$log2FoldChange)), c("gene_id", "symbol", "baseMean", "log2FoldChange",
                                                   "log2FoldChange_raw", "lfcSE", "wald_stat", "pvalue", "padj")]
  write.table(d, file.path(tab, sprintf("de_%s.tsv", nm)), sep = "\t", quote = FALSE, row.names = FALSE)
  sig <- subset(d, !is.na(padj) & padj < 0.05)
  up <- subset(sig, log2FoldChange > 1); dn <- subset(sig, log2FoldChange < -1)
  n1 <- sum(meta$group == contrasts[[nm]][2]); n2 <- sum(meta$group == contrasts[[nm]][3])
  summ <- rbind(summ, data.frame(contrast = nm, n_numerator = n1, n_denominator = n2, n_tested = nrow(d),
                                 n_padj05 = nrow(sig), n_up_lfc1 = nrow(up), n_down_lfc1 = nrow(dn),
                                 top_up = paste(head(up$symbol[order(-up$log2FoldChange)], 12), collapse = ", "),
                                 top_down = paste(head(dn$symbol[order(dn$log2FoldChange)], 12), collapse = ", ")))
  cat(sprintf("%-12s %d vs %d: %d padj<0.05, %d up / %d down at |shrunk LFC|>1\n", nm, n1, n2, nrow(sig), nrow(up), nrow(dn)))
}
write.table(summ, file.path(tab, "de_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("done\n")
