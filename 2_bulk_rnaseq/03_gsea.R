#!/usr/bin/env Rscript
# fgsea on the DESeq2 Wald statistic, MSigDB mouse Hallmark (MH) and Reactome
# (M2 CP:REACTOME), for the four tested contrasts. Same procedure as scripts/13.
suppressPackageStartupMessages({library(fgsea); library(msigdbr); library(data.table)})
set.seed(1)
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)][1])))
repo <- normalizePath(file.path(here, ".."))
data <- file.path(Sys.getenv("MC_PANNEN_DATA", file.path(dirname(repo), "Zenodo")), "bulk_rnaseq")
tab <- file.path(Sys.getenv("MC_PANNEN_OUT", file.path(repo, "output")), "bulk_rnaseq")
CONTRASTS <- c("KMC_vs_KC", "MC_vs_KC", "MC_vs_KMC", "MC_vs_Islet")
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
all <- list()
for (ct in CONTRASTS) {
  d <- read.delim(file.path(tab, sprintf("de_%s.tsv", ct)))
  d <- d[!is.na(d$wald_stat) & !is.na(d$symbol) & d$symbol != "" & !grepl("^ENSMUSG", d$symbol), ]
  d <- d[order(-abs(d$wald_stat)), ]; d <- d[!duplicated(d$symbol), ]
  rk <- sort(setNames(d$wald_stat, d$symbol), decreasing = TRUE)
  fg <- fgsea(sets, rk, minSize = 10, maxSize = 500, nPermSimple = 10000)
  fg <- fg[order(fg$padj), ]
  fg$leadingEdge <- vapply(fg$leadingEdge, function(x) paste(x, collapse = ";"), "")
  fg$collection <- ifelse(grepl("^HALLMARK_", fg$pathway), "Hallmark", "Reactome")
  fg$contrast <- ct
  fwrite(fg, file.path(tab, sprintf("gsea_%s.tsv", ct)), sep = "\t")
  all[[ct]] <- fg
  cat(sprintf("%-12s %d sets padj<0.05 (%d hallmark)\n", ct, sum(fg$padj < 0.05, na.rm = TRUE),
              sum(fg$padj < 0.05 & fg$collection == "Hallmark", na.rm = TRUE)))
  top <- head(fg[fg$padj < 0.05 & fg$NES > 0 & fg$collection == "Hallmark", ], 5)
  bot <- head(fg[fg$padj < 0.05 & fg$NES < 0 & fg$collection == "Hallmark", ], 5)
  for (i in seq_len(nrow(top))) cat(sprintf("   UP   %+5.2f  %s\n", top$NES[i], top$pathway[i]))
  for (i in seq_len(nrow(bot))) cat(sprintf("   DOWN %+5.2f  %s\n", bot$NES[i], bot$pathway[i]))
}
fwrite(rbindlist(all), file.path(tab, "gsea_all_contrasts.tsv"), sep = "\t")
# provenance for the legends: package versions and set counts before/after fgsea's overlap filter
fwrite(data.table(item = c("msigdbr", "fgsea", "R", "sets_after_size_filter", "sets_tested_per_contrast"),
                  value = c(as.character(packageVersion("msigdbr")), as.character(packageVersion("fgsea")),
                            paste(R.version$major, R.version$minor, sep = "."), length(sets),
                            nrow(all[[1]]))),
       file.path(tab, "gsea_versions.tsv"), sep = "\t")
cat("done\n")
