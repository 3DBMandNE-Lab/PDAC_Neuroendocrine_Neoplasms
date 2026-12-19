# GSEA of a published neuroendocrine signature on the bulk DESeq2 contrasts (Sup Fig 5A).
#
# Gene list: the 25 NE / 25 non-NE signature of Zhang et al., Transl Lung Cancer Res 2018 (PMID 29535914),
# mapped to mouse symbols. Contrasts: MC vs islet preparations, MC vs KMC, MC vs KC.
# Ranking: DESeq2 Wald statistic from bulk_rnaseq/results/de_<contrast>.tsv. fgsea, 1e5 permutations.
suppressPackageStartupMessages({library(fgsea); library(data.table)})
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
repo <- dirname(here)
data <- Sys.getenv("MC_PANNEN_DATA", file.path(dirname(repo), "Zenodo"))
r2 <- file.path(data, "bulk_rnaseq", "results")
out <- file.path(Sys.getenv("MC_PANNEN_OUT", file.path(repo, "output")), "manuscript_analysis")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

NE <- c("BEX1","ASCL1","INSM1","CHGA","TAGLN3","KIF5C","CRMP1","SCG3","SYT4","RTN1","MYT1","SYP",
        "KIF1A","TMSB15A","SYN1","SYT11","RUNDC3A","TFF3","CHGB","FAM57B","SH3GL2","BSN","SEZ6",
        "TMSB15B","CELF3")
NON <- c("RAB27B","TGFBR2","SLC16A5","S100A10","ITGB4","YAP1","LGALS3","EPHA2","S100A16","PLAU",
         "ABCC3","ARHGDIB","CYR61","PTGES","CCND1","IFITM2","IFITM3","AHNAK","CAV2","TACSTD2",
         "TGFBI","EMP1","CAV1","MYOF","CAPG")
alias <- c(CYR61 = "Ccn1", FAM57B = "Tlcd3b")
to_mouse <- function(h) ifelse(h %in% names(alias), alias[h],
                               paste0(substr(h, 1, 1), tolower(substring(h, 2))))
sets <- list(NE_signature_up = unname(to_mouse(NE)), NonNE_signature = unname(to_mouse(NON)))

contrasts <- c("MC_vs_Islet", "MC_vs_KMC", "MC_vs_KC")
set.seed(42)
res <- rbindlist(lapply(contrasts, function(cn) {
  d <- fread(file.path(r2, paste0("de_", cn, ".tsv")))
  d <- d[!is.na(symbol) & !is.na(wald_stat)][order(-abs(wald_stat))][!duplicated(symbol)]
  st <- setNames(d$wald_stat, d$symbol)
  r <- fgsea(sets, st, minSize = 5, maxSize = 500, nPermSimple = 1e5)
  r[, contrast := cn]
  r[, n_genes_in_set_total := lengths(sets)[pathway]]
  r[, leadingEdge := sapply(leadingEdge, paste, collapse = ";")]
  # running-ES curve for the figure
  curves <- rbindlist(lapply(names(sets), function(p) {
    pts <- plotEnrichmentData(sets[[p]], st)$curve
    data.table(pathway = p, contrast = cn, rank = pts$rank, ES = pts$ES)
  }))
  fwrite(curves, file.path(out, paste0("NE_signature_curve_", cn, ".tsv")), sep = "\t")
  r
}))
fwrite(res, file.path(out, "NE_signature_gsea.tsv"), sep = "\t")
print(res[, .(contrast, pathway, size, NES, pval, padj)])
writeLines(c(paste("fgsea", packageVersion("fgsea")), R.version.string),
           file.path(out, "NE_signature_gsea_versions.txt"))
