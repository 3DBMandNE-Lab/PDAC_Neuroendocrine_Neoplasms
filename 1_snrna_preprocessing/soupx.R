#!/usr/bin/env Rscript
# Ambient RNA correction with SoupX. usage: Rscript soupx.R <starsolo_root> <sample> <out_dir> [rho]
# Soup profile = STARsolo raw barcodes with <= 50 UMIs. Clusters from a quick Seurat run on the cells.
# rho: optional fixed contamination fraction; if absent, SoupX autoEstCont is used.
suppressPackageStartupMessages({library(Matrix); library(SoupX); library(Seurat); library(DropletUtils)})
args <- commandArgs(trailingOnly = TRUE)
root <- args[1]; s <- args[2]; out <- args[3]; rho_fixed <- if (length(args) >= 4) as.numeric(args[4]) else NA
dir.create(out, showWarnings = FALSE, recursive = TRUE)

read_mtx <- function(d) {
  m <- readMM(file.path(d, "matrix.mtx"))
  f <- read.delim(file.path(d, "features.tsv"), header = FALSE)
  b <- readLines(file.path(d, "barcodes.tsv"))
  rownames(m) <- make.unique(f$V2); colnames(m) <- b
  as(m, "CsparseMatrix")
}
tod  <- read_mtx(file.path(root, s, "Solo.out/Gene/raw"))
toc  <- read_mtx(file.path(root, s, "Solo.out/Gene/filtered"))
feat <- read.delim(file.path(root, s, "Solo.out/Gene/filtered/features.tsv"), header = FALSE)

# quick clustering for SoupX
set.seed(1)
so <- CreateSeuratObject(toc, min.cells = 0, min.features = 0)
so <- NormalizeData(so, verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE) |>
  ScaleData(verbose = FALSE) |> RunPCA(npcs = 30, verbose = FALSE) |>
  FindNeighbors(dims = 1:20, verbose = FALSE) |> FindClusters(resolution = 0.8, verbose = FALSE)
cl <- setNames(as.character(Idents(so)), colnames(so))

sc <- SoupChannel(tod, toc, calcSoupProfile = FALSE)
sc <- estimateSoup(sc, soupRange = c(0, 50))
sc <- setClusters(sc, cl)
if (is.na(rho_fixed)) {
  sc <- tryCatch(autoEstCont(sc, doPlot = FALSE, forceAccept = TRUE),
                 error = function(e) { cat(s, ": autoEstCont failed:", conditionMessage(e), "\n"); setContaminationFraction(sc, 0.2) })
} else {
  sc <- setContaminationFraction(sc, rho_fixed, forceAccept = TRUE)
}
rho <- unique(sc$metaData$rho)[1]
cat(s, ": rho =", round(rho, 3), "\n")
adj <- adjustCounts(sc, roundToInt = TRUE, verbose = 0)
cat(s, ": median UMIs before", median(colSums(toc)), " after", median(colSums(adj)), "\n")

write10xCounts(file.path(out, "soupx_mtx"), adj, gene.id = feat$V1, gene.symbol = rownames(adj),
               barcodes = colnames(adj), version = "3", overwrite = TRUE)
soup <- sc$soupProfile; soup$gene <- rownames(soup)
write.csv(soup[order(-soup$est), c("gene", "est", "counts")], file.path(out, "soup_profile.csv"), row.names = FALSE)
write.csv(data.frame(barcode = colnames(toc), seurat_cluster = cl[colnames(toc)], rho = rho),
          file.path(out, "soupx_cells.csv"), row.names = FALSE)
