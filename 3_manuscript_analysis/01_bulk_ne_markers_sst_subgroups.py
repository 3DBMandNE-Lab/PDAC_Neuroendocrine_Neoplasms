"""Neuroendocrine markers and transcription factors in SST+ and SST- MC tumours (bulk RNA-seq; Fig 1D).

SST+ = MC_3, MC_4, MC_A9 (somatostatinoma); SST- = MC_5, MC_6 (poorly differentiated).
Writes log2 expression per tumour and the DESeq2 statistics of the SST- vs SST+ contrast.
"""
import numpy as np, pandas as pd
import common as C

BLOCKS = [("Lower in SST$^{-}$ tumours", ["Sst", "Chga", "Eno2", "Syp"]),
          ("Similar", ["Insm1"]),
          ("Higher in SST$^{-}$ tumours", ["Neurod1", "Myt1", "Ncam1", "Mki67"])]
GENES = [g for _, gs in BLOCKS for g in gs]
ORDER = C.BULK_GROUP_ORDER
ex = C.bulk_expression()
groups = pd.Series({s: C.bulk_group(s) for s in ex.columns})
sub = C.de("MC_NEC_vs_SST")

rows = [{"gene": g, "group": k, "sample": s, "log2_norm_expr": ex.loc[g, s]}
        for g in GENES for k in ORDER for s in groups.index[groups == k]]
C.table(pd.DataFrame(rows), "Fig1D_NE_markers_values")
st = sub.loc[GENES, ["baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj"]].reset_index()
st["mean_SST+"] = [ex.loc[g, groups.index[groups == "MC_SST"]].mean() for g in GENES]
st["mean_SST-"] = [ex.loc[g, groups.index[groups == "MC_NEC"]].mean() for g in GENES]
C.table(st, "Fig1D_NE_markers_DESeq2_SSTneg_vs_SSTpos")
