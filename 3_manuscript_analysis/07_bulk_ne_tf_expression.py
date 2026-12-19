"""Neuroendocrine and ductal transcription factors in bulk tumours (Fig 6A).

log2 expression per tumour and DESeq2 statistics of MC against KC, KMC and islet preparations.
"""
import numpy as np, pandas as pd
import common as C

NE_TF = ["Insm1", "Neurod1", "Ascl1", "Isl1", "Pax6", "Myt1", "Rfx3", "Rfx6", "Nkx2-2", "Hhex"]
DUCT_TF = ["Sox9", "Klf5", "Elf3", "Gata6", "Hnf1b", "Onecut1"]
ex = C.bulk_expression()
ABSENT = [g for g in NE_TF + DUCT_TF if g not in ex.index]     # removed by the CPM>1-in-4 filter
NE_TF = [g for g in NE_TF if g in ex.index]; DUCT_TF = [g for g in DUCT_TF if g in ex.index]
GENES = NE_TF + DUCT_TF
grp = pd.Series({s: C.bulk_group(s) for s in ex.columns})
samples = [s for s in C.SAMPLE_ORDER if s in ex.columns]
Z = ex.loc[GENES, samples]
Z = Z.sub(Z.mean(1), axis=0).div(Z.std(1), axis=0)

rows = []
for cn in ["MC_vs_KC", "MC_vs_KMC", "MC_vs_Islet", "MC_NEC_vs_SST"]:
    d = C.de(cn)
    for g in GENES:
        rows.append({"gene": g, "class": "NE TF" if g in NE_TF else "Ductal TF", "contrast": cn,
                     "log2FC": d.loc[g, "log2FoldChange"], "padj": d.loc[g, "padj"], "baseMean": d.loc[g, "baseMean"]})
st = pd.DataFrame(rows)
C.table(st, "Fig5_TF_DESeq2")
C.table(ex.loc[GENES, samples].round(3).reset_index().rename(columns={"index": "gene"}), "Fig5_TF_log2_expression")
