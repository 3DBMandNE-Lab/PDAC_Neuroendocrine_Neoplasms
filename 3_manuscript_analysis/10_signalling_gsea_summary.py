"""Lineage signalling gene sets (Notch, Wnt, androgen response, Hedgehog, TGF-beta) in bulk tumours and acinar nuclei.

Bulk: fgsea results of MC vs KC, MC vs KMC and MC vs islet preparations (2_bulk_rnaseq/03_gsea.R).
Single nuclei: acinar nuclei of preneoplastic and tumour pancreas, and ANM nuclei, each against control acinar
nuclei (09_snrna_acinar_stage_gsea.py, 08_snrna_anm_vs_control_acinar.py).
"""
import numpy as np, pandas as pd
import common as C

BULK = ["MC_vs_KC", "MC_vs_KMC", "MC_vs_Islet"]
SETS = {"HALLMARK_NOTCH_SIGNALING": "Notch", "REACTOME_SIGNALING_BY_NOTCH": "Notch (Reactome)",
        "HALLMARK_WNT_BETA_CATENIN_SIGNALING": "Wnt/β-catenin",
        "REACTOME_WNT_LIGAND_BIOGENESIS_AND_TRAFFICKING": "Wnt ligand biogenesis",
        "HALLMARK_ANDROGEN_RESPONSE": "Androgen response",
        "HALLMARK_HEDGEHOG_SIGNALING": "Hedgehog", "HALLMARK_TGF_BETA_SIGNALING": "TGF-β"}
SN_COMP = {"Acinar nuclei: preneoplastic (MC7A5 II + MC6A5) vs control": f"{C.STAGE_PRE.capitalize()} vs control",
           "Acinar nuclei: tumour (MC6A2) vs control": f"{C.STAGE_TUM.capitalize()} vs control",
           "ANM nuclei (MC) vs control acinar": "ANM vs control acinar"}

g_all = pd.read_csv(C.R2 / "gsea_all_contrasts.tsv", sep="\t")
gs = g_all[g_all.pathway.isin(SETS) & g_all.contrast.isin(BULK)]
C.table(gs[["contrast", "pathway", "NES", "pval", "padj", "size", "leadingEdge"]], "Fig6_signalling_GSEA")
sn = pd.concat([pd.read_csv(C.TABLES / "Acinar_stage_vs_control_GSEA.tsv", sep="\t"),    # 09_snrna_acinar_stage_gsea.py
                pd.read_csv(C.TABLES / "ANM_vs_control_acinar_GSEA.tsv", sep="\t")])    # 08_snrna_anm_vs_control_acinar.py
snt = sn[sn.comparison.isin(SN_COMP) & sn.Term.isin(SETS)][["comparison", "Term", "NES", "NOM p-val", "FDR q-val", "Lead_genes"]]
C.table(snt, "Fig6_snRNA_acinar_signalling_GSEA")
