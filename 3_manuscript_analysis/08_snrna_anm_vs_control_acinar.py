"""ANM nuclei vs control acinar nuclei: expression ranking, DE and GSEA (Fig 5E).

Groups (states from 04_snrna_anm_ambient_test.py, tables/Fig2_ANM_per_nucleus.tsv.gz):
  ANM      acinar-cluster nuclei carrying an NE programme above the ambient null, MC samples
           (preneoplastic MC6A5 23 and MC7A5 II 3, tumour MC6A2 2; the 2 control ANM nuclei are excluded)
  Control  NE- acinar nuclei of the wild-type control
  1. Ranking: genes ordered by pseudobulk CPM in ANM nuclei, with % detection and whether the
     detection exceeds what ambient RNA alone would give at each nucleus's depth.
  2. DE: pseudobulk log2FC plus a depth-matched (120 UMIs) Wilcoxon test per nucleus. With 28 nuclei
     from 3 animals (23 from one) against 1 control animal, P values describe nuclei, not animals.
  3. GSEA (gseapy prerank on the pseudobulk log2FC, Hallmark + Reactome Notch/Wnt).
"""
import json
import numpy as np, pandas as pd
import anndata as ad
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import binomtest
from statsmodels.stats.multitest import multipletests
import gseapy as gp
import common as C

DEPTH = 120
a = ad.read_h5ad(C.SN_H5AD)
st = pd.read_csv(C.TABLES / "Fig2_ANM_per_nucleus.tsv.gz", sep="\t", index_col=0).reindex(a.obs_names)
sym = np.asarray(a.var["gene_symbols"].astype(str))
samples = a.obs["sample"].astype(str).values
anm = (st.state.values == "ANM") & (samples != "Control_CB1_F6")
ctl = (st.state.values == "Acinar") & (samples == "Control_CB1_F6")
X = sp.csr_matrix(a.layers["counts"]).astype(np.int64)
per_sample = pd.Series(samples[anm]).map(C.SN_NAME).value_counts()
print("ANM nuclei per sample:", per_sample.to_dict(), "| control acinar:", int(ctl.sum()))

# ---- pseudobulk
ca, cb = np.asarray(X[anm].sum(0)).ravel(), np.asarray(X[ctl].sum(0)).ravel()
cpm_a, cpm_b = ca / ca.sum() * 1e6, cb / cb.sum() * 1e6
res = pd.DataFrame({"gene": sym, "counts_ANM": ca, "counts_control": cb, "cpm_ANM": cpm_a, "cpm_control": cpm_b,
                    "log2FC": np.log2((cpm_a + 10) / (cpm_b + 10))})

# ---- detection and ambient expectation in ANM nuclei (per-nucleus depth, sample's own soup)
Xa = X[anm]; depth_a = np.asarray(Xa.sum(1)).ravel()
res["pct_ANM"] = (Xa > 0).mean(0).A1 * 100
res["pct_control"] = (X[ctl] > 0).mean(0).A1 * 100
soups = {s: C.soup_vector(s, sym) for s in C.SN_SAMPLES}
exp_det = np.zeros(len(sym))
for i, s in enumerate(samples[anm]):
    exp_det += 1 - (1 - soups[s]) ** depth_a[i]
exp_det /= anm.sum()
res["pct_ANM_expected_ambient"] = exp_det * 100
k = (Xa > 0).sum(0).A1
res["p_ANM_above_ambient"] = [binomtest(int(kk), int(anm.sum()), min(max(p, 1e-9), 1 - 1e-9), alternative="greater").pvalue
                              if kk > 0 else 1.0 for kk, p in zip(k, exp_det)]
res["ANM_above_ambient"] = res.p_ANM_above_ambient < 0.05

# ---- depth-matched Wilcoxon
sub = ad.AnnData(C.downsample_rows(X[anm | ctl], DEPTH, np.random.default_rng(11)).astype(np.float32))
sub.var_names = pd.Index(sym).astype(str); sub.var_names_make_unique()
sub.obs["grp"] = pd.Categorical(np.where(anm[anm | ctl], "ANM", "Control"))
sc.pp.normalize_total(sub, target_sum=1e4); sc.pp.log1p(sub)
sc.tl.rank_genes_groups(sub, "grp", groups=["ANM"], reference="Control", method="wilcoxon")
w = sc.get.rank_genes_groups_df(sub, "ANM").set_index("names")
res.index = sub.var_names
res["wilcoxon_p"] = w.reindex(res.index)["pvals"].values
keep = (np.maximum(res.counts_ANM, res.counts_control) >= 10) & ~res.gene.str.startswith("mt-")
res = res[keep].copy()
res["wilcoxon_q"] = multipletests(res.wilcoxon_p.fillna(1), method="fdr_bh")[1]
res["rank_in_ANM"] = res.cpm_ANM.rank(ascending=False, method="first").astype(int)
res = res.sort_values("rank_in_ANM")
C.table(res.round(5), "ANM_vs_control_acinar_all_genes")
# genes that define the ANM state (NE programme of 04_snrna_anm_ambient_test.py) are higher by construction
gq = pd.read_csv(C.TABLES / "Fig2_ANM_gene_vs_soup.tsv", sep="\t").set_index("gene")
NE_ALL = ["Chga", "Chgb", "Scg2", "Scg3", "Scg5", "Pcsk1n", "Pcsk2", "Syp", "Snap25", "Resp18", "Celf3",
          "Abcc8", "Insm1", "Neurod1", "Nkx2-2", "Isl1", "Rfx6", "Pax6"]
NE_DEF = {g for g in NE_ALL if gq.loc[g, "NE_over_soup"] > 1}
res["in_ANM_definition"] = res.gene.isin(NE_DEF)
# higher in ANM: nucleus-level detection above ambient, >= 15% of ANM nuclei, pseudobulk log2FC > 1
# (the 120-UMI Wilcoxon is reported but is underpowered for 28 nuclei)
up = res[(res.log2FC > 1) & res.ANM_above_ambient & (res.pct_ANM >= 15) & (res.pct_ANM > 2 * res.pct_control)
         ].sort_values("log2FC", ascending=False)
dn = res[(res.wilcoxon_q < 0.05) & (res.log2FC < -1)].sort_values("log2FC")
C.table(up.round(5), "ANM_vs_control_acinar_up"); C.table(dn.round(5), "ANM_vs_control_acinar_down")
print(f"genes tested {len(res):,}; higher in ANM (log2FC>1, above ambient, >=15%) {len(up)}; down {len(dn)}")
print(up.head(30)[["in_ANM_definition", "log2FC", "pct_ANM", "pct_control", "pct_ANM_expected_ambient", "wilcoxon_q"]].round(3).to_string())
print(dn.head(20)[["log2FC", "pct_ANM", "pct_control", "wilcoxon_q"]].round(3).to_string())
print(res.head(30)[["gene", "cpm_ANM", "cpm_control", "pct_ANM", "pct_ANM_expected_ambient", "ANM_above_ambient"]].round(2).to_string())

# ---- GSEA on the pseudobulk ranking
hall = json.load(open(C.GENESETS / "hallmark_mouse_2024.1.json"))
reac = json.load(open(C.GENESETS / "reactome_mouse_2024.1.json"))
sets = dict(hall)
for n in ["REACTOME_SIGNALING_BY_NOTCH", "REACTOME_WNT_LIGAND_BIOGENESIS_AND_TRAFFICKING"]:
    sets[n] = reac[n]
sets = {n: (v["geneSymbols"] if isinstance(v, dict) else v) for n, v in sets.items()}
rnk = res.drop_duplicates("gene").set_index("gene")["log2FC"].sort_values(ascending=False)
g = gp.prerank(rnk=rnk, gene_sets=sets, min_size=10, max_size=500, permutation_num=1000, seed=0, threads=8,
               outdir=None, verbose=False).res2d
g.insert(0, "comparison", "ANM nuclei (MC) vs control acinar")
C.table(g, "ANM_vs_control_acinar_GSEA")
print(g[["Term", "NES", "NOM p-val", "FDR q-val"]].head(15).to_string())
