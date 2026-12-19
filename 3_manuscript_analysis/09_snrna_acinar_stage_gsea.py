"""Acinar nuclei by histological stage vs control acinar nuclei: pseudobulk DE and GSEA (Fig 5E).

Stages (common.SN_STAGE):
  preneoplastic  MC7A5 II + MC6A5
  tumour         MC6A2
Method:
  - acinar nuclei = curated cell types "Acinar", "Acinar (low-depth)", "Acinar, Reg+ (regenerative)";
  - pseudobulk log2 fold change on summed SoupX-corrected counts, log2((CPM_a + 10) / (CPM_b + 10));
  - genes with >= 15 summed counts in either group, mitochondrial genes removed;
  - depth-matched Wilcoxon (120 UMIs per nucleus) reported per gene;
  - gseapy prerank on the log2FC ranking, 1,000 permutations, seed 0.
Gene sets: Hallmark plus the two Reactome Notch / Wnt sets of Fig 5E (as in 08_snrna_anm_vs_control_acinar.py).
One animal per condition: P values describe nuclei, not animals.
"""
import json
import numpy as np, pandas as pd
import anndata as ad
import scanpy as sc
import scipy.sparse as sp
import gseapy as gp
import common as C

DEPTH = 120
a = ad.read_h5ad(C.SN_H5AD)
sym = pd.Index(np.asarray(a.var["gene_symbols"].astype(str)))
samples = a.obs["sample"].astype(str).values
ctype = a.obs["cell_type"].astype(str).values
X = sp.csr_matrix(a.layers["counts"]).astype(np.int64)
is_acinar = a.obs["cell_type"].astype(str).str.startswith("Acinar").values
ctl = is_acinar & (samples == "Control_CB1_F6")

hall = json.load(open(C.GENESETS / "hallmark_mouse_2024.1.json"))
reac = json.load(open(C.GENESETS / "reactome_mouse_2024.1.json"))
sets = dict(hall)
for n in ["REACTOME_SIGNALING_BY_NOTCH", "REACTOME_WNT_LIGAND_BIOGENESIS_AND_TRAFFICKING"]:
    sets[n] = reac[n]
sets = {n: (v["geneSymbols"] if isinstance(v, dict) else v) for n, v in sets.items()}


def compare(mask_a, mask_b, title):
    ca, cb = np.asarray(X[mask_a].sum(0)).ravel(), np.asarray(X[mask_b].sum(0)).ravel()
    cpm_a, cpm_b = ca / max(ca.sum(), 1) * 1e6, cb / max(cb.sum(), 1) * 1e6
    de = pd.DataFrame({"gene": sym, "counts_a": ca, "counts_b": cb, "cpm_a": cpm_a, "cpm_b": cpm_b,
                       "log2FC": np.log2((cpm_a + 10) / (cpm_b + 10))})
    both = mask_a | mask_b
    sub = ad.AnnData(X[both].astype(np.float32)); sub.var_names = sym.astype(str); sub.var_names_make_unique()
    de.index = sub.var_names
    sc.pp.downsample_counts(sub, counts_per_cell=DEPTH, random_state=0)
    sc.pp.normalize_total(sub, target_sum=None); sc.pp.log1p(sub)
    sub.obs["grp"] = pd.Categorical(np.where(mask_a[both], "A", "B"))
    sc.tl.rank_genes_groups(sub, "grp", groups=["A"], reference="B", method="wilcoxon")
    w = sc.get.rank_genes_groups_df(sub, "A").set_index("names").reindex(de.index)
    de["wilcoxon_score"], de["wilcoxon_p"], de["wilcoxon_q"] = w.scores.values, w.pvals.values, w.pvals_adj.values
    de = de[(np.maximum(de.counts_a, de.counts_b) >= 15) & ~de.gene.str.startswith("mt-")].copy()
    de["n_nuclei_a"], de["n_nuclei_b"], de["comparison"] = int(mask_a.sum()), int(mask_b.sum()), title
    rnk = de.drop_duplicates("gene").set_index("gene")["log2FC"].sort_values(ascending=False)
    g = gp.prerank(rnk=rnk, gene_sets=sets, min_size=10, max_size=500, permutation_num=1000, seed=0, threads=8,
                   outdir=None, verbose=False).res2d
    g.insert(0, "comparison", title)
    return de.sort_values("log2FC", ascending=False), g


if __name__ == "__main__":
    name = lambda ss: " + ".join(C.SN_NAME[s] for s in ss)
    COMP = [("Acinar_preneoplastic_vs_control", f"Acinar nuclei: preneoplastic ({name(C.SN_PRE)}) vs control", C.SN_PRE),
            ("Acinar_tumour_vs_control", f"Acinar nuclei: tumour ({name(C.SN_TUM)}) vs control", C.SN_TUM)]
    gs = []
    for tag, title, ss in COMP:
        m = is_acinar & np.isin(samples, ss)
        de, g = compare(m, ctl, title)
        C.table(de.round(5), f"DE_{tag}")
        gs.append(g)
        print(f"\n{title}: {int(m.sum()):,} vs {int(ctl.sum()):,} nuclei, {len(de):,} genes")
        print(g[["Term", "NES", "NOM p-val", "FDR q-val"]].head(12).to_string(index=False))
    C.table(pd.concat(gs), "Acinar_stage_vs_control_GSEA")
