"""Single-nucleus atlas: QC numbers, composition and marker detection (Fig 2D-G).

Cell types are the curated labels of the annotated object (obs.display_type).
One animal per condition; composition is descriptive.
"""
import numpy as np, pandas as pd
import anndata as ad
import scipy.sparse as sp
import common as C

DEPTH = 120
a = ad.read_h5ad(C.SN_H5AD)
obs = a.obs.copy()
obs["display_type"] = obs["display_type"].astype(str)
types = obs["display_type"].values
samples = obs["sample"].astype(str).values
xy = a.obsm["X_umap"]
sym = np.asarray(a.var["gene_symbols"].astype(str)); gidx = {g: i for i, g in enumerate(sym)}

# ---- QC table
qc = obs.groupby("sample", observed=True).agg(
    nuclei=("umis_raw", "size"), low_information=("low_information", "sum"),
    median_umis_raw=("umis_raw", "median"), median_umis_corrected=("umis_corrected", "median"),
    median_genes=("n_genes_by_counts", "median"), median_ambient_fraction=("ambient_fraction", "median"),
    median_pct_mt=("pct_counts_mt", "median")).reindex(C.SN_SAMPLES)
qc["nuclei_informative"] = qc.nuclei - qc.low_information
tot_row = {c: (qc[c].sum() if c in ("nuclei", "low_information", "nuclei_informative") else np.nan) for c in qc.columns}
qc = pd.concat([qc, pd.DataFrame(tot_row, index=["Total"])])
C.table(qc.reset_index().rename(columns={"index": "sample"}), "Fig2_snRNA_QC_summary")

comp = pd.crosstab(obs["sample"], obs["display_type"]).reindex(index=C.SN_SAMPLES, columns=C.TYPE_ORDER).fillna(0)
pct = comp.div(comp.sum(1), axis=0) * 100
C.table(pct.round(2).reset_index(), "Fig2_snRNA_composition_percent")
C.table(comp.reset_index(), "Fig2_snRNA_composition_counts")

# ---- marker dot plot data (depth-matched)
MARK = [("Acinar", ["Cpa1", "Ctrb1", "Rbpjl"]), ("Reg$^{+}$", ["Reg3b", "Reg2"]),
        ("Endocrine / islet", ["Sst", "Ppy", "Rfx6", "Pax6", "Isl1", "Chgb"]), ("β cell", ["Ins2", "Iapp"]),
        ("Cell cycle", ["Top2a", "Mki67"]), ("Myc / nucleolar", ["Myc", "Nop56", "Ddx21", "Gnl3", "Ncl"]),
        ("Histone / IEG", ["Hist1h1e", "H2afx", "Jun", "Jund", "Ier2"]),
        ("Adipocyte", ["Adipoq", "Plin1", "Cfd"])]
genes = [g for _, gs in MARK for g in gs]
ROWS = ["Acinar", "Acinar, Reg+ (regenerative)", "Endocrine-like (Sst/Ppy)", "Beta cell", "Proliferating (G2/M)",
        "Proliferating (S-phase, Myc/Jun-high)", "Adipocyte"]
X = C.downsample_rows(sp.csr_matrix(a.layers["counts"]).astype(np.int64), DEPTH, np.random.default_rng(5))
gi = [gidx[g] for g in genes]
dpct = np.vstack([(X[types == t][:, gi] > 0).mean(0).A1 * 100 for t in ROWS])
dmean = np.vstack([np.log1p(X[types == t][:, gi].toarray() / DEPTH * 1e4).mean(0) for t in ROWS])
C.table(pd.DataFrame(dpct, index=ROWS, columns=genes).round(2).reset_index().rename(columns={"index": "cell_type"}),
        "Fig2_snRNA_marker_pct_detected")

# ---- per-nucleus embedding and labels; mean expression behind the marker table
C.table(pd.DataFrame(dmean, index=ROWS, columns=genes).round(4).reset_index().rename(columns={"index": "cell_type"}),
        "Fig2_snRNA_marker_mean_lognorm")
emb = pd.DataFrame({"nucleus": a.obs_names, "UMAP1": xy[:, 0].round(4), "UMAP2": xy[:, 1].round(4), "sample": samples,
                    "stage": [C.SN_STAGE[s] for s in samples], "cell_type": types})
emb.to_csv(C.TABLES / "Fig2_snRNA_umap_per_nucleus.tsv.gz", sep="\t", index=False)
print(qc.round(2).to_string())
