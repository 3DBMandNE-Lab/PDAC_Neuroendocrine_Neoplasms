"""Build the annotated single-nucleus object from SoupX-corrected counts (10x Flex, four samples).

Stages (each writes a checkpoint in --outdir):
  build     SoupX-corrected counts -> QC -> variable genes (ambient-dominated genes excluded) -> scVI
            (no batch covariate: sample = condition) -> kNN graph, UMAP, Leiden
  annotate  marker-set scores per nucleus, cluster labels with curated overrides
  finalise  display cell types and compartments -> snRNA_annotated.h5ad

The library of sample MC6A5 is named "MC_tumour_MC6A5"; "condition" follows the library names given at
sequencing, is used only while building and is replaced by the histological stage (STAGE) in the final object.
"""
import argparse
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

warnings.filterwarnings("ignore")
sc.settings.verbosity = 0

CONDITION = {"Control_CB1_F6": "Control", "MC_MC6A2": "MC", "MC_MC7A5_II": "MC", "MC_tumour_MC6A5": "MC tumour"}
STAGE = {"Control_CB1_F6": "wild type", "MC_MC7A5_II": "preneoplastic", "MC_tumour_MC6A5": "preneoplastic", "MC_MC6A2": "tumour"}

# ----------------------------------------------------------------------------- marker sets (mouse pancreas)
MARKERS = {
    "Acinar": ["Cpa1", "Cpa2", "Ctrb1", "Cela1", "Cela2a", "Pnlip", "Prss2", "Try4", "Rbpjl", "Ptf1a", "Bhlha15", "Cel", "Ctrl", "Pnliprp1"],
    "Ductal": ["Krt19", "Krt7", "Sox9", "Cftr", "Onecut1", "Hnf1b", "Spp1", "Krt8", "Krt18", "Muc1", "Tff1", "Ambp"],
    "Endocrine (pan)": ["Chga", "Chgb", "Pcsk1", "Pcsk2", "Neurod1", "Isl1", "Pax6", "Rfx6", "Nkx2-2", "Syp", "Scg2", "Scg3", "Abcc8", "Kcnj11", "Ins2", "Gcg", "Sst", "Ppy"],
    "Beta cell": ["Ins1", "Ins2", "Iapp", "Mafa", "Nkx6-1", "Slc2a2", "G6pc2", "Ucn3", "Pdx1"],
    "Alpha cell": ["Gcg", "Arx", "Irx2", "Ttr", "Mafb"],
    "Delta cell": ["Sst", "Hhex", "Rbp4", "Lepr"],
    "PP cell": ["Ppy", "Pyy", "Etv1"],
    "Proliferating": ["Mki67", "Top2a", "Cdk1", "Ccnb1", "Birc5", "Cenpf", "Ube2c", "Pcna", "Mcm2", "Tyms"],
    "Immune": ["Ptprc", "Cd52", "Coro1a", "Laptm5", "Lcp1", "C1qa", "C1qb", "Cd68", "Cd3e", "Cd79a", "S100a8"],
    "Endothelial": ["Pecam1", "Cdh5", "Kdr", "Plvap", "Emcn", "Flt1"],
    "Fibroblast / stellate": ["Col1a1", "Col1a2", "Col3a1", "Dcn", "Lum", "Pdgfra", "Pdgfrb", "Rgs5"],
}

DISPLAY_TYPE = {"Acinar": "Acinar", "Acinar (low-depth)": "Acinar", "Acinar, Reg+ (regenerative)": "Acinar, Reg+ (regenerative)",
                "Endocrine-like (Sst/Ppy)": "Endocrine-like (Sst/Ppy)", "Endocrine-like (low-depth)": "Endocrine-like (Sst/Ppy)",
                "Proliferating (G2/M)": "Proliferating (G2/M)", "Proliferating (S-phase, Myc/Jun-high)": "Proliferating (S-phase, Myc/Jun-high)",
                "Beta cell": "Beta cell", "Adipocyte": "Adipocyte",
                "Unresolved (weak immune/stromal signal)": "Unresolved / low-information", "Low-information": "Unresolved / low-information"}
TYPE_ORDER = ["Acinar", "Endocrine-like (Sst/Ppy)", "Proliferating (G2/M)", "Proliferating (S-phase, Myc/Jun-high)", "Beta cell",
              "Acinar, Reg+ (regenerative)", "Adipocyte", "Unresolved / low-information"]


def read_sample(root_soupx, root_raw, s):
    cor = sc.read_10x_mtx(Path(root_soupx) / s / "soupx_mtx", var_names="gene_ids")
    raw = sc.read_10x_mtx(Path(root_raw) / s / "Solo.out/Gene/filtered", var_names="gene_ids")
    raw = raw[cor.obs_names, cor.var_names].copy()
    cor.layers["raw_counts"] = raw.X.copy()
    cor.obs["sample"] = s
    cor.obs["condition"] = CONDITION[s]
    cor.obs["umis_raw"] = np.asarray(raw.X.sum(1)).ravel()
    cor.obs["umis_corrected"] = np.asarray(cor.X.sum(1)).ravel()
    cor.obs["ambient_fraction"] = 1 - cor.obs["umis_corrected"] / cor.obs["umis_raw"].clip(lower=1)
    cor.obs_names = [f"{s}_{b}" for b in cor.obs_names]
    return cor


def soup_genes(root_soupx, samples, top_n):
    genes = set()
    for s in samples:
        prof = pd.read_csv(Path(root_soupx) / s / "soup_profile.csv")
        genes |= set(prof.sort_values("est", ascending=False)["gene"].head(top_n))
    return genes


def stage_build(args, out, samples):
    ads = [read_sample(args.soupx_root, args.solo_root, s) for s in samples]
    adata = sc.concat(ads, join="outer", merge="same")
    adata.var["gene_symbols"] = ads[0].var["gene_symbols"].reindex(adata.var_names).values
    adata.var["gene_ids"] = adata.var_names
    adata.var_names = adata.var["gene_symbols"].astype(str).values
    adata.var_names_make_unique()
    adata.obs["sample"] = pd.Categorical(adata.obs["sample"], categories=samples)
    adata.obs["condition"] = pd.Categorical(adata.obs["condition"], categories=["Control", "MC", "MC tumour"])

    # QC on corrected counts
    adata.var["mt"] = adata.var_names.str.startswith("mt-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    # doublets on raw counts per sample
    adata.obs["doublet_score"] = np.nan; adata.obs["predicted_doublet"] = False
    for s in samples:
        sub = adata[adata.obs["sample"] == s].copy(); sub.X = sub.layers["raw_counts"].copy()
        sub = sub[sub.obs["n_genes_by_counts"] >= 50].copy()
        if sub.n_obs > 100:
            sc.pp.scrublet(sub, random_state=0, verbose=False)
            adata.obs.loc[sub.obs_names, "doublet_score"] = sub.obs["doublet_score"].values
            adata.obs.loc[sub.obs_names, "predicted_doublet"] = sub.obs["predicted_doublet"].values.astype(bool)
    keep = (adata.obs["n_genes_by_counts"] >= args.min_genes) & (adata.obs["pct_counts_mt"] <= args.max_pct_mt) & ~adata.obs["predicted_doublet"]
    qc = adata.obs.groupby("sample", observed=True).apply(lambda d: pd.Series({
        "cells_called": len(d), "removed_low_genes": int((d["n_genes_by_counts"] < args.min_genes).sum()),
        "removed_high_mt": int(((d["n_genes_by_counts"] >= args.min_genes) & (d["pct_counts_mt"] > args.max_pct_mt)).sum()),
        "removed_doublets": int(d["predicted_doublet"].sum()), "cells_kept": int(keep.loc[d.index].sum()),
        "median_umis_raw": float(d.loc[keep.loc[d.index], "umis_raw"].median()),
        "median_umis_after_soupx": float(d.loc[keep.loc[d.index], "umis_corrected"].median()),
        "median_genes_after_soupx": float(d.loc[keep.loc[d.index], "n_genes_by_counts"].median()),
        "median_ambient_fraction": float(d.loc[keep.loc[d.index], "ambient_fraction"].median()),
    }))
    qc.to_csv(out / "tables/cell_qc_summary.csv")
    adata = adata[keep].copy()
    adata.obs["low_information"] = adata.obs["umis_corrected"] < args.low_info_umis

    # normalisation; HVGs excluding ambient-dominated and mitochondrial genes
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=None)
    sc.pp.log1p(adata)
    soup = soup_genes(args.soupx_root, samples, args.soup_top_n)
    adata.var["ambient_dominated"] = adata.var_names.isin(soup)
    pd.Series(sorted(soup)).to_csv(out / "tables/ambient_dominated_genes.csv", index=False, header=["gene"])
    sc.pp.highly_variable_genes(adata, n_top_genes=2500, flavor="seurat")
    adata.var.loc[adata.var["ambient_dominated"] | adata.var["mt"], "highly_variable"] = False

    # scVI as a denoising latent space; sample is NOT given as a batch (batch == condition here)
    import scvi
    scvi.settings.seed = 0
    hvg = adata[:, adata.var["highly_variable"]].copy()
    scvi.model.SCVI.setup_anndata(hvg, layer="counts")
    model = scvi.model.SCVI(hvg, n_latent=args.n_latent, n_layers=2, gene_likelihood="nb")
    model.train(max_epochs=args.max_epochs, accelerator="cpu", early_stopping=True, check_val_every_n_epoch=5, batch_size=512)
    model.save(out / "scvi_model", overwrite=True)
    adata.obsm["X_scVI"] = model.get_latent_representation()
    sc.pp.neighbors(adata, use_rep="X_scVI", n_neighbors=15)
    sc.tl.umap(adata, random_state=0, min_dist=0.35)
    for r in (0.5, 1.0):
        sc.tl.leiden(adata, resolution=r, key_added=f"leiden_{r}", flavor="igraph", n_iterations=2, random_state=0)
    adata.write_h5ad(out / "v2_01_built.h5ad", compression="gzip")

    print(qc.T.to_string())
    return adata


def stage_annotate(args, out, samples, adata):
    for name, genes in MARKERS.items():
        g = [x for x in genes if x in adata.var_names]
        sc.tl.score_genes(adata, g, score_name=f"mk_{name}", random_state=0, ctrl_size=50)
    mk = [c for c in adata.obs.columns if c.startswith("mk_")]
    z = adata.obs[mk].apply(lambda c: (c - c.mean()) / (c.std() + 1e-9))
    z.columns = [c[3:] for c in z.columns]
    ck = args.cluster_key
    cl = z.groupby(adata.obs[ck], observed=True).mean()
    info = adata.obs.groupby(ck, observed=True).agg(n=("umis_corrected", "size"), median_umis=("umis_corrected", "median"),
                                                     pct_low_info=("low_information", lambda x: 100 * x.mean()))
    best = cl.idxmax(axis=1); margin = cl.apply(lambda r: r.nlargest(2).iloc[0] - r.nlargest(2).iloc[1], axis=1)
    auto = pd.concat([info, cl.round(2), pd.DataFrame({"auto_label": best, "best_z": cl.max(axis=1).round(2), "margin": margin.round(2)})], axis=1)
    overrides = json.load(open(args.label_overrides)) if args.label_overrides and Path(args.label_overrides).exists() else {}
    auto["final_label"] = [overrides.get(str(k), v) for k, v in auto["auto_label"].items()]
    comp = pd.crosstab(adata.obs[ck], adata.obs["sample"])
    auto = pd.concat([auto, comp.add_prefix("n_")], axis=1)
    auto.to_csv(out / "tables/cluster_annotation.csv")

    adata.obs["cell_type"] = adata.obs[ck].astype(str).map(auto["final_label"].to_dict())
    order = adata.obs["cell_type"].value_counts().index.tolist()
    adata.obs["cell_type"] = pd.Categorical(adata.obs["cell_type"], categories=order)
    # top markers per cluster (for the curation table)
    sc.tl.rank_genes_groups(adata, ck, method="wilcoxon")
    top = sc.get.rank_genes_groups_df(adata, None)
    top["ambient_dominated"] = top["names"].isin(adata.var_names[adata.var["ambient_dominated"]])
    top.query("pvals_adj < 0.05 and logfoldchanges > 0.5").to_csv(out / "tables/cluster_top_genes.csv.gz", index=False)
    summary = top[~top["ambient_dominated"]].query("pvals_adj < 0.05").groupby("group").head(12).groupby("group")["names"].apply(", ".join)
    summary.to_csv(out / "tables/cluster_top_genes_nonambient_summary.csv")
    adata.write_h5ad(out / "v2_02_annotated.h5ad", compression="gzip")
    pd.set_option("display.width", 250)
    print(auto[["n", "median_umis", "pct_low_info", "auto_label", "best_z", "margin", "final_label"] + list(comp.add_prefix("n_").columns)].to_string())
    print(summary.to_string())
    return adata


def compartment_of(label):
    l = str(label)
    if l.startswith("Acinar"):
        return "Acinar"
    if l.startswith("Proliferating"):
        return "Proliferating"
    if any(k in l for k in ("Endocrine", "Beta", "Alpha", "Delta", "PP cell", "Islet")):
        return "Endocrine"
    return l


def stage_finalise(args, out, samples, adata):
    adata.obs["compartment"] = adata.obs["cell_type"].astype(str).map(compartment_of)
    adata.obs["stage"] = pd.Categorical(adata.obs["sample"].astype(str).map(STAGE), categories=["wild type", "preneoplastic", "tumour"])
    adata.obs = adata.obs.drop(columns=["condition"])
    adata.obs["display_type"] = pd.Categorical(
        adata.obs["cell_type"].astype(str).map(DISPLAY_TYPE).fillna("Unresolved / low-information"), categories=TYPE_ORDER)
    adata.write_h5ad(out / "snRNA_annotated.h5ad", compression="gzip")
    print(pd.crosstab(adata.obs["sample"], adata.obs["display_type"]).to_string())
    return adata


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["build", "annotate", "finalise", "all"], default="all")
    ap.add_argument("--soupx-root", default="soupx")
    ap.add_argument("--solo-root", default="starsolo")
    ap.add_argument("--samples", default="Control_CB1_F6,MC_MC6A2,MC_MC7A5_II,MC_tumour_MC6A5")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--label-overrides", default=None, help="cluster_label_overrides.json of the data deposit")
    ap.add_argument("--cluster-key", default="leiden_1.0")
    ap.add_argument("--min-genes", type=int, default=60)
    ap.add_argument("--max-pct-mt", type=float, default=20.0)
    ap.add_argument("--low-info-umis", type=int, default=100)
    ap.add_argument("--soup-top-n", type=int, default=150)
    ap.add_argument("--n-latent", type=int, default=15)
    ap.add_argument("--max-epochs", type=int, default=300)
    args = ap.parse_args()
    out = Path(args.outdir)
    (out / "tables").mkdir(parents=True, exist_ok=True)
    samples = args.samples.split(",")

    adata = None
    if args.stage in ("build", "all"):
        adata = stage_build(args, out, samples)
    if args.stage in ("annotate", "all"):
        adata = adata if adata is not None else sc.read_h5ad(out / "v2_01_built.h5ad")
        adata = stage_annotate(args, out, samples, adata)
    if args.stage in ("finalise", "all"):
        adata = adata if adata is not None else sc.read_h5ad(out / "v2_02_annotated.h5ad")
        stage_finalise(args, out, samples, adata)


if __name__ == "__main__":
    main()
