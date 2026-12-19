"""Identity of the cycling (S phase, G2/M) nuclei once cell-cycle genes are removed.

Two read-outs, neither of which uses cell-cycle genes:
  1. Re-embedding: scVI retrained on variable genes with cell-cycle, histone, immediate-early/stress,
     ambient-dominated and mitochondrial genes removed; each cycling nucleus is then assigned the
     majority label of its 15 nearest non-cycling neighbours (label transfer), and the share of its
     overall neighbours that are themselves cycling is recorded.
  2. Pseudobulk similarity: Spearman correlation between the summed profile of each cycling
     population and of each reference population over the same filtered gene space.
Step 1 is slow (scVI training); its result is in the data deposit (snrna/cycling_scvi_latent.npz).
"""
import json, re, sys
import numpy as np, pandas as pd
import anndata as ad
import scipy.sparse as sp
from scipy.stats import binomtest, spearmanr
import common as C

DEPTH = 120
RNG = np.random.default_rng(21)
CYC = ["Proliferating (G2/M)", "Proliferating (S-phase, Myc/Jun-high)"]
REF = ["Acinar", "Acinar, Reg+ (regenerative)", "Endocrine-like (Sst/Ppy)", "Beta cell", "Adipocyte"]
IEG = ["Fos", "Fosb", "Fosl1", "Fosl2", "Jun", "Junb", "Jund", "Ier2", "Ier3", "Ier5", "Egr1", "Egr2", "Egr3", "Atf3",
       "Btg1", "Btg2", "Dusp1", "Dusp6", "Klf2", "Klf4", "Klf6", "Zfp36", "Zfp36l1", "Zfp36l2", "Rhob", "Nr4a1", "Nr4a2",
       "Hspa1a", "Hspa1b", "Hspa8", "Dnajb1", "Socs3", "Myc", "Gadd45a", "Gadd45b", "Gadd45g", "Ddit3", "Cdkn1a", "Ccn1", "Ccn2"]

a = ad.read_h5ad(C.SN_H5AD)
sym = np.asarray(a.var["gene_symbols"].astype(str)); gidx = {g: i for i, g in enumerate(sym)}
X = sp.csr_matrix(a.layers["counts"]).astype(np.int64)
samples = a.obs["sample"].astype(str).values
disp = a.obs["display_type"].astype(str).values
low = a.obs["low_information"].values.astype(bool)

# ---------------------------------------------------------------- genes to remove
H = C.hallmark_sets()
gobp = json.load(open(C.GENESETS / "gobp_mouse_2024.1.json"))
cc = set()
for k in ("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT", "HALLMARK_MITOTIC_SPINDLE"):
    cc |= set(H[k])
for k in ("GOBP_MITOTIC_CELL_CYCLE", "GOBP_DNA_REPLICATION", "GOBP_CHROMOSOME_SEGREGATION"):
    cc |= set(gobp.get(k, []))
histone = {g for g in sym if re.match(r"^(Hist\d|H1f|H2a|H2b|H3f|H3c|H4c|H2bc|H2ac|H1-)", g)}
removed = (cc | histone | set(IEG)) & set(sym)
ambient = set(sym[a.var["ambient_dominated"].values.astype(bool)])
mito = set(sym[a.var["mt"].values.astype(bool)])
excl = removed | ambient | mito
pd.DataFrame({"gene": sorted(removed), "class": ["histone" if g in histone else "immediate-early/stress" if g in IEG else "cell cycle"
                                                  for g in sorted(removed)]}).to_csv(C.TABLES / "Cycling_removed_genes.tsv", sep="\t", index=False)
print(f"removed: {len(cc & set(sym))} cell-cycle, {len(histone)} histone, {len(set(IEG) & set(sym))} stress; "
      f"{len(ambient)} ambient-dominated, {len(mito)} mitochondrial")

# ---------------------------------------------------------------- 1. re-embedding without cell-cycle genes
cache = C.SN_ROOT / "cycling_scvi_latent.npz"     # deposited; --retrain recomputes (about 5 min)
if "--retrain" in sys.argv:
    cache = C.TABLES / "Cycling_scvi_latent.npz"
if cache.exists() and "--retrain" not in sys.argv:
    Z = np.load(cache)["Z"]
else:
    import scanpy as sc, scvi
    scvi.settings.seed = 0
    b = ad.AnnData(X=X.astype(np.float32).copy(), obs=a.obs[["sample"]].copy(), var=pd.DataFrame(index=a.var_names))
    b.layers["counts"] = b.X.copy()
    sc.pp.normalize_total(b, target_sum=1e4); sc.pp.log1p(b)
    keep = ~np.isin(sym, list(excl))
    sc.pp.highly_variable_genes(b, n_top_genes=2500, flavor="seurat", subset=False)
    disp_rank = b.var["dispersions_norm"].where(keep, -np.inf)
    hv = np.zeros(b.n_vars, bool); hv[np.argsort(-disp_rank.values)[:2500]] = True
    h = b[:, hv].copy()
    scvi.model.SCVI.setup_anndata(h, layer="counts")
    model = scvi.model.SCVI(h, n_latent=15, n_layers=2, gene_likelihood="nb")
    model.train(max_epochs=300, accelerator="cpu", early_stopping=True, check_val_every_n_epoch=5, batch_size=512)
    Z = model.get_latent_representation()
    np.savez_compressed(cache, Z=Z, genes=np.asarray(sym[hv]))
from sklearn.neighbors import NearestNeighbors
is_cyc = np.isin(disp, CYC) & ~low
is_ref = np.isin(disp, REF) & ~low
nn_ref = NearestNeighbors(n_neighbors=15).fit(Z[is_ref])
_, idx = nn_ref.kneighbors(Z[is_cyc])
ref_lab = disp[is_ref]
votes = pd.DataFrame([pd.Series(ref_lab[i]).value_counts() for i in idx]).fillna(0)
votes = votes.reindex(columns=REF).fillna(0)
assigned = votes.idxmax(1).values; conf = votes.max(1).values / 15
nn_all = NearestNeighbors(n_neighbors=16).fit(Z[~low])
_, ia = nn_all.kneighbors(Z[is_cyc])
cyc_flag_all = np.isin(disp[~low], CYC)
self_share = cyc_flag_all[ia[:, 1:]].mean(1)
lt = pd.DataFrame({"sample": samples[is_cyc], "population": disp[is_cyc], "assigned": assigned, "vote_share": conf,
                   "cycling_share_of_neighbours": self_share}, index=a.obs_names[is_cyc])
lt.to_csv(C.TABLES / "Cycling_label_transfer_per_nucleus.tsv.gz", sep="\t")
summ = (lt.groupby(["sample", "population", "assigned"]).size().unstack(fill_value=0).reindex(columns=REF, fill_value=0))
summ["n"] = summ.sum(1)
summ["median_vote_share"] = lt.groupby(["sample", "population"]).vote_share.median()
summ["median_cycling_share_of_neighbours"] = lt.groupby(["sample", "population"]).cycling_share_of_neighbours.median()
C.table(summ.reset_index(), "Cycling_label_transfer_summary")
print(summ[summ.n >= 50].to_string())

# ---------------------------------------------------------------- 2. pseudobulk similarity
use = np.array([g not in excl for g in sym])
def pb(mask):
    v = np.asarray(X[mask].sum(0)).ravel().astype(float); return v / v.sum() * 1e6
profiles = {}
for s in C.SN_SAMPLES:
    for t in REF + CYC:
        m = (samples == s) & (disp == t) & ~low
        if m.sum() >= 100:
            profiles[(C.SN_NAME[s], C.TYPE_SHORT[t].replace("\n", " "))] = pb(m)
expressed = use & (np.vstack(list(profiles.values())).mean(0) > 20)
keys = list(profiles)
cor = pd.DataFrame([[spearmanr(profiles[i][expressed], profiles[j][expressed]).statistic for j in keys] for i in keys],
                   index=pd.MultiIndex.from_tuples(keys), columns=pd.MultiIndex.from_tuples(keys))
cor.to_csv(C.TABLES / "Cycling_pseudobulk_spearman.tsv", sep="\t")
print(f"pseudobulk genes used: {int(expressed.sum())}")
print(cor.loc[[k for k in keys if "Cycling" in k[1]], [k for k in keys if "Cycling" not in k[1]]].round(2).to_string())
