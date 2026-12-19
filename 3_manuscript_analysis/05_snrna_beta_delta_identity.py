"""Beta- and delta-cell identity genes in beta and Sst/Ppy endocrine-like nuclei (Sup Fig 4B).

Per sample, % of nuclei detecting beta-identity genes (Ins2, Iapp, Mafa, Ucn3, Nkx6-1, Pdx1) and delta-identity
genes (Sst, Hhex), depth-matched to 120 UMIs. For each gene the detection expected from ambient RNA alone is the
detection probability in droplets drawn from that sample's SoupX ambient profile at the same depths; observed
detection is tested against it (one-sided binomial). Sst is ambient-dominated in MC samples, so the ambient
reference is essential.
"""
import numpy as np, pandas as pd
import anndata as ad
import scipy.sparse as sp
from scipy.stats import binomtest
import common as C

DEPTH = 120
RNG = np.random.default_rng(11)
BETA = ["Ins2", "Iapp", "Pdx1", "Nkx6-1", "Mafa", "Ucn3"]
DELTA = ["Sst", "Hhex"]
GENES = BETA + DELTA
POPS = {"Beta cell": "β-cell nuclei", "Endocrine-like (Sst/Ppy)": "Sst/Ppy endocrine-like nuclei"}

a = ad.read_h5ad(C.SN_H5AD)
sym = np.asarray(a.var["gene_symbols"].astype(str)); gidx = {g: i for i, g in enumerate(sym)}
X = sp.csr_matrix(a.layers["counts"]).astype(np.int64)
samples = a.obs["sample"].astype(str).values
disp = a.obs["display_type"].astype(str).values
low = a.obs["low_information"].values.astype(bool)
gi = [gidx[g] for g in GENES]

rows = []
for s in C.SN_COMPUTE:
    p = C.soup_vector(s, sym)
    for pop in POPS:
        m = np.where((samples == s) & (disp == pop) & ~low)[0]
        if len(m) < 20:
            continue
        D = C.downsample_rows(X[m], DEPTH, RNG)
        depth = np.asarray(D.sum(1)).ravel()
        det = (D[:, gi] > 0).toarray()
        null_det = np.mean([1 - (1 - p[gi]) ** n for n in depth], axis=0)
        for j, g in enumerate(GENES):
            k = int(det[:, j].sum())
            rows.append({"sample": s, "population": pop, "gene": g, "n_nuclei": len(m),
                         "pct_detected": 100 * k / len(m), "pct_expected_ambient": 100 * null_det[j],
                         "p_binomial_gt_ambient": binomtest(k, len(m), max(null_det[j], 1e-6), alternative="greater").pvalue})
res = pd.DataFrame(rows)
C.table(res, "Fig3_beta_delta_detection")
