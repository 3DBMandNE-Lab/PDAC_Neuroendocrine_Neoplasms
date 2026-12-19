"""Acinar-to-neuroendocrine metaplasia (ANM) states, tested against ambient RNA (Fig 3A-B, Sup Fig 3A-B).

Constraint: acinar enzyme mRNAs are no more abundant in real acinar
nuclei (median ~10 % of UMIs in the control) than in the ambient soup, which is lysed acinar
cytoplasm. Co-expression of Cpa1 with NE genes therefore cannot identify transitional nuclei:
any NE nucleus can acquire acinar UMIs from the soup. NE genes, in contrast, are well above the
soup level. The test is therefore built on the side that ambient RNA cannot fake:

  1. Depth matching: SoupX-corrected counts downsampled to 120 UMIs per nucleus.
  2. Acinar identity = curated cluster label (Acinar, Acinar low-depth, Acinar Reg+), which
     uses the whole transcriptome, not the enzyme genes alone.
  3. NE score = fraction of UMIs from canonical NE genes that are soup-depleted (mean
     fraction in MC endocrine-like nuclei > 1x the soup fraction); hormones excluded.
  4. NE+ = above the 99th percentile of simulated pure-soup nuclei of the same sample and
     depth (null A), and above the 99th percentile of control acinar nuclei.
  5. States: Acinar (acinar label, NE-), ANM (acinar label, NE+), NE (non-acinar label, NE+).
  6. Null B: NE- acinar nuclei of each sample spiked with soup at 10 % / 25 % of their UMIs
     (under-correction); the NE+ rate in null B is what residual ambient alone would produce
     from acinar nuclei without an NE programme.
"""
import numpy as np, pandas as pd
import anndata as ad
import scipy.sparse as sp
from scipy.stats import binomtest
import common as C

DEPTH = 120
RNG = np.random.default_rng(7)
ACINAR = ["Cpa1", "Cela1", "Ctrb1", "Prss2", "Cel", "Pnlip", "Cpb1", "Ctrc", "Cela2a", "Cela3b",
          "Pnliprp1", "Cuzd1", "Gp2", "Rbpjl", "Bhlha15", "Ptf1a", "Nr5a2"]
NE_ALL = ["Chga", "Chgb", "Scg2", "Scg3", "Scg5", "Pcsk1n", "Pcsk2", "Syp", "Snap25", "Resp18", "Celf3",
          "Abcc8", "Insm1", "Neurod1", "Nkx2-2", "Isl1", "Rfx6", "Pax6"]
DOT = [("Acinar", ["Cpa1", "Ctrb1", "Rbpjl", "Bhlha15", "Ptf1a"]),
       ("Neuroendocrine / islet", ["Chgb", "Chga", "Syp", "Pcsk2", "Isl1", "Rfx6", "Pax6", "Neurod1", "Insm1", "Nkx2-2"]),
       ("Hormone", ["Sst", "Ppy", "Ins2", "Gcg"]),
       ("Metaplasia / progenitor", ["Tff2", "Dclk1", "Sox9", "Bmi1", "Stmn1", "Tert"])]
ACINAR_LABELS = {"Acinar", "Acinar (low-depth)", "Acinar, Reg+ (regenerative)"}

a = ad.read_h5ad(C.SN_H5AD)
sym = np.asarray(a.var["gene_symbols"].astype(str)); gidx = {g: i for i, g in enumerate(sym)}
X = sp.csr_matrix(a.layers["counts"]).astype(np.int64)
samples = a.obs["sample"].astype(str).values
disp = a.obs["display_type"].astype(str).values
low = a.obs["low_information"].values.astype(bool)
is_acinar = a.obs["cell_type"].astype(str).isin(ACINAR_LABELS).values
xy = a.obsm["X_umap"]
acin_idx = np.array([gidx[g] for g in ACINAR])


def mean_frac(M):
    tot = np.asarray(M.sum(1)).ravel().clip(min=1)
    return np.asarray(M.multiply(1 / tot[:, None]).mean(0)).ravel()


soups = {s: C.soup_vector(s, sym) for s in C.SN_SAMPLES}
soup_max = np.max(np.vstack(list(soups.values())), axis=0)
mc_ne = (samples != "Control_CB1_F6") & (disp == "Endocrine-like (Sst/Ppy)")
ctrl_ac = (samples == "Control_CB1_F6") & (disp == "Acinar")
gq = pd.DataFrame({"gene": sym, "MC_NE_nuclei_mean_frac": mean_frac(X[mc_ne]),
                   "control_acinar_mean_frac": mean_frac(X[ctrl_ac]), "soup_max_frac": soup_max}).set_index("gene")
gq["NE_over_soup"] = gq.MC_NE_nuclei_mean_frac / (gq.soup_max_frac + 1e-7)
gq["acinar_over_soup"] = gq.control_acinar_mean_frac / (gq.soup_max_frac + 1e-7)
NE = [g for g in NE_ALL if gq.loc[g, "NE_over_soup"] > 1]
ne_idx = np.array([gidx[g] for g in NE])
C.table(gq.loc[ACINAR + NE_ALL + ["Sst", "Ppy"]].round(6).reset_index(), "Fig2_ANM_gene_vs_soup")


def fracs(M):
    tot = np.asarray(M.sum(1)).ravel().clip(min=1)
    return (np.asarray(M[:, acin_idx].sum(1)).ravel() / tot, np.asarray(M[:, ne_idx].sum(1)).ravel() / tot, tot)


def soup_cells(p, sizes, rng):
    return sp.csr_matrix(np.vstack([rng.multinomial(int(n), p) for n in sizes]))


Xd = C.downsample_rows(X, DEPTH, RNG)
af, nf, tot = fracs(Xd)

# ---- null A (pure soup) and thresholds
thr, nullA, soup_sim = {}, [], {}
ne_floor = np.quantile(nf[ctrl_ac], 0.99)
for s in C.SN_COMPUTE:
    m = samples == s
    saf, snf, _ = fracs(soup_cells(soups[s], tot[m], RNG))
    soup_sim[s] = (saf, snf)
    thr[s] = {"ne": max(np.quantile(snf, 0.99), ne_floor), "ne_soup99": np.quantile(snf, 0.99),
              "ne_control_acinar99": ne_floor, "acinar_soup99": np.quantile(saf, 0.99)}
    nullA.append({"sample": s, "null": "A: pure soup", "pct_NEpos": 100 * np.mean(snf > thr[s]["ne"])})

ne_pos = np.array([nf[i] > thr[s]["ne"] for i, s in enumerate(samples)])
state = np.select([is_acinar & ~ne_pos, is_acinar & ne_pos, ~is_acinar & ne_pos], ["Acinar", "ANM", "NE"], "Other")
state[low] = "Other"

# ---- null B (acinar NE- nuclei + residual soup)
nullB, spiked = [], {}
for s in C.SN_COMPUTE:
    allm = (samples == s) & is_acinar & ~low
    m = np.where(allm & ~ne_pos)[0]
    k_obs = int(ne_pos[allm].sum())
    for spike in (0.10, 0.25):
        base = X[m]
        add = soup_cells(soups[s], np.maximum(1, np.round(np.asarray(base.sum(1)).ravel() * spike)), RNG)
        _, mnf, _ = fracs(C.downsample_rows(base + add, DEPTH, RNG))
        spiked[(s, spike)] = mnf
        rate = np.mean(mnf > thr[s]["ne"])
        nullB.append({"sample": s, "null": f"B: acinar + {int(spike * 100)}% soup", "pct_NEpos": 100 * rate,
                      "n_ANM_observed": k_obs, "n_acinar_nuclei": int(allm.sum()), "n_null_input_NEneg": len(m),
                      "observed_pct_NEpos_among_acinar": 100 * k_obs / allm.sum(),
                      "p_binomial_observed_gt_null": binomtest(k_obs, int(allm.sum()), max(rate, 1 / (10 * len(m))),
                                                               alternative="greater").pvalue})
nb = pd.DataFrame(nullB)

obs = pd.DataFrame({"sample": samples, "display_type": disp, "acinar_frac": af, "ne_frac": nf,
                    "umis_depth_matched": tot, "state": state}, index=a.obs_names)
state_ct = pd.crosstab(obs["sample"], obs["state"]).reindex(index=C.SN_SAMPLES, columns=C.STATE_ORDER).fillna(0).astype(int)
state_pct = state_ct.div(state_ct.sum(1), axis=0) * 100
anm_pct = 100 * state_ct["ANM"] / (state_ct["ANM"] + state_ct["Acinar"])
C.table(state_ct.reset_index(), "Fig2_ANM_state_counts")
C.table(state_pct.round(2).reset_index(), "Fig2_ANM_state_percent")
C.table(pd.concat([pd.DataFrame(nullA), nb]), "Fig2_ANM_ambient_nulls")
C.table(pd.DataFrame(thr).T.reset_index().rename(columns={"index": "sample"}), "Fig2_ANM_thresholds")
C.table(pd.crosstab(obs["display_type"], [obs["sample"], obs["state"]]).reset_index(), "Fig2_ANM_state_by_celltype")
obs.to_csv(C.TABLES / "Fig2_ANM_per_nucleus.tsv.gz", sep="\t")

# ---- dot plot data
genes = [g for _, gs in DOT for g in gs]; gi = [gidx[g] for g in genes]
groups = [("Control acinar", (samples == "Control_CB1_F6") & (state == "Acinar"))]
groups += [(f"MC {lab}", (samples != "Control_CB1_F6") & (state == st)) for st, lab in [("Acinar", "acinar"), ("ANM", "ANM"), ("NE", "NE")]]
dpct = np.vstack([(Xd[m][:, gi] > 0).mean(0).A1 * 100 for _, m in groups])
dmean = np.vstack([np.log1p(Xd[m][:, gi].toarray() / DEPTH * 1e4).mean(0) for _, m in groups])
C.table(pd.DataFrame(dpct, index=[g for g, _ in groups], columns=genes).round(2).reset_index().rename(columns={"index": "group"}),
        "Fig2_ANM_marker_pct_detected")

C.table(pd.DataFrame(dmean, index=[g for g, _ in groups], columns=genes).round(4).reset_index().rename(columns={"index": "group"}),
        "Fig2_ANM_marker_mean_lognorm")

# ---- tail of the NE programme in acinar nuclei against the two nulls: % of nuclei with at least x NE UMIs
ks = np.arange(0, 9)
tail = lambda v: [float(np.mean(v * DEPTH >= k - 1e-9) * 100) for k in ks]
curves = []
for s in C.SN_SAMPLES:
    am = (samples == s) & is_acinar & ~low
    for lab, v in [("Ambient droplets", soup_sim[s][1]), ("Acinar + 10% ambient", spiked[(s, 0.10)]), ("Acinar nuclei (observed)", nf[am])]:
        for k, p in zip(ks, tail(v)):
            curves.append({"sample": s, "stage": C.SN_STAGE[s], "series": lab, "NE_UMIs_at_least": int(k), "pct_nuclei": p,
                           "NEpos_threshold_UMIs": thr[s]["ne"] * DEPTH})
C.table(pd.DataFrame(curves), "Fig2_ANM_NE_tail_curves")

print(nb.to_string())
