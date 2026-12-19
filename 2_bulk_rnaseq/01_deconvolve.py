"""Step 1: QC, normalisation and the three NNLS projections for all 23 samples.

Reproduces the earlier pipeline (scripts/01, 02, 06, 11) on the new count
matrix. Per-sample NNLS is independent across samples, so the controls and
the new tumours do not alter each other's weights except through the shared
low-expression gene filter.

Models (all against the Tabula Muris pancreas reference, max-scaled genes):
  six_compartment  endocrine (alpha+beta+delta+gamma merged), acinar, ductal,
                   stellate, endothelial, immune       -> composition bars
  four_cell        alpha, beta, acinar, ductal, the preprint's Fig. 4c design
  six_profile      alpha, beta, delta, gamma_PP, acinar, ductal with the
                   feature rows and scaling frozen across all nine profiles
                   (fixed design), the basis that resolves delta from alpha

Outputs:
  sample_qc.tsv, size_factors.tsv, lognorm_expression.tsv, sex_inferred.tsv
  weights_six_compartment.tsv, weights_four_cell.tsv, weights_six_profile.tsv
  fit_diagnostics.tsv
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import nnls

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cohort as C
from deconvolution_utils import fixed_design, fit_projection

rng = np.random.default_rng(42)
N_BOOT = 1000
ALL9 = ["alpha", "beta", "delta", "gamma_PP", "acinar", "ductal", "stellate", "endothelial", "immune"]
ENDO = ["alpha", "beta", "delta", "gamma_PP"]
SIX_C = ["endocrine", "acinar", "ductal", "stellate", "endothelial", "immune"]
FOUR = ["alpha", "beta", "acinar", "ductal"]
SIX_P = ["alpha", "beta", "delta", "gamma_PP", "acinar", "ductal"]

meta = C.load_meta()
counts = C.load_counts()
assert list(counts.columns) == C.ORDER
group = meta["group"]

# ------------------------------------------------------------------ QC
ann = C.annotation()
mito = ann.index[ann["symbol"].astype(str).str.startswith("mt-")]
lib = counts.sum()
qc = pd.DataFrame({
    "group": group.astype(str), "raw_id": meta["raw_id"],
    "library_size": lib, "detected_genes": (counts > 0).sum(),
    "pct_counts_top50_genes": (counts.apply(lambda s: s.nlargest(50).sum() / s.sum()) * 100).round(2),
    "pct_mito": (counts.loc[counts.index.intersection(mito)].sum() / lib * 100).round(2),
})
filtered = C.filter_counts(counts)
print(f"genes kept: {len(filtered)} / {len(counts)} (CPM>1 in >= {C.MIN_SAMPLES_EXPRESSED} samples)")
lognorm, sf = C.median_of_ratios_lognorm(filtered)
sex = C.infer_sex(lognorm)
qc["sex_inferred"] = sex
qc["mc_subgroup"] = [C.MC_SUBGROUP.get(x, "") for x in qc.index]
qc.to_csv(C.TABLES / "sample_qc.tsv", sep="\t")
sf.rename("size_factor").to_csv(C.TABLES / "size_factors.tsv", sep="\t")
lognorm.to_csv(C.TABLES / "lognorm_expression.tsv", sep="\t")
sex.to_csv(C.TABLES / "sex_inferred.tsv", sep="\t")
print(qc.to_string())

# top genes for the samples with unusual complexity, to explain the QC table
sym_cpm = C.symbol_matrix(C.cpm(counts))
for s in C.samples_in("MC") + C.samples_in("MC_HET"):
    top = sym_cpm[s].nlargest(3)
    print(f"  {s:6s} top genes (% of library): " +
          ", ".join(f"{g} {v/1e4:.1f}%" for g, v in top.items()))

# ------------------------------------------------------------ bulk matrix
bulk = C.symbol_matrix(C.cpm(filtered), how="sum")     # linear CPM, symbols summed
profiles = pd.read_csv(C.REF / "ref_profiles_cpm.tsv", sep="\t", index_col=0)[ALL9]
mk = pd.read_csv(C.REF / "ref_markers.tsv", sep="\t")


def solve(design, y):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=RuntimeWarning, module=r"scipy\.optimize\._nnls")
        coef, res = nnls(design, y)
    if not np.isfinite(coef).all() or not np.isfinite(res):
        raise RuntimeError("non-finite NNLS solution")
    return coef, res


def deconvolve(P, B, boot=N_BOOT, column_norm=True):
    """Max-scaled NNLS per sample with marker-resampling intervals (scripts/06 logic)."""
    w = P.max(axis=1).replace(0, np.nan)
    Pw = P.div(w, axis=0).fillna(0).values
    Bw = B.div(w, axis=0).fillna(0)
    cn = np.linalg.norm(Pw, axis=0) if column_norm else np.ones(Pw.shape[1])
    cn[~np.isfinite(cn) | (cn == 0)] = 1.0
    design = Pw / cn
    W, LO, HI, RES = {}, {}, {}, {}
    for s in B.columns:
        y = Bw[s].values
        f, res = solve(design, y)
        f = f / cn
        W[s] = f / f.sum() if f.sum() > 0 else f
        RES[s] = res / np.linalg.norm(y) if np.linalg.norm(y) > 0 else np.nan
        draws = []
        for _ in range(boot):
            idx = rng.integers(0, len(y), len(y))
            try:
                bn = np.linalg.norm(Pw[idx], axis=0) if column_norm else np.ones(Pw.shape[1])
                bn[~np.isfinite(bn) | (bn == 0)] = 1.0
                fb, _ = solve(Pw[idx] / bn, y[idx])
                fb = fb / bn
            except RuntimeError:
                continue
            if np.isfinite(fb).all() and fb.sum() > 0:
                draws.append(fb / fb.sum())
        draws = np.asarray(draws)
        LO[s], HI[s] = np.percentile(draws, 2.5, axis=0), np.percentile(draws, 97.5, axis=0)
    fmt = lambda d: pd.DataFrame(d, index=P.columns).T.loc[B.columns]
    return fmt(W), fmt(LO), fmt(HI), pd.Series(RES, name="relative_residual")


def write(F, LO, HI, res, name, n_genes):
    out = F.round(4).copy()
    out.insert(0, "group", group.astype(str).values)
    for t in F.columns:
        out[f"{t}_marker_interval"] = [f"[{LO.loc[s, t]:.3f}, {HI.loc[s, t]:.3f}]" for s in F.index]
    out["relative_residual"] = res.round(4)
    out["n_marker_genes"] = n_genes
    out.to_csv(C.TABLES / f"weights_{name}.tsv", sep="\t")
    print(f"\n{name}: {n_genes} marker genes; mean weight by group")
    print(F.groupby(group.values, observed=True).mean().round(3).to_string())


# ---- six-compartment (endocrine merged), all nine-type markers, as scripts/06
genes9 = sorted(set(mk["gene"]) & set(bulk.index) & set(profiles.index))
P9, B9 = profiles.loc[genes9], bulk.loc[genes9]
Pm = P9.copy(); Pm["endocrine"] = P9[ENDO].mean(axis=1); Pm = Pm.drop(columns=ENDO)[SIX_C]
F6c, LO6c, HI6c, R6c = deconvolve(Pm, B9)
write(F6c, LO6c, HI6c, R6c, "six_compartment", len(genes9))

# ---- four-cell, preprint design: four-type markers, four-profile scaling, plain NNLS (scripts/11)
mk4 = mk[mk.cell_type.isin(FOUR)]
genes4 = sorted(set(mk4["gene"]) & set(bulk.index) & set(profiles.index))
F4, LO4, HI4, R4 = deconvolve(profiles.loc[genes4, FOUR], bulk.loc[genes4], column_norm=False)
write(F4, LO4, HI4, R4, "four_cell", len(genes4))

# ---- six-profile fixed design: rows and scale frozen over nine profiles, endocrine resolved
genes_fd, pref, bfix, scale = fixed_design(profiles, bulk, mk, ALL9)
F6p, D6p = fit_projection(pref, bfix, scale, SIX_P)
F6p = F6p.loc[C.ORDER]
# marker-resampling interval for the fixed design, same resampling scheme
p = pref.loc[:, SIX_P].div(scale, axis=0).fillna(0.0); b = bfix.div(scale, axis=0).fillna(0.0)
cn = np.linalg.norm(p.values, axis=0); cn[~np.isfinite(cn) | (cn == 0)] = 1.0
LO6p, HI6p = {}, {}
for s in C.ORDER:
    y = b[s].values; draws = []
    for _ in range(N_BOOT):
        idx = rng.integers(0, len(y), len(y))
        try:
            bn = np.linalg.norm(p.values[idx], axis=0); bn[~np.isfinite(bn) | (bn == 0)] = 1.0
            fb, _ = solve(p.values[idx] / bn, y[idx]); fb = fb / bn
        except RuntimeError:
            continue
        if np.isfinite(fb).all() and fb.sum() > 0:
            draws.append(fb / fb.sum())
    draws = np.asarray(draws)
    LO6p[s], HI6p[s] = np.percentile(draws, 2.5, axis=0), np.percentile(draws, 97.5, axis=0)
LO6p = pd.DataFrame(LO6p, index=SIX_P).T.loc[C.ORDER]
HI6p = pd.DataFrame(HI6p, index=SIX_P).T.loc[C.ORDER]
write(F6p, LO6p, HI6p, D6p.loc[C.ORDER, "relative_residual_norm"], "six_profile", len(genes_fd))

diag = pd.DataFrame({"group": group.astype(str),
                     "resid_six_compartment": R6c, "resid_four_cell": R4,
                     "resid_six_profile": D6p.loc[C.ORDER, "relative_residual_norm"]}).round(4)
diag.to_csv(C.TABLES / "fit_diagnostics.tsv", sep="\t")
print("\nrelative residual norm by group (lower = the normal-pancreas basis explains more):")
print(diag.groupby("group", observed=True).mean(numeric_only=True).round(3).loc[C.GROUP_ORDER].to_string())
