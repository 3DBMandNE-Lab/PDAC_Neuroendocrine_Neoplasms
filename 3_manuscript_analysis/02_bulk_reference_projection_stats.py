"""Reference projection (NNLS) of bulk tumours: group comparisons.

  - Six-compartment and islet cell-type weights per tumour.
  - Acinar and ductal weights of MC (pooled) against KC, KMC and islet preparations (two-sided Mann-Whitney U).
  - Medians of the SST+ and SST- MC subgroups (descriptive; n = 3 and 2).
Weights come from 2_bulk_rnaseq/01_deconvolve.py: NNLS on 1,321 marker genes against mouse normal-pancreas
reference profiles (Tabula Muris). They are relative projections, not cell fractions.
"""
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
import common as C

comp = pd.read_csv(C.R2 / "weights_six_compartment.tsv", sep="\t", index_col=0)
prof = pd.read_csv(C.R2 / "weights_six_profile.tsv", sep="\t", index_col=0)
for d in (comp, prof):
    d["mgroup"] = [C.bulk_group(s) for s in d.index]
    d.drop(d.index[d.mgroup == "HET"], inplace=True)
ORDER = C.BULK_GROUP_ORDER


def mw(a, b):
    return mannwhitneyu(a, b, alternative="two-sided").pvalue

# ---- MC (pooled) against KC, KMC and islet preparations: acinar and ductal projection weights
stats = []
g4 = comp.mgroup.replace({"MC_SST": "MC", "MC_NEC": "MC"})
for col in ["acinar", "ductal"]:
    vb = comp.loc[g4 == "MC", col].values
    for a_ in ["Islet", "KMC", "KC"]:
        va = comp.loc[g4 == a_, col].values
        stats.append({"panel": "c", "feature": col + " weight", "comparison": f"MC vs {a_}", "median_MC": np.median(vb),
                      "median_other": np.median(va), "p_mannwhitney": mw(va, vb), "n": f"{len(vb)} vs {len(va)}",
                      "min_attainable_p": 0.0043 if len(va) == 6 else 0.0159})
sub_rows = []
for col in ["endocrine", "acinar"]:
    sub_rows.append({"basis": "six-compartment", "feature": col, "median_SST+": comp.loc[comp.mgroup == "MC_SST", col].median(),
                     "median_SST-": comp.loc[comp.mgroup == "MC_NEC", col].median()})
for col in C.ISLET_ORDER:
    sub_rows.append({"basis": "six-profile", "feature": col, "median_SST+": prof.loc[prof.mgroup == "MC_SST", col].median(),
                     "median_SST-": prof.loc[prof.mgroup == "MC_NEC", col].median()})
C.table(pd.DataFrame(sub_rows), "Fig2E_SST_subgroup_medians")
C.table(pd.DataFrame(stats), "Fig2E_deconvolution_stats")
C.table(comp.reset_index().rename(columns={"index": "sample"}), "Fig2E_six_compartment_weights")
C.table(prof.reset_index().rename(columns={"index": "sample"}), "Fig2E_six_profile_weights")
