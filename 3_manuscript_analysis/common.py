"""Shared paths, sample definitions and helpers for the manuscript analyses (no plotting).

Data are read from the Zenodo deposit; set MC_PANNEN_DATA to its folder (default: ../../Zenodo next to this
repository). Tables are written to MC_PANNEN_OUT (default: <repository>/output/manuscript_analysis).
"""
import os, json
from pathlib import Path
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
DATA = Path(os.environ.get("MC_PANNEN_DATA", REPO.parent / "Zenodo")).resolve()
OUT = Path(os.environ.get("MC_PANNEN_OUT", REPO / "output")).resolve()
R2 = DATA / "bulk_rnaseq" / "results"            # bulk tables: DESeq2, fgsea, reference projection
SN_ROOT = DATA / "snrna"
SN_H5AD = SN_ROOT / "snRNA_annotated.h5ad"
GENESETS = SN_ROOT / "genesets"
TABLES = OUT / "manuscript_analysis"
TABLES.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- bulk cohort
# Histological subgroups of the MC (MYC homozygous) tumours, from the lab's pathology.
MC_SUBGROUP = {"MC_3": "SST", "MC_4": "SST", "MC_A9": "SST", "MC_5": "NEC", "MC_6": "NEC"}
BULK_GROUP_ORDER = ["KC", "KMC", "MC_SST", "MC_NEC", "Islet"]
SAMPLE_ORDER = (["KC_1", "KC_2", "KC_3", "KC_4", "KC_5", "KC_6"]
                + ["KMC_5", "KMC_6", "KMC_7", "KMC_8", "KMC_9", "KMC_10"]
                + ["MC_3", "MC_4", "MC_A9", "MC_5", "MC_6"] + ["S1", "S2", "S3", "S4"])
COMP_ORDER = ["endocrine", "acinar", "ductal", "stellate", "endothelial", "immune"]
ISLET_ORDER = ["alpha", "beta", "delta", "gamma_PP"]


def bulk_group(sample: str) -> str:
    if sample in MC_SUBGROUP:
        return "MC_" + MC_SUBGROUP[sample]
    if sample.startswith("KMC"):
        return "KMC"
    if sample.startswith("KC"):
        return "KC"
    if sample.startswith("HET"):
        return "HET"
    return "Islet"


def symbol_map() -> dict:
    m = {}
    for f in ["de_MC_vs_KC", "de_MC_vs_Islet", "de_KMC_vs_KC", "de_MC_vs_KMC"]:
        d = pd.read_csv(R2 / f"{f}.tsv", sep="\t", usecols=["gene_id", "symbol"]).dropna()
        m.update(dict(zip(d.gene_id, d.symbol)))
    return m


def bulk_expression() -> pd.DataFrame:
    """log2 DESeq2-normalised expression (genes x samples, symbol index), HET excluded."""
    ex = pd.read_csv(R2 / "lognorm_expression.tsv", sep="\t", index_col=0)
    sym = symbol_map()
    ex.index = [sym.get(g, g) for g in ex.index]
    ex = ex[~ex.index.duplicated()]
    return ex[[s for s in SAMPLE_ORDER if s in ex.columns]]


def de(contrast: str) -> pd.DataFrame:
    d = pd.read_csv(R2 / f"de_{contrast}.tsv", sep="\t").dropna(subset=["symbol"])
    return d.drop_duplicates("symbol").set_index("symbol")


# ---------------------------------------------------------------- snRNA
# Histological stage of the three MC pancreata (lab histology): MC7A5 II and MC6A5 are preneoplastic,
# MC6A2 is a tumour. The MC6A5 library was named "MC_tumour_MC6A5" at demultiplexing; that identifier is
# the sample key in the data object and is a library name only, not a stage.
# SN_SAMPLES is the reporting order. SN_COMPUTE is the order in which the seeded simulations draw their
# random numbers; it is fixed so that the numbers reproduce.
SN_SAMPLES = ["Control_CB1_F6", "MC_MC7A5_II", "MC_tumour_MC6A5", "MC_MC6A2"]
SN_COMPUTE = ["Control_CB1_F6", "MC_MC6A2", "MC_MC7A5_II", "MC_tumour_MC6A5"]
SN_NAME = {"Control_CB1_F6": "Control", "MC_MC6A2": "MC6A2", "MC_MC7A5_II": "MC7A5 II", "MC_tumour_MC6A5": "MC6A5"}
STAGE_PRE, STAGE_TUM = "preneoplastic", "tumour"
SN_STAGE = {"Control_CB1_F6": "wild type", "MC_MC7A5_II": STAGE_PRE, "MC_tumour_MC6A5": STAGE_PRE, "MC_MC6A2": STAGE_TUM}
SN_PRE = [s for s in SN_SAMPLES if SN_STAGE[s] == STAGE_PRE]
SN_TUM = [s for s in SN_SAMPLES if SN_STAGE[s] == STAGE_TUM]
TYPE_ORDER = ["Acinar", "Endocrine-like (Sst/Ppy)", "Proliferating (G2/M)",
              "Proliferating (S-phase, Myc/Jun-high)", "Beta cell", "Acinar, Reg+ (regenerative)",
              "Adipocyte", "Unresolved / low-information"]
TYPE_SHORT = {"Acinar": "Acinar", "Endocrine-like (Sst/Ppy)": "Sst/Ppy\nendocrine", "Proliferating (G2/M)": "Cycling\nG2/M",
              "Proliferating (S-phase, Myc/Jun-high)": "Cycling\nS phase", "Beta cell": "β cell",
              "Acinar, Reg+ (regenerative)": "Acinar\nReg$^{+}$", "Adipocyte": "Adipocyte",
              "Unresolved / low-information": "Unresolved"}
STATE_ORDER = ["Acinar", "ANM", "NE", "Other"]     # acinar -> neuroendocrine states


def hallmark_sets() -> dict:
    return json.load(open(GENESETS / "hallmark_mouse_2024.1.json"))


def table(df: pd.DataFrame, name: str, index=False):
    df.to_csv(TABLES / f"{name}.tsv", sep="\t", index=index)


def downsample_rows(M, depth, rng):
    """Downsample each row of a CSR count matrix to <= depth UMIs (without replacement)."""
    M = M.tocsr(); out = M.copy().astype(np.int64)
    for i in range(M.shape[0]):
        s, e = M.indptr[i], M.indptr[i + 1]
        if M.data[s:e].sum() > depth:
            out.data[s:e] = rng.multivariate_hypergeometric(M.data[s:e].astype(np.int64), depth)
    out.eliminate_zeros()
    return out


def soup_vector(sample, sym):
    """SoupX ambient profile of a sample as a probability vector over `sym`."""
    d = pd.read_csv(SN_ROOT / "soupx" / sample / "soup_profile.csv").set_index("gene")["est"]
    v = d.reindex(sym).fillna(0).values
    return v / v.sum()
