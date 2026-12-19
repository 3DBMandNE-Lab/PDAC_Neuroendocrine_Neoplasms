"""Shared cohort definition for the September 2026 data release.

Input: bulk_rnaseq/raw_counts.tsv of the data deposit
       (R write.table format: header lacks the row-name field, so pandas
       reads the first column as an unnamed row index and "Row.names" holds
       the Ensembl gene id). 23 samples, 55,487 genes, raw featureCounts.

Groups (metadata file Meta_data_KMC_KC_MC_IITMC_Control.txt):
  KC      n=6   PDAC, KrasG12D
  KMC     n=6   PDAC, KrasG12D + Rosa26DM-lsl-MYC
  MC      n=5   PanNET, Rosa26DM-lsl-MYC homozygous  (MC_3, MC_4, A9, MC_5, MC_6)
  HET_MC  n=2   Rosa26DM-lsl-MYC heterozygous
  Control n=4   S1-S4 (IITMC). Islet preparations, not whole pancreas:
                deconvolution puts them at 91-97% endocrine, 0% ductal,
                so they are an endocrine reference, not a normal-tissue one.

All 23 samples come from one quantification run, so every figure here is
built from this matrix alone; the earlier 16-sample matrix is not mixed in.
"""
import os
from pathlib import Path
import numpy as np, pandas as pd

REPO = Path(__file__).resolve().parents[1]
_DATA = Path(os.environ.get("MC_PANNEN_DATA", REPO.parent / "Zenodo")).resolve()
DATA = _DATA / "bulk_rnaseq"
COUNTS_FILE = DATA / "raw_counts.tsv"
META_FILE = DATA / "sample_metadata.tsv"
REF = DATA / "reference"                         # gene annotation and the mouse pancreas reference profiles
TABLES = Path(os.environ.get("MC_PANNEN_OUT", REPO / "output")).resolve() / "bulk_rnaseq"
TABLES.mkdir(parents=True, exist_ok=True)

# raw sample id -> display name
RENAME = {"A9_NathiyaS226_MC": "MC_A9", "HET_1_MC": "HET_1", "HET_2_MC": "HET_2"}
GROUP_RENAME = {"HET_MC": "MC_HET"}

# display order requested: KC, KMC, then MC homozygous as 3, 4, A9, 5, 6, then HET, then controls
ORDER = (["KC_1", "KC_2", "KC_3", "KC_4", "KC_5", "KC_6"]
         + ["KMC_5", "KMC_6", "KMC_7", "KMC_8", "KMC_9", "KMC_10"]
         + ["MC_3", "MC_4", "MC_A9", "MC_5", "MC_6"]
         + ["HET_1", "HET_2"]
         + ["S1", "S2", "S3", "S4"])
GROUP_ORDER = ["KC", "KMC", "MC", "MC_HET", "Control"]
GROUP = {"KC": "#4393C3", "KMC": "#E08214", "MC": "#1B7837",
         "MC_HET": "#C51B7D", "Control": "#8C8C8C"}
PRETTY_GROUP = {"KC": "KC", "KMC": "KMC", "MC": "MC (MYC hom.)",
                "MC_HET": "MC (MYC het.)", "Control": "Islet control"}
SEX = {"F": "#3F3F3F", "M": "#C4C4C4"}
CELL = {"alpha": "#D6604D", "beta": "#4393C3", "delta": "#1B7837", "gamma_PP": "#9970AB",
        "acinar": "#F4A582", "ductal": "#35978F", "stellate": "#8C6D31",
        "endothelial": "#E8C547", "immune": "#9E9E9E", "endocrine": "#D6604D"}
PRETTY_CELL = {"alpha": "α cell", "beta": "β cell", "delta": "δ cell", "gamma_PP": "γ / PP cell",
               "acinar": "Acinar", "ductal": "Ductal", "stellate": "Stellate",
               "endothelial": "Endothelial", "immune": "Immune", "endocrine": "Endocrine"}
MIN_SAMPLES_EXPRESSED = 4          # CPM > 1 in at least 4 samples, as in the first analysis

# Histological subgroups of the MC homozygous tumours, from the collaborator's
# pathology (somatostatinoma vs poorly differentiated). Not derivable from the
# metadata file, so it is defined here once and every script imports it.
MC_SUBGROUP = {"MC_3": "SST", "MC_4": "SST", "MC_A9": "SST", "MC_5": "NEC", "MC_6": "NEC"}
PRETTY_SUBGROUP = {"SST": "somatostatinoma", "NEC": "poorly differentiated"}


def subgroup_samples(sub: str) -> list[str]:
    return [s for s in ORDER if MC_SUBGROUP.get(s) == sub]


def load_meta() -> pd.DataFrame:
    m = pd.read_csv(META_FILE, sep="\t")
    m["sample"] = m["Sample"].map(lambda s: RENAME.get(s, s))
    m["group"] = m["Group"].map(lambda g: GROUP_RENAME.get(g, g))
    m = m.set_index("sample")
    if set(m.index) != set(ORDER):
        raise ValueError(f"metadata and ORDER disagree: only in metadata {sorted(set(m.index) - set(ORDER))}, "
                         f"only in ORDER {sorted(set(ORDER) - set(m.index))}")
    unknown = set(m["group"]) - set(GROUP_ORDER)
    if unknown:
        raise ValueError(f"groups not in GROUP_ORDER: {sorted(unknown)}")
    m = m.loc[ORDER]
    m["group"] = pd.Categorical(m["group"], GROUP_ORDER)
    return m[["Sample", "group"]].rename(columns={"Sample": "raw_id"})


def samples_in(group: str) -> list[str]:
    """Samples of one metadata group, in display order."""
    g = load_meta()["group"]
    return [s for s in ORDER if g[s] == group]


def load_counts() -> pd.DataFrame:
    c = pd.read_csv(COUNTS_FILE, sep="\t").set_index("Row.names")
    c.index.name = "gene_id"
    c = c.rename(columns=RENAME)
    missing = set(ORDER) - set(c.columns)
    if missing:
        raise ValueError(f"samples in ORDER but not in counts: {sorted(missing)}")
    return c[ORDER].astype(np.int64)


def cpm(counts: pd.DataFrame, log=False, prior=1.0) -> pd.DataFrame:
    out = counts.div(counts.sum(axis=0), axis=1) * 1e6
    return np.log2(out + prior) if log else out


def filter_counts(counts: pd.DataFrame) -> pd.DataFrame:
    keep = (cpm(counts) > 1).sum(axis=1) >= MIN_SAMPLES_EXPRESSED
    return counts[keep]


def median_of_ratios_lognorm(counts: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series]:
    """DESeq2 median-of-ratios: geometric mean over genes counted in every sample."""
    usable = (counts > 0).all(axis=1)
    logc = np.log(counts.loc[usable].astype(float))
    ratios = logc.sub(logc.mean(axis=1), axis=0)
    sf = np.exp(ratios.median(axis=0))
    return np.log2(counts.div(sf, axis=1) + 1), sf


def annotation() -> pd.DataFrame:
    return pd.read_csv(REF / "gene_annotation.tsv", sep="\t", index_col=0)


def symbol_matrix(frame: pd.DataFrame, how="sum") -> pd.DataFrame:
    """Collapse an Ensembl-indexed matrix to gene symbols."""
    ann = annotation()
    f = frame.copy()
    f.index = ann.reindex(f.index)["symbol"].astype(str).values
    g = f.groupby(level=0)
    return g.sum() if how == "sum" else g.max()


def infer_sex(lognorm_ensembl: pd.DataFrame) -> pd.Series:
    """Xist high and Y-linked genes low -> F; the rule used in the first analysis."""
    pos = (pd.read_csv(REF / "ensembl_positions.tsv", sep="\t", dtype=str)
             .dropna(subset=["symbol"]).drop_duplicates("symbol").set_index("symbol"))
    e = lognorm_ensembl
    xist = e.loc[pos.loc["Xist", "gene_id"]]
    ygenes = [pos.loc[g, "gene_id"] for g in ["Ddx3y", "Uty", "Kdm5d", "Eif2s3y"]]
    ychr = e.loc[[g for g in ygenes if g in e.index]].mean()
    return pd.Series(np.where((xist > 10) & (ychr < 5), "F", "M"), index=e.columns, name="sex")


def stars(p):
    return "****" if p < 1e-4 else "***" if p < 1e-3 else "**" if p < 1e-2 \
        else "*" if p < 0.05 else "ns"


def min_two_sided_p(n1, n2):
    """Smallest attainable exact two-sided Mann-Whitney p for complete separation."""
    from math import comb
    return 2.0 / comb(n1 + n2, n1)
