"""Library and per-sample QC for a shallow Flex run, plus a sequencing-depth projection for the formal run.

Depth projection: assume each cell's molecule pool is proportional to its reads (N_i = c * r_i), fit c per sample
from in-cell reads R and UMIs U (U / R = c * (1 - exp(-1 / c))), then project UMIs and saturation when every cell
gets k times more reads: u_i(k) = c * r_i * (1 - exp(-k / c)).
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

TARGETS = [5_000, 10_000, 20_000, 40_000]  # raw read pairs per cell

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--demux-report", required=True)
    ap.add_argument("--solo-root", required=True)
    ap.add_argument("--samples", required=True, help="comma list BCID=name, in order")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    demux = json.load(open(args.demux_report))
    total = demux["total_read_pairs"]
    samples = [tuple(x.split("=")) for x in args.samples.split(",")]
    assigned_mine = sum(demux["per_barcode"][bc] for bc, _ in samples)

    library = {
        "total_read_pairs": total,
        "pct_reads_with_flex_probe_structure": round(100 * demux["anchor_found"] / total, 2),
        "pct_reads_assigned_to_sample_barcodes": round(100 * assigned_mine / total, 2),
        "pct_reads_other_probe_barcodes": round(100 * (sum(demux["per_barcode"].values()) - assigned_mine) / total, 2),
        "pct_reads_unassigned": round(100 * demux["unassigned"] / total, 2),
    }

    rows, proj_rows, curves, ranks = [], [], {}, {}
    for bc, name in samples:
        solo = Path(args.solo_root) / name / "Solo.out/Gene"
        summ = read_summary(solo / "Summary.csv")
        cells = pd.read_csv(solo / "filtered/barcodes.tsv", header=None)[0]
        stats = pd.read_csv(solo / "CellReads.stats", sep="\t").set_index("CB").drop(index="CBnotInPasslist", errors="ignore")
        incell = stats.loc[stats.index.intersection(cells)]
        n_cells = len(cells)
        reads = demux["per_barcode"][bc]
        raw_per_cell = reads / n_cells
        rows.append({
            "sample": name, "probe_barcode": bc,
            "read_pairs": reads, "pct_of_library": round(100 * reads / total, 2),
            "pct_of_these_4_samples": round(100 * reads / assigned_mine, 2),
            "pct_valid_cell_barcode": round(100 * float(summ["Reads With Valid Barcodes"]), 2),
            "pct_reads_mapped_to_probe_set": round(100 * float(summ["Reads Mapped to Gene: Unique Gene"]), 2),
            "cells": n_cells,
            "mean_raw_read_pairs_per_cell": round(raw_per_cell),
            "pct_mapped_reads_in_cells": round(100 * float(summ["Fraction of Unique Reads in Cells"]), 2),
            "sequencing_saturation_pct": round(100 * float(summ["Sequencing Saturation"]), 2),
            "median_umis_per_cell": int(np.median(incell["nUMIunique"])),
            "median_genes_per_cell": int(np.median(incell["nGenesUnique"])),
            "total_genes_detected": int(summ["Total Gene Detected"]),
        })

        u = incell["nUMIunique"].values
        c = fit_c(incell["countedU"].sum(), u.sum())
        ks = np.geomspace(0.25, 60_000 / raw_per_cell, 60)
        curve = []
        for k in ks:
            uu, sat = project(u, c, k)
            curve.append((k * raw_per_cell, np.median(uu), sat))
        curves[name] = np.array(curve)
        for t in TARGETS:
            uu, sat = project(u, c, t / raw_per_cell)
            proj_rows.append({
                "sample": name, "target_raw_read_pairs_per_cell": t,
                "read_pairs_needed_for_sample": int(t * n_cells),
                "fold_vs_current": round(t / raw_per_cell, 2),
                "projected_saturation_pct": round(100 * sat, 1),
                "projected_median_umis_per_cell": int(np.median(uu)),
            })
        umis = np.sort(pd.read_csv(solo / "UMIperCellSorted.txt", header=None)[0].values)[::-1]
        ranks[name] = (umis, n_cells)

    qc = pd.DataFrame(rows)
    proj = pd.DataFrame(proj_rows)
    # total library depth so the most under-sequenced sample reaches the target, assuming the same read shares
    pool_rows = []
    for t in TARGETS:
        need = max(t * row["cells"] / (row["read_pairs"] / total) for row in rows)
        pool_rows.append({"target_raw_read_pairs_per_cell": t,
                          "total_library_read_pairs_needed_(all_samples_reach_target)": int(need),
                          "fold_vs_this_run": round(need / total, 2)})
    pool = pd.DataFrame(pool_rows)

    qc.to_csv(out / "qc_per_sample.csv", index=False)
    proj.to_csv(out / "depth_projection_per_sample.csv", index=False)
    pool.to_csv(out / "depth_projection_library.csv", index=False)
    json.dump(library, open(out / "qc_library.json", "w"), indent=1)

    # saturation and median UMI curves (one chart each, shared x)

    print(json.dumps(library, indent=1)); print(qc.T.to_string()); print(proj.to_string(index=False)); print(pool.to_string(index=False))


if __name__ == "__main__":
    main()
