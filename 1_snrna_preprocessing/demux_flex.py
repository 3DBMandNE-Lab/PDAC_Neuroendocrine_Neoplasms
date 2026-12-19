"""Split a 10x Flex v1 library by probe barcode and trim reads for STARsolo.

R2 layout (CG000621 Table 8): probe insert (50 bp) - ACGCGGTTAGCACGTA - NN - probe BC (8) - CGGTCCTAGCAA
Each probe barcode ID has several sequence variants; these come from Cell Ranger's translation table
(probe-barcodes-fixed-rna-profiling-rna.txt: observed_seq, canonical_seq, BC_ID).
Outputs per sample: R1 = cell barcode (16) + UMI (12); R2 = probe insert.
"""
import argparse
import collections
import json
import subprocess
import sys

ANCHOR = "GCGGTTAGCACGTA"  # constant sequence minus its first 2 bases
DEFAULT_ANCHOR_POS = 52    # 0-based position of ANCHOR when the insert is exactly 50 bp


def load_bc_table(path):
    """Return [(variant_seq, BC_ID), ...] from a Cell Ranger probe barcode translation table."""
    with open(path) as fh:
        return [(f[0], f[2]) for f in (line.rstrip("\n").split("\t") for line in fh) if len(f) >= 3]


def one_mismatch_lookup(bcs):
    """Map every sequence within Hamming distance 1 of a barcode variant to its ID (ambiguous ones dropped)."""
    table, clashes = {}, set()
    for seq, bc_id in bcs:
        for i in range(len(seq)):
            for b in "ACGTN":
                var = seq[:i] + b + seq[i + 1:]
                if var in table and table[var] != bc_id:
                    clashes.add(var)
                table[var] = bc_id
    for var in clashes:
        del table[var]
    return table


def open_in(path):
    cmd = ["pigz", "-dc", path] if path.endswith(".gz") else ["cat", path]
    return subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)


def open_out(path):
    fh = open(path, "wb")
    p = subprocess.Popen(["pigz", "-p", "2", "-c"], stdin=subprocess.PIPE, stdout=fh, text=True, bufsize=1 << 20)
    return p, fh


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--r1", required=True)
    ap.add_argument("--r2", required=True)
    ap.add_argument("--bc-table", required=True, help="probe-barcodes-fixed-rna-profiling-rna.txt")
    ap.add_argument("--samples", required=True, help="comma list of BCID=sample_name")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--max-reads", type=int, default=0)
    args = ap.parse_args()

    samples = dict(s.split("=") for s in args.samples.split(","))
    bc_table = load_bc_table(args.bc_table)
    bc_ids = sorted({bc_id for _, bc_id in bc_table})
    lookup = one_mismatch_lookup(bc_table)

    outs = {}
    for bc_id, name in samples.items():
        outs[bc_id] = [open_out(f"{args.outdir}/{name}_S1_L001_R{r}_001.fastq.gz") for r in (1, 2)]

    p1, p2 = open_in(args.r1), open_in(args.r2)
    f1, f2 = p1.stdout, p2.stdout
    stats = collections.Counter()
    other_bcs = collections.Counter()
    n = 0
    while True:
        h1 = f1.readline()
        if not h1:
            break
        s1 = f1.readline().rstrip(); f1.readline(); q1 = f1.readline().rstrip()
        h2 = f2.readline(); s2 = f2.readline().rstrip(); f2.readline(); q2 = f2.readline().rstrip()
        n += 1
        if args.max_reads and n > args.max_reads:
            break
        if n % 10_000_000 == 0:
            print(f"{n:,} reads", file=sys.stderr, flush=True)

        p = s2.find(ANCHOR, 40, 75)
        if p == -1:
            stats["no_anchor"] += 1
            p = DEFAULT_ANCHOR_POS
        else:
            stats["anchor_found"] += 1
        ins_end = p - 2
        bc = s2[p + 16:p + 24]
        bc_id = lookup.get(bc)
        if bc_id is None:
            stats["unassigned"] += 1
            other_bcs[bc] += 1
            continue
        stats[bc_id] += 1
        if bc_id not in outs:
            continue
        name = h1.split(" ", 1)[0]
        o1, o2 = outs[bc_id]
        o1[0].stdin.write(f"{name}\n{s1[:28]}\n+\n{q1[:28]}\n")
        o2[0].stdin.write(f"{name}\n{s2[:ins_end]}\n+\n{q2[:ins_end]}\n")

    for pair in outs.values():
        for proc, fh in pair:
            proc.stdin.close(); proc.wait(); fh.close()
    p1.kill(); p2.kill()

    total = min(n, args.max_reads) if args.max_reads else n
    report = {
        "total_read_pairs": total,
        "per_barcode": {k: stats[k] for k in bc_ids},
        "per_barcode_pct": {k: round(100 * stats[k] / total, 3) for k in bc_ids},
        "unassigned": stats["unassigned"],
        "anchor_found": stats["anchor_found"],
        "no_anchor": stats["no_anchor"],
        "top_unassigned_8mers": other_bcs.most_common(30),
        "samples": samples,
    }
    with open(f"{args.outdir}/demux_report.json", "w") as fh:
        json.dump(report, fh, indent=1)
    print(json.dumps({k: v for k, v in report.items() if k != "top_unassigned_8mers"}, indent=1), file=sys.stderr)


if __name__ == "__main__":
    main()
