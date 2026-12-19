"""Build a STAR reference from a 10x Flex probe set: one 50 bp contig per included probe."""
import sys

probe_csv, fasta_out, gtf_out = sys.argv[1:4]
n_in = n_kept = 0
with open(probe_csv) as f, open(fasta_out, "w") as fa, open(gtf_out, "w") as gtf:
    for line in f:
        if line.startswith("#") or line.startswith("gene_id"):
            continue
        gene_id, seq, probe_id, included = line.rstrip("\n").split(",")[:4]
        n_in += 1
        if included.upper() != "TRUE":
            continue
        n_kept += 1
        _, gene_name, tag = probe_id.split("|")
        contig = f"{gene_id}_{tag}"
        fa.write(f">{contig}\n{seq}\n")
        attrs = f'gene_id "{gene_id}"; transcript_id "{contig}"; gene_name "{gene_name}"; gene_biotype "probe";'
        for feat in ("gene", "transcript", "exon"):
            gtf.write(f"{contig}\tflex_probes\t{feat}\t1\t{len(seq)}\t.\t+\t.\t{attrs}\n")
print(f"probes in set: {n_in}, included: {n_kept}", file=sys.stderr)
