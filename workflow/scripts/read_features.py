#!/usr/bin/env python3
"""Per-window read-alignment features from a BAM of reads mapped to an assembly.

One pass over all alignments (secondary alignments skipped). Per window of each contig:
  n_start      alignments (primary + supplementary) starting in the window
  n_supp       supplementary alignments starting in the window (split reads)
  n_mapq0      alignments starting in the window with MAPQ 0
  mapq_sum     sum of MAPQ of those alignments (mean = mapq_sum / n_start)
  clip_events  long clips (>= --min-clip bp, soft or hard) whose clip point is in the window
  nm_sum       edit distance (NM) of alignments starting in the window
  aln_bp       aligned reference bases of those alignments (NM rate = nm_sum / aln_bp)

Usage: read_features.py --bam X.bam --window 10000 --out OUT.tsv.gz [--min-clip 500]
"""
import argparse
import gzip
import sys

import pysam

COLS = ["n_start", "n_supp", "n_mapq0", "mapq_sum", "clip_events", "nm_sum", "aln_bp"]


def main(a):
    bam = pysam.AlignmentFile(a.bam, "rb")
    W = a.window
    with gzip.open(a.out, "wt") as out:
        out.write("\t".join(["contig", "start", "end"] + COLS) + "\n")
        for ctg, L in zip(bam.references, bam.lengths):
            n = (L + W - 1) // W
            c = {k: [0] * n for k in COLS}
            for r in bam.fetch(ctg):
                if r.is_unmapped or r.is_secondary:
                    continue
                s, e = r.reference_start, r.reference_end or r.reference_start + 1
                i = min(s // W, n - 1)
                c["n_start"][i] += 1
                c["n_supp"][i] += r.is_supplementary
                c["n_mapq0"][i] += r.mapping_quality == 0
                c["mapq_sum"][i] += r.mapping_quality
                c["nm_sum"][i] += r.get_tag("NM") if r.has_tag("NM") else 0
                c["aln_bp"][i] += e - s
                cig = r.cigartuples or []
                if cig and cig[0][0] in (4, 5) and cig[0][1] >= a.min_clip:
                    c["clip_events"][i] += 1
                if cig and cig[-1][0] in (4, 5) and cig[-1][1] >= a.min_clip:
                    c["clip_events"][min((e - 1) // W, n - 1)] += 1
            for i in range(n):
                out.write("\t".join([ctg, str(i * W), str(min(L, (i + 1) * W))] +
                                    [str(c[k][i]) for k in COLS]) + "\n")
    return 0


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--bam", required=True)
    p.add_argument("--window", type=int, default=10000)
    p.add_argument("--min-clip", type=int, default=500)
    p.add_argument("--out", required=True)
    sys.exit(main(p.parse_args()))
