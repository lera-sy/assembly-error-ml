#!/usr/bin/env python3
"""Low-confidence regions of one truth haplotype, in its own (accession) coordinates.

  - every run of N, padded by --pad bp on each side
  - optionally, an official issue BED that uses chr-names such as chr1_PATERNAL, translated
    to accessions with the NCBI names.tsv (columns: genbank-seq-acc, chr-name, ...)

Usage: truth_issues.py --fasta REF.fa.gz --names names.tsv --hap PATERNAL [--official X.bed] --out OUT.bed
"""
import argparse
import gzip
import re
import sys


def op(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def main(a):
    iv, lengths = [], {}
    name, chunks = None, []

    def flush():
        if name is None:
            return
        seq = "".join(chunks).upper()
        lengths[name] = len(seq)
        for m in re.finditer(r"N+", seq):
            iv.append((name, max(0, m.start() - a.pad), min(len(seq), m.end() + a.pad)))

    with op(a.fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                flush()
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    flush()

    if a.official:
        acc = {}
        with open(a.names) as fh:
            next(fh)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                acc[f"chr{f[1]}_{a.hap}"] = f[0]
        n_in = n_kept = 0
        with op(a.official) as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track")):
                    continue
                f = line.split("\t")
                n_in += 1
                if f[0] in acc:
                    iv.append((acc[f[0]], int(f[1]), int(f[2])))
                    n_kept += 1
        print(f"[info] official issues: {n_kept} of {n_in} lines on this haplotype", file=sys.stderr)

    with open(a.out, "w") as out:
        for c, s, e in sorted(iv):
            out.write(f"{c}\t{s}\t{e}\n")
    return 0


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--fasta", required=True)
    p.add_argument("--names", required=True)
    p.add_argument("--hap", required=True, choices=["PATERNAL", "MATERNAL"])
    p.add_argument("--official", default="")
    p.add_argument("--pad", type=int, default=10000)
    p.add_argument("--out", required=True)
    sys.exit(main(p.parse_args()))
