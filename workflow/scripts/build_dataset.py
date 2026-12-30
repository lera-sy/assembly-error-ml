#!/usr/bin/env python3
"""One table per assembly haplotype: truth labels + reference-free features per window.

Features (none uses the truth):
  sequence   gc, hp10 (homopolymers >= 10 bp, count), n_bp, contig_len, dist_end (to nearest
             contig end)
  depth      depth (mean, all alignments), depth_q20 (MAPQ >= 20), from mosdepth on the
             reads mapped to BOTH haplotypes; rel_depth = depth / genome-wide median depth
  reads      read_features.py columns, turned into rates per window
  variants   het_calls / homalt_calls / indel_calls: the assembly's own reads disagreeing
             with it (bcftools on the same alignments)
  kmers      asm_only_kmers: assembly k-mers absent from the reads (Merqury-style), per window

Contigs in the read-based inputs are named hap1#<contig> / hap2#<contig>.
Usage:
  build_dataset.py --labels L.tsv.gz --fasta HAP.fa.gz --hap hap1 --mosdepth A.regions.bed.gz
     --mosdepth-q20 B.regions.bed.gz --reads R.tsv.gz --vcf V.vcf.gz --kmers K.bed.gz --out OUT.tsv.gz
"""
import argparse
import gzip
import math
import re
import statistics
import sys
from collections import defaultdict


def op(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def by_window(path, hap, W, cols=None, value_col=3):
    """{(contig, window index): value or {col: value}} for rows of this haplotype."""
    out = {}
    pre = hap + "#"
    with op(path) as fh:
        header = None
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if cols is not None and header is None:
                header = f
                continue
            if not f[0].startswith(pre):
                continue
            key = (f[0][len(pre):], int(f[1]) // W)
            out[key] = ({k: float(v) for k, v in zip(header[3:], f[3:])} if cols is not None
                        else float(f[value_col]))
    return out


def vcf_counts(path, hap, W):
    cnt = defaultdict(lambda: [0, 0, 0])
    pre = hap + "#"
    with op(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 10)
            if not f[0].startswith(pre):
                continue
            key = (f[0][len(pre):], (int(f[1]) - 1) // W)
            gt = f[9].split(":")[0].replace("|", "/")
            if gt in ("0/1", "1/0", "1/2"):
                cnt[key][0] += 1
            elif gt == "1/1":
                cnt[key][1] += 1
            if any(len(x) != len(f[3]) for x in f[4].split(",")):
                cnt[key][2] += 1
    return cnt


def bed_bp(path, W):
    bp = defaultdict(int)
    with op(path) as fh:
        for line in fh:
            f = line.split("\t")
            c, s, e = f[0], int(f[1]), int(f[2])
            while s < e:
                k = s // W
                nxt = min(e, (k + 1) * W)
                bp[(c, k)] += nxt - s
                s = nxt
    return bp


def main(a):
    W = a.window
    seqf = {}
    name, chunks = None, []
    hp = re.compile(r"A{10,}|C{10,}|G{10,}|T{10,}")

    def flush():
        if name is None:
            return
        s = "".join(chunks).upper()
        L = len(s)
        for i in range(0, L, W):
            w = s[i:i + W]
            acgt = len(w) - w.count("N")
            seqf[(name, i // W)] = (
                (w.count("G") + w.count("C")) / acgt if acgt else 0.0,
                len(hp.findall(w)), w.count("N"), L, min(i, L - min(L, i + W)))

    with op(a.fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                flush()
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    flush()

    dep = by_window(a.mosdepth, a.hap, W)
    dq = by_window(a.mosdepth_q20, a.hap, W)
    med = statistics.median(v for v in dep.values() if v > 0) if dep else 1.0
    rd = by_window(a.reads, a.hap, W, cols=True)
    vc = vcf_counts(a.vcf, a.hap, W)
    km = bed_bp(a.kmers, W) if a.kmers else {}

    with op(a.labels) as fin, gzip.open(a.out, "wt") as out:
        hdr = fin.readline().rstrip("\n").split("\t")
        feats = ["gc", "hp10", "n_bp", "log_contig_len", "dist_end", "depth", "depth_q20", "rel_depth",
                 "frac_q0_depth", "starts", "supp_rate", "mapq0_rate", "mean_mapq", "clip_events",
                 "nm_rate", "het_calls", "homalt_calls", "indel_calls", "asm_only_kmer_bp",
                 "max_indel_reads", "max_indel_share", "max_indel_len"]
        out.write("\t".join(hdr + feats) + "\n")
        for line in fin:
            f = line.rstrip("\n").split("\t")
            key = (f[1], int(f[2]) // W)
            gc, hp10, nbp, clen, dend = seqf.get(key, (0, 0, 0, 1, 0))
            d, q = dep.get(key, 0.0), dq.get(key, 0.0)
            r = rd.get(key, {})
            st = r.get("n_start", 0.0)
            v = vc.get(key, [0, 0, 0])
            row = [f"{gc:.4f}", hp10, nbp, f"{math.log10(max(clen, 1)):.4f}", dend,
                   f"{d:.2f}", f"{q:.2f}", f"{d / med:.4f}", f"{(d - q) / d:.4f}" if d > 0 else "0",
                   int(st), f"{r.get('n_supp', 0) / st:.4f}" if st else "0",
                   f"{r.get('n_mapq0', 0) / st:.4f}" if st else "0",
                   f"{r.get('mapq_sum', 0) / st:.2f}" if st else "0", int(r.get("clip_events", 0)),
                   f"{r.get('nm_sum', 0) / r['aln_bp']:.6f}" if r.get("aln_bp") else "0",
                   v[0], v[1], v[2], km.get(key, 0),
                   int(r.get("max_indel_reads", 0)), f"{r.get('max_indel_share', 0):.4f}",
                   int(r.get("max_indel_len", 0))]
            out.write("\t".join(f + [str(x) for x in row]) + "\n")
    print(f"[info] median depth {med:.1f}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--labels", required=True)
    p.add_argument("--fasta", required=True)
    p.add_argument("--hap", required=True, choices=["hap1", "hap2"])
    p.add_argument("--mosdepth", required=True)
    p.add_argument("--mosdepth-q20", required=True)
    p.add_argument("--reads", required=True)
    p.add_argument("--vcf", required=True)
    p.add_argument("--kmers", default="")
    p.add_argument("--window", type=int, default=10000)
    p.add_argument("--out", required=True)
    sys.exit(main(p.parse_args()))
