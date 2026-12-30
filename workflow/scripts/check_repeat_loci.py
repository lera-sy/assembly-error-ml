#!/usr/bin/env python3
"""Disease-repeat loci as named test cases (from lera-sy/repeat-expansion-methylation).

1. For every locus in every assembly haplotype (config/repeat_loci.tsv), the window that holds
   it: its truth labels and its truth-free features.
2. Are windows with a lost allele (both haplotypes got the same repeat length although the reads
   show two) different from other repeat windows? Compared for mapq0_rate and
   max_indel_share: medians, and a permutation test on the difference of means.

Usage: check_repeat_loci.py --loci config/repeat_loci.tsv --dataset-dir DIR --out-windows W.tsv
           --out-test T.tsv [--perm 20000]
"""
import argparse
import csv
import gzip
import os
import random
import statistics
import sys

LABELS = ["matched_truth", "scored_bp", "dup_bp", "snv_err", "snv_phase", "indel_err", "indel_phase",
          "indel5_err", "indel5_phase", "indel_bp_err", "indel_bp_phase"]
FEATS = ["depth", "rel_depth", "mapq0_rate", "mean_mapq", "het_calls", "indel_calls",
         "max_indel_reads", "max_indel_share", "max_indel_len"]
TESTED = ["mapq0_rate", "max_indel_share"]


def read_loci(path):
    with open(path) as fh:
        rows = [l for l in fh if not l.startswith("#")]
    return list(csv.DictReader(rows, delimiter="\t"))


def perm_test(a, b, n, rng):
    obs = statistics.mean(a) - statistics.mean(b)
    pool, k, hits = a + b, len(a), 0
    for _ in range(n):
        rng.shuffle(pool)
        if abs(statistics.mean(pool[:k]) - statistics.mean(pool[k:])) >= abs(obs) - 1e-12:
            hits += 1
    return obs, (hits + 1) / (n + 1)


def main(a):
    loci = read_loci(a.loci)
    want = {}
    for r in loci:
        want.setdefault((r["trio"], r["mode"], r["hap"]), []).append(r)
    out_rows = []
    for (trio, mode, hap), rows in sorted(want.items()):
        path = os.path.join(a.dataset_dir, f"{trio}.{mode}.{hap}.tsv.gz")
        if not os.path.exists(path):
            print(f"[warn] missing {path}", file=sys.stderr)
            continue
        targets = {(r["contig"], int(r["position"])): r for r in rows}
        contigs = {c for c, _ in targets}
        with gzip.open(path, "rt") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            for w in rd:
                if w["contig"] not in contigs:
                    continue
                s, e = int(w["start"]), int(w["end"])
                for (c, p), r in targets.items():
                    if c == w["contig"] and s <= p < e:
                        out_rows.append({**{k: r[k] for k in ("trio", "mode", "hap", "locus", "lost", "held_out",
                                                             "contig", "position", "size_bp")},
                                         "window_start": s, **{k: w.get(k, "") for k in LABELS + FEATS}})
    cols = ["trio", "mode", "hap", "locus", "lost", "held_out", "contig", "position", "size_bp",
            "window_start"] + LABELS + FEATS
    with open(a.out_windows, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in out_rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    rng = random.Random(1)
    with open(a.out_test, "w") as fh:
        fh.write("group\tfeature\tn_lost\tn_other\tmedian_lost\tmedian_other\tmean_diff\tp_perm\n")
        for grp in ["all", "HG002", "KSA001"]:
            sub = [r for r in out_rows if grp == "all" or r["trio"] == grp]
            for f in TESTED:
                x = [float(r[f]) for r in sub if r["lost"] == "1" and r[f] != ""]
                y = [float(r[f]) for r in sub if r["lost"] == "0" and r[f] != ""]
                if len(x) < 2 or len(y) < 2:
                    continue
                d, p = perm_test(x, y, a.perm, rng)
                fh.write(f"{grp}\t{f}\t{len(x)}\t{len(y)}\t{statistics.median(x):.4f}\t"
                         f"{statistics.median(y):.4f}\t{d:.4f}\t{p:.4g}\n")
    print(f"[info] {len(out_rows)} of {len(loci)} locus windows found", file=sys.stderr)
    return 0


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--loci", required=True)
    p.add_argument("--dataset-dir", required=True)
    p.add_argument("--out-windows", required=True)
    p.add_argument("--out-test", required=True)
    p.add_argument("--perm", type=int, default=20000)
    sys.exit(main(p.parse_args()))
