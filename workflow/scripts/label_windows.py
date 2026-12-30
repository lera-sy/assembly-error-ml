#!/usr/bin/env python3
"""Truth labels for fixed windows of an assembly haplotype, in ASSEMBLY coordinates.

Differences come from `paftools.js call -l 10000 -L 10000 -q 5 -f REF` (the method validated in
hifiasm-vs-truth): variants only where exactly one alignment of >= 10 kb covers the truth.
paftools writes each variant's assembly position (INFO QNAME, QSTART), so no own CIGAR walking.

Per assembly contig, the *matched* truth haplotype is the one with fewer substitutions per
matching base (het SNVs separate the parents; indels and extra sequence are ignored for this);
only calls against the matched truth are counted. A call is a *phasing difference* when
the assembly carries exactly the other parent's allele:
  SNV    same truth position, REF and ALT as a heterozygous site (paftools call of the other
         truth haplotype against this one: --hets)
  indel  a heterozygous indel of the same signed length within --indel-slack bp in the truth
otherwise it is an *error*. Coverage-type columns come from the PAF:

  aligned_bp      bases aligned (primary) to the matched truth
  unaligned_bp    bases aligned to neither truth haplotype
  dup_bp          bases whose matched-truth position is also hit by another alignment of this
                  haplotype (false duplication, incl. the other parent's copy left in)
  multi_bp        bases covered by >= 2 primary alignments to the matched truth
  issue_bp        bases aligned to the truth's low-confidence regions (--issues)
  scored_bp       bases in one long (>= 10 kb, MAPQ >= 5) alignment whose truth position is
                  hit only once: where paftools can call
  snv_err, snv_phase, indel_err, indel_phase
  indel5_err, indel5_phase       indels of >= 5 bp
  indel_bp_err, indel_bp_phase   total indel bases (a lost repeat allele: one 21 bp event)

Usage:
  label_windows.py --fai ASM.fai --paf paternal=P.paf.gz --paf maternal=M.paf.gz
      --calls paternal=P.vcf.gz --calls maternal=M.vcf.gz --hets paternal=HP.vcf.gz --hets maternal=HM.vcf.gz
      [--issues paternal=P.bed --issues maternal=M.bed] --window 10000 --label NAME --out OUT.tsv.gz
"""
import argparse
import bisect
import gzip
import sys
from collections import defaultdict


def op(path, mode="rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def kv(args, name):
    d = dict(x.split("=", 1) for x in (args or []))
    if name != "issues" and set(d) != {"paternal", "maternal"}:
        sys.exit(f"give --{name} paternal=... --{name} maternal=...")
    return d


class Aln:
    __slots__ = ("q", "qs", "qe", "strand", "t", "ts", "te", "matches", "blen", "mapq", "subs")

    def __init__(self, f):
        self.q, self.qs, self.qe, self.strand = f[0], int(f[2]), int(f[3]), f[4]
        self.t, self.ts, self.te = f[5], int(f[7]), int(f[8])
        self.matches, self.blen, self.mapq = int(f[9]), int(f[10]), int(f[11])
        cs = next((x for x in f[12:] if x.startswith("cs:Z:")), "")
        self.subs = cs.count("*")             # substitutions only: het SNVs separate the parents

    def t2q(self, t):
        frac = (t - self.ts) / max(1, self.te - self.ts)
        span = self.qe - self.qs
        return int(self.qs + frac * span) if self.strand == "+" else int(self.qe - frac * span)


def read_paf(path):
    out = defaultdict(list)
    with op(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if "tp:A:P" in f[12:]:
                out[f[0]].append(Aln(f))
    return out


def read_bed(path):
    iv = defaultdict(list)
    if path:
        with op(path) as fh:
            for line in fh:
                if line.strip() and not line.startswith(("#", "track")):
                    f = line.split("\t")
                    iv[f[0]].append((int(f[1]), int(f[2])))
    return {c: sorted(v) for c, v in iv.items()}


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def intersect(a, b):
    out, i, j = [], 0, 0
    while i < len(a) and j < len(b):
        s, e = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if s < e:
            out.append([s, e])
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return out


def subtract(a, b):
    out, j = [], 0
    for s, e in a:
        cur = s
        while j < len(b) and b[j][1] <= cur:
            j += 1
        k = j
        while k < len(b) and b[k][0] < e:
            if b[k][0] > cur:
                out.append([cur, b[k][0]])
            cur = max(cur, b[k][1])
            k += 1
        if cur < e:
            out.append([cur, e])
    return out


def depth_intervals(iv):
    ev = sorted([(s, 1) for s, e in iv] + [(e, -1) for s, e in iv])
    one, many, d, last = [], [], 0, None
    for pos, x in ev:
        if last is not None and pos > last:
            if d == 1:
                one.append([last, pos])
            elif d >= 2:
                many.append([last, pos])
        d += x
        last = pos
    return merge(one), merge(many)


def target_depth2(alns):
    ev = defaultdict(list)
    for a in alns:
        ev[a.t] += [(a.ts, 1), (a.te, -1)]
    out = defaultdict(list)
    for t, e in ev.items():
        d, start = 0, None
        for pos, x in sorted(e):
            d += x
            if d >= 2 and start is None:
                start = pos
            elif d < 2 and start is not None:
                if pos > start:
                    out[t].append((start, pos))
                start = None
    return out


def project(a, tiv):
    res = []
    for s, e in tiv.get(a.t, []):
        s, e = max(s, a.ts), min(e, a.te)
        if s < e:
            q1, q2 = sorted((a.t2q(s), a.t2q(e)))
            res.append((q1, q2))
    return res


def add_interval(arr, s, e, w):
    while s < e:
        k = s // w
        nxt = min(e, (k + 1) * w)
        arr[k] += nxt - s
        s = nxt


def read_vcf(path):
    """paftools call VCF: (chrom, pos, ref, alt, qname, qstart 0-based)"""
    with op(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
            yield f[0], int(f[1]), f[3], f[4], info.get("QNAME"), int(info.get("QSTART", 0)) - 1


def read_hets(path):
    snv, ind = set(), defaultdict(list)
    for c, p, r, a, _, _ in read_vcf(path):
        if len(r) == 1 and len(a) == 1:
            snv.add((c, p, r, a))
        else:
            ind[c].append((p, len(a) - len(r)))
    for c in ind:
        ind[c].sort()
    return snv, ind


def main(a):
    lengths = {}
    with open(a.fai) as fh:
        for line in fh:
            f = line.split("\t")
            lengths[f[0]] = int(f[1])
    pafs, calls, hets_p = kv(a.paf, "paf"), kv(a.calls, "calls"), kv(a.hets, "hets")
    issues = {k: read_bed(v) for k, v in kv(a.issues, "issues").items()}
    aln = {k: read_paf(v) for k, v in pafs.items()}
    hets = {k: read_hets(v) for k, v in hets_p.items()}

    # matched truth = the one with fewer SUBSTITUTIONS per matching base. Not "more matching
    # bases" or "higher identity": both flip when one truth has extra sequence (an insertion or
    # a longer alignment), and a flipped contig turns every het site into a fake phasing swap.
    # Het SNVs are what separate the parents, so substitution density decides.
    matched = {}
    for c in lengths:
        dens = {}
        for k in aln:
            xs = aln[k].get(c, [])
            m = sum(x.matches for x in xs)
            if m >= a.min_match_bp:
                dens[k] = sum(x.subs for x in xs) / m
        matched[c] = min(dens, key=dens.get) if dens else None
    # truth positions hit by >= 2 alignments of this haplotype, whatever contig they come from
    dup_all = {k: target_depth2([x for xs in aln[k].values() for x in xs]) for k in aln}

    W = a.window
    cols = ["aligned_bp", "unaligned_bp", "dup_bp", "multi_bp", "issue_bp", "scored_bp",
            "snv_err", "snv_phase", "indel_err", "indel_phase", "indel5_err", "indel5_phase",
            "indel_bp_err", "indel_bp_phase"]
    cnt = {c: {x: [0] * ((L + W - 1) // W) for x in cols} for c, L in lengths.items()}

    for c, L in lengths.items():
        mt = matched[c]
        k = cnt[c]
        if mt is None:
            add_interval(k["unaligned_bp"], 0, L, W)
            continue
        other = "maternal" if mt == "paternal" else "paternal"
        m_alns, o_alns = aln[mt].get(c, []), aln[other].get(c, [])
        m_cov = merge([(x.qs, x.qe) for x in m_alns])
        for s, e in m_cov:
            add_interval(k["aligned_bp"], s, e, W)
        pos = 0
        for s, e in merge(m_cov + [[x.qs, x.qe] for x in o_alns]) + [[L, L]]:
            add_interval(k["unaligned_bp"], pos, s, W)
            pos = max(pos, e)
        m_one, m_many = depth_intervals([(x.qs, x.qe) for x in m_alns])
        for s, e in m_many:
            add_interval(k["multi_bp"], s, e, W)
        long_ = merge([(x.qs, x.qe) for x in m_alns if x.blen >= a.min_aln and x.mapq >= a.min_mapq])
        dup_q = merge([iv for x in m_alns for iv in project(x, dup_all[mt])])
        for s, e in dup_q:
            add_interval(k["dup_bp"], s, e, W)
        for s, e in subtract(intersect(m_one, long_), dup_q):
            add_interval(k["scored_bp"], s, e, W)
        for s, e in merge([iv for x in m_alns for iv in project(x, issues.get(mt, {}))]):
            add_interval(k["issue_bp"], s, e, W)
    for c, L in lengths.items():
        for x in cols:
            if x.endswith("_bp") and not x.startswith("indel_bp"):
                arr = cnt[c][x]
                for i in range(len(arr)):
                    arr[i] = min(arr[i], min(L, (i + 1) * W) - i * W)

    for truth in ("paternal", "maternal"):
        snv, ind = hets[truth]
        for chrom, p, ref, alt, qn, q in read_vcf(calls[truth]):
            if qn not in lengths or matched[qn] != truth or q < 0:
                continue
            k = cnt[qn]
            i = min(q // W, len(k["snv_err"]) - 1)
            if len(ref) == 1 and len(alt) == 1:
                k["snv_phase" if (chrom, p, ref, alt) in snv else "snv_err"][i] += 1
                continue
            ln = len(alt) - len(ref)
            hs = ind.get(chrom, [])
            j = bisect.bisect_left(hs, (p - a.indel_slack, -10 ** 9))
            ph = False
            while j < len(hs) and hs[j][0] <= p + a.indel_slack:
                if hs[j][1] == ln:
                    ph = True
                    break
                j += 1
            kind = "phase" if ph else "err"
            k["indel_" + kind][i] += 1
            k["indel_bp_" + kind][i] += abs(ln)
            if abs(ln) >= a.long_indel:
                k["indel5_" + kind][i] += 1

    with gzip.open(a.out, "wt") as fh:
        fh.write("\t".join(["label", "contig", "start", "end", "matched_truth"] + cols) + "\n")
        for c, L in lengths.items():
            for i in range((L + W - 1) // W):
                fh.write("\t".join([a.label, c, str(i * W), str(min(L, (i + 1) * W)), matched[c] or "none"]
                                   + [str(cnt[c][x][i]) for x in cols]) + "\n")
    return 0


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--fai", required=True)
    p.add_argument("--paf", action="append", required=True)
    p.add_argument("--calls", action="append", required=True)
    p.add_argument("--hets", action="append", required=True)
    p.add_argument("--issues", action="append")
    p.add_argument("--window", type=int, default=10000)
    p.add_argument("--min-aln", type=int, default=10000)
    p.add_argument("--min-mapq", type=int, default=5)
    p.add_argument("--min-match-bp", type=int, default=1000)
    p.add_argument("--long-indel", type=int, default=5)
    p.add_argument("--indel-slack", type=int, default=100)   # repeats: placement may differ
    p.add_argument("--label", required=True)
    p.add_argument("--out", required=True)
    sys.exit(main(p.parse_args()))
