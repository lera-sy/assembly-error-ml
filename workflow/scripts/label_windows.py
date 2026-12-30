#!/usr/bin/env python3
"""Truth labels for fixed windows of an assembly haplotype, in ASSEMBLY coordinates.

Inputs are the alignments of one assembly haplotype (query) to the two truth haplotypes
(targets), made with `minimap2 -cx asm5 --cs`. Only primary alignments (tp:A:P) are used.

Per assembly contig, the *matched* truth haplotype is the one with more matching bases;
the other one is the *other parent*. Like `paftools.js call -l 10000 -L 10000`, differences
are only scored at query bases covered by exactly ONE alignment (MAPQ >= --min-mapq, at least
--min-aln bp) to the truth in question, and whose truth position is hit by only one alignment
of the whole assembly haplotype (otherwise short, divergent alignments in satellites and duplications
turn random mismatches into fake phasing differences). For every window the script counts

  aligned_bp      bases aligned to the matched truth
  unaligned_bp    bases aligned to neither truth haplotype
  dup_bp          bases whose matched-truth position is also hit by another alignment of this
                  assembly haplotype (false duplication, incl. the other parent's copy left in);
                  both copies are marked
  issue_bp        bases aligned to a low-confidence region of the truth (--issues BEDs)
  snv_err         substitutions vs the matched truth that are NOT the other parent's base
  snv_phase       substitutions vs the matched truth where the other parent's alignment
                  shows a match: the assembly carries the other parent's base
  indel_err       indels vs the matched truth with no indel in the other parent within 5 bp
  indel_phase     indels vs the matched truth where the other parent matches there
                  (ambiguous in homopolymers; kept separate from SNVs)
  indel5_err/_phase    as indel_err/_phase, only indels of >= --long-indel bp (default 5)
  indel_bp_err/_phase  total indel bases (e.g. a lost repeat allele: one 21 bp event)
  scored_bp       bases where differences vs the matched truth were scored (single, long alignment)
  multi_bp        bases covered by >= 2 alignments to the matched truth (not scored)
  m_subs_all      all substitutions vs the matched truth, scored or not (divergence indicator)

Usage:
  label_windows.py --fai ASM.fa.gz.fai --paf paternal=P.paf.gz --paf maternal=M.paf.gz
      [--issues paternal=P.bed --issues maternal=M.bed] --window 10000 --label NAME --out OUT.tsv.gz
"""
import argparse
import bisect
import gzip
import re
import sys
from collections import defaultdict

CS_OP = re.compile(r"(:\d+|\*[a-zA-Z][a-zA-Z]|[+-][a-zA-Z]+)")


def op(path, mode="rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


class Aln:
    __slots__ = ("q", "qs", "qe", "strand", "t", "ts", "te", "matches", "mapq", "subs", "indels", "cs")

    def __init__(self, f):
        self.q, self.qs, self.qe, self.strand = f[0], int(f[2]), int(f[3]), f[4]
        self.t, self.ts, self.te = f[5], int(f[7]), int(f[8])
        self.matches = int(f[9])
        self.mapq = int(f[11])
        self.cs = next((x[5:] for x in f[12:] if x.startswith("cs:Z:")), None)
        if self.cs is None:
            raise SystemExit("PAF has no cs tag; align with minimap2 --cs")
        self.subs, self.indels = [], []

    def walk(self):
        """Query positions (0-based, forward strand of the query) of substitutions, and
        (position, signed length) of indels: + bases only in the assembly, - only in the truth."""
        t = self.ts
        fwd = self.strand == "+"
        q = self.qs if fwd else self.qe - 1
        step = 1 if fwd else -1
        for tok in CS_OP.findall(self.cs):
            c = tok[0]
            if c == ":":
                n = int(tok[1:])
                t += n
                q += step * n
            elif c == "*":
                self.subs.append(q)
                t += 1
                q += step
            elif c == "+":  # bases in the query only
                n = len(tok) - 1
                self.indels.append((q if fwd else q - n + 1, n))
                q += step * n
            else:  # '-' bases in the target only
                self.indels.append((q if fwd else q + 1, -(len(tok) - 1)))
                t += len(tok) - 1
        self.cs = None  # free memory

    def t2q(self, t):
        """Linear projection of a target position onto the query (good to ~bp at 10 kb scale)."""
        frac = (t - self.ts) / max(1, self.te - self.ts)
        span = self.qe - self.qs
        return int(self.qs + frac * span) if self.strand == "+" else int(self.qe - frac * span)


def read_paf(path):
    out = defaultdict(list)
    with op(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if "tp:A:P" not in f[12:]:
                continue
            a = Aln(f)
            a.walk()
            out[a.q].append(a)
    return out


def read_bed(path):
    iv = defaultdict(list)
    if path:
        with op(path) as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track")):
                    continue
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
    """merged intervals a minus merged intervals b"""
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


_STARTS = {}


def covered(merged, p):
    key = id(merged)
    st = _STARTS.get(key)
    if st is None or len(st) != len(merged):
        st = _STARTS[key] = [s for s, _ in merged]
    k = bisect.bisect_right(st, p) - 1
    return k >= 0 and p < merged[k][1]


def depth_intervals(iv):
    """(depth1, depth2plus) merged query intervals from a list of (s, e)."""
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
    """Target intervals covered by >= 2 alignments (per target sequence)."""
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
    """Query intervals of alignment a that align to the given target intervals."""
    res = []
    for s, e in tiv.get(a.t, []):
        s, e = max(s, a.ts), min(e, a.te)
        if s < e:
            q1, q2 = sorted((a.t2q(s), a.t2q(e)))
            res.append((q1, q2))
    return res


def add_interval(arr, s, e, w):
    """Add the bases of [s, e) to per-window counters arr."""
    while s < e:
        k = s // w
        nxt = min(e, (k + 1) * w)
        arr[k] += nxt - s
        s = nxt


def main(a):
    lengths = {}
    with open(a.fai) as fh:
        for line in fh:
            f = line.split("\t")
            lengths[f[0]] = int(f[1])
    pafs = dict(x.split("=", 1) for x in a.paf)
    if set(pafs) != {"paternal", "maternal"}:
        sys.exit("give --paf paternal=... --paf maternal=...")
    issues = {k: read_bed(v) for k, v in (x.split("=", 1) for x in (a.issues or []))}
    aln = {k: read_paf(v) for k, v in pafs.items()}

    # matched truth per contig, then false duplications among contigs matched to each truth
    matched = {}
    for c in lengths:
        m = {k: sum(x.matches for x in aln[k].get(c, [])) for k in aln}
        matched[c] = max(m, key=m.get) if max(m.values()) > 0 else None
    # Truth positions hit by >= 2 alignments of this assembly haplotype, whatever contig they
    # come from. A properly phased haplotype hits each truth locus once (in both truths), so
    # this marks duplications, including the other parent's copy left in this haplotype.
    # As in paftools call, differences there are not scored.
    dup_all = {k: target_depth2([x for xs in aln[k].values() for x in xs]) for k in aln}

    W = a.window
    cols = ["aligned_bp", "unaligned_bp", "dup_bp", "issue_bp", "snv_err", "snv_phase",
            "indel_err", "indel_phase", "scored_bp", "multi_bp", "m_subs_all",
            "indel5_err", "indel5_phase", "indel_bp_err", "indel_bp_phase"]
    with gzip.open(a.out, "wt") as fh:
        fh.write("\t".join(["label", "contig", "start", "end", "matched_truth"] + cols) + "\n")
        for c, L in lengths.items():
            n = (L + W - 1) // W
            cnt = {x: [0] * n for x in cols}
            mt = matched[c]
            if mt is not None:
                other = "maternal" if mt == "paternal" else "paternal"
                m_alns = aln[mt].get(c, [])
                o_alns = aln[other].get(c, [])
                o_cov = merge([(x.qs, x.qe) for x in o_alns])
                m_cov = merge([(x.qs, x.qe) for x in m_alns])
                # scorable: covered once, by a long alignment (as paftools call -l/-L)
                m_one, m_many = depth_intervals([(x.qs, x.qe) for x in m_alns])
                o_one, _ = depth_intervals([(x.qs, x.qe) for x in o_alns])
                good = lambda x: x.qe - x.qs >= a.min_aln and x.mapq >= a.min_mapq
                m_long = merge([(x.qs, x.qe) for x in m_alns if good(x)])
                o_long = merge([(x.qs, x.qe) for x in o_alns if good(x)])
                m_multi_t = merge([iv for x in m_alns for iv in project(x, dup_all[mt])])
                o_multi_t = merge([iv for x in o_alns for iv in project(x, dup_all[other])])
                m_ok = subtract(intersect(m_one, m_long), m_multi_t)
                o_ok = subtract(intersect(o_one, o_long), o_multi_t)
                o_subs = set(p for x in o_alns for p in x.subs)
                o_ind = sorted(p for x in o_alns for p, _ in x.indels)
                for s_, e_ in m_cov:
                    add_interval(cnt["aligned_bp"], s_, e_, W)
                for s_, e_ in m_ok:
                    add_interval(cnt["scored_bp"], s_, e_, W)
                for s_, e_ in m_many:
                    add_interval(cnt["multi_bp"], s_, e_, W)
                any_cov = merge(m_cov + o_cov)
                pos = 0
                for s_, e_ in any_cov + [[L, L]]:
                    add_interval(cnt["unaligned_bp"], pos, s_, W)
                    pos = max(pos, e_)
                for x in m_alns:
                    for s_, e_ in merge(project(x, dup_all[mt])):
                        add_interval(cnt["dup_bp"], s_, e_, W)
                    for s_, e_ in merge(project(x, issues.get(mt, {}))):
                        add_interval(cnt["issue_bp"], s_, e_, W)
                    for p in x.subs:
                        cnt["m_subs_all"][p // W] += 1
                        if not covered(m_ok, p):
                            continue
                        ph = covered(o_ok, p) and p not in o_subs
                        cnt["snv_phase" if ph else "snv_err"][p // W] += 1
                    for p, ln in x.indels:
                        if not covered(m_ok, p):
                            continue
                        k = bisect.bisect_left(o_ind, p - 5)
                        near = k < len(o_ind) and o_ind[k] <= p + 5
                        kind = "phase" if covered(o_ok, p) and not near else "err"
                        cnt["indel_" + kind][p // W] += 1
                        cnt["indel_bp_" + kind][p // W] += abs(ln)
                        if abs(ln) >= a.long_indel:
                            cnt["indel5_" + kind][p // W] += 1
            else:
                add_interval(cnt["unaligned_bp"], 0, L, W)
            for i in range(n):
                s, e = i * W, min(L, (i + 1) * W)
                fh.write("\t".join([a.label, c, str(s), str(e), mt or "none"]
                                   + [str(min(cnt[x][i], e - s)) if x.endswith("_bp") and not x.startswith("indel_bp")
                                      else str(cnt[x][i])
                                      for x in cols]) + "\n")
    return 0


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--fai", required=True)
    p.add_argument("--paf", action="append", required=True)
    p.add_argument("--issues", action="append")
    p.add_argument("--window", type=int, default=10000)
    p.add_argument("--min-aln", type=int, default=10000)
    p.add_argument("--min-mapq", type=int, default=5)
    p.add_argument("--long-indel", type=int, default=5)
    p.add_argument("--label", required=True)
    p.add_argument("--out", required=True)
    sys.exit(main(p.parse_args()))
