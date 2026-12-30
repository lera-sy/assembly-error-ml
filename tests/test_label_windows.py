"""Synthetic check of label_windows.py: known phasing swaps, errors, a reversed contig,
a duplicated segment and an unaligned piece, aligned for real with minimap2 (mappy) and
called with paftools.js (set PAFTOOLS="k8 /path/to/paftools.js"; skipped if absent)."""
import gzip
import os
import random
import shlex
import shutil
import subprocess
import sys

import pytest

mappy = pytest.importorskip("mappy")
HERE = os.path.dirname(__file__)
SCRIPT = os.path.join(HERE, "..", "workflow", "scripts", "label_windows.py")
COMP = str.maketrans("ACGT", "TGCA")
PAFTOOLS = os.environ.get("PAFTOOLS") or (shutil.which("paftools.js") or "")
if not PAFTOOLS:
    pytest.skip("paftools.js not available (set PAFTOOLS)", allow_module_level=True)


def paftools_call(tmp_path, name, ref_name, ref, paf_lines_):
    fa = tmp_path / f"{name}.ref.fa"
    fa.write_text(f">{ref_name}\n{ref}\n")
    paf = sorted(paf_lines_, key=lambda l: (l.split("\t")[5], int(l.split("\t")[7])))
    p = subprocess.run(shlex.split(PAFTOOLS) + ["call", "-l", "10000", "-L", "10000", "-f", str(fa), "-"],
                       input="\n".join(paf) + "\n", capture_output=True, text=True, check=True)
    out = tmp_path / f"{name}.vcf.gz"
    with gzip.open(out, "wt") as fh:
        fh.write(p.stdout)
    return out


def label(tmp_path, pat, mat, q):
    """align q to both truths, call, make hets from truth vs truth, run label_windows"""
    with open(tmp_path / "asm.fai", "w") as fh:
        for k, v in q.items():
            fh.write(f"{k}\t{len(v)}\t0\t0\t0\n")
    args = []
    truths = {"paternal": pat, "maternal": mat}
    for name, ref in truths.items():
        other = mat if name == "paternal" else pat
        lines = paf_lines("T_" + name, ref, q)
        with gzip.open(tmp_path / f"{name}.paf.gz", "wt") as fh:
            fh.write("\n".join(lines) + "\n")
        calls = paftools_call(tmp_path, f"calls_{name}", "T_" + name, ref, lines)
        hets = paftools_call(tmp_path, f"hets_{name}", "T_" + name, ref,
                             paf_lines("T_" + name, ref, {"other": other}))
        args += ["--paf", f"{name}={tmp_path / (name + '.paf.gz')}", "--calls", f"{name}={calls}",
                 "--hets", f"{name}={hets}"]
    out = tmp_path / "w.tsv.gz"
    subprocess.check_call([sys.executable, SCRIPT, "--fai", str(tmp_path / "asm.fai")] + args +
                          ["--window", "10000", "--label", "t", "--out", str(out)])
    rows = [l.rstrip("\n").split("\t") for l in gzip.open(out, "rt")]
    return [dict(zip(rows[0], r)) for r in rows[1:]]


def rc(s):
    return s.translate(COMP)[::-1]


def paf_lines(ref_name, ref, queries):
    al = mappy.Aligner(seq=ref, preset="asm5")
    out = []
    for qn, qs in queries.items():
        for h in al.map(qs, cs=True):
            tp = "tp:A:P" if h.is_primary else "tp:A:S"
            out.append("\t".join(map(str, [qn, len(qs), h.q_st, h.q_en, "+" if h.strand > 0 else "-",
                                           ref_name, len(ref), h.r_st, h.r_en, h.mlen, h.blen, h.mapq,
                                           tp, "cs:Z:" + h.cs])))
    return out


def run(tmp_path, rng):
    L = 200_000
    pat = "".join(rng.choice("ACGT") for _ in range(L))
    het = sorted(rng.sample(range(1000, L - 1000), 200))           # het SNVs, spaced
    mat = list(pat)
    for p in het:
        mat[p] = {"A": "C", "C": "G", "G": "T", "T": "A"}[pat[p]]
    mat = "".join(mat)
    # contig 1: paternal copy of [0,100k) with 10 het sites swapped to maternal (window 0-10k: 5 of them)
    # and 7 random errors at non-het positions
    c1 = list(pat[:100_000])
    swaps = [p for p in het if p < 10_000][:5] + [p for p in het if 50_000 <= p < 100_000][:5]
    for p in swaps:
        c1[p] = mat[p]
    errs = [p for p in rng.sample(range(20_000, 40_000), 50) if p not in het][:7]
    for p in errs:
        c1[p] = {"A": "G", "C": "T", "G": "A", "T": "C"}[c1[p]]
    c1 = "".join(c1)
    # contig 2: maternal copy of [100k,200k), reverse complemented, 3 random errors
    c2f = list(mat[100_000:])
    e2 = [p for p in rng.sample(range(10_000, 90_000), 50) if (p + 100_000) not in het][:3]
    for p in e2:
        c2f[p] = {"A": "G", "C": "T", "G": "A", "T": "C"}[c2f[p]]
    c2 = rc("".join(c2f))
    # contig 3: duplicate of paternal [60k,80k) plus 15 kb of junk
    # (it carries the MATERNAL base at its het sites: as a duplicate, it must not be scored)
    c3 = list(pat[60_000:80_000])
    for p in het:
        if 60_000 <= p < 80_000:
            c3[p - 60_000] = mat[p]
    c3 = "".join(c3) + "".join(rng.choice("ACGT") for _ in range(15_000))
    # contig 4: an 8 kb piece (shorter than --min-aln) with two het sites swapped: not scored
    c4 = list(pat[150_000:158_000])
    sw4 = [p for p in het if 150_000 <= p < 158_000][:2]
    for p in sw4:
        c4[p - 150_000] = mat[p]
    c4 = "".join(c4)
    q = {"c1": c1, "c2": c2, "c3": c3, "c4": c4}
    return label(tmp_path, pat, mat, q), swaps, errs, e2


def test_labels(tmp_path):
    rows, swaps, errs, e2 = run(tmp_path, random.Random(7))
    by = {}
    for r in rows:
        by.setdefault(r["contig"], []).append(r)
    s = lambda c, k: sum(int(r[k]) for r in by[c])
    assert {r["matched_truth"] for r in by["c1"]} == {"paternal"}
    assert {r["matched_truth"] for r in by["c2"]} == {"maternal"}
    # c1's [60k, 80k) is duplicated by c3, so differences there are not scored
    assert s("c1", "snv_phase") == len([p for p in swaps if not 60_000 <= p < 80_000])
    assert int(by["c1"][0]["snv_phase"]) == 5                       # the five swaps in window 0
    assert s("c1", "snv_err") == len([p for p in errs if not 60_000 <= p < 80_000])
    assert s("c2", "snv_err") == len(e2) and s("c2", "snv_phase") == 0   # reversed contig
    L2 = 100_000                                                    # positions land in the right windows
    want = sorted((L2 - 1 - p) // 10_000 for p in e2)
    got = sorted(i for i, r in enumerate(by["c2"]) for _ in range(int(r["snv_err"])))
    assert got == want
    assert s("c3", "unaligned_bp") >= 14_000                        # the junk tail
    assert s("c3", "dup_bp") >= 18_000                              # duplicated paternal segment
    assert s("c3", "snv_phase") == 0                                # duplicate copy: not scored
    assert s("c4", "snv_phase") == 0 and s("c4", "scored_bp") == 0   # short alignment: not scored
    assert 79_000 <= s("c1", "scored_bp") <= 81_000                  # all but the duplicated 20 kb
    assert s("c1", "dup_bp") >= 19_000                              # both copies are marked


def test_lost_repeat_allele(tmp_path):
    """HTT-like case: the paternal truth has 28 CAG, the maternal 35; the assembly's paternal
    haplotype carries 35 (the maternal allele). Expected: one 21 bp phasing indel."""
    rng = random.Random(11)
    R = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    left, right = R(15_000), R(15_000)
    pat = left + "CAG" * 28 + right
    mat_l, mat_r = list(left), list(right)
    hets = sorted(rng.sample(range(500, 14_500), 40))           # 40 het SNVs: clearly paternal overall
    for p in hets:
        mat_l[p] = {"A": "C", "C": "G", "G": "T", "T": "A"}[mat_l[p]]
    mat = "".join(mat_l) + "CAG" * 35 + "".join(mat_r)
    asm = left + "CAG" * 35 + right             # paternal backbone, maternal repeat length
    d = label(tmp_path, pat, mat, {"h1": asm})
    tot = lambda k: sum(int(r[k]) for r in d)
    assert {r["matched_truth"] for r in d} == {"paternal"}
    assert tot("indel_phase") == 1 and tot("indel_bp_phase") == 21 and tot("indel5_phase") == 1
    assert tot("indel_err") == 0 and tot("snv_phase") == 0
    assert int(d[1]["indel5_phase"]) == 1                          # in the window holding the repeat



def test_matched_by_identity_not_length(tmp_path):
    """A paternal contig that also contains 5 kb present only in the maternal truth: by matching
    bases it would look maternal, by identity it is paternal. Its het sites must not count."""
    rng = random.Random(5)
    R = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    a, extra, b = R(40_000), R(5_000), R(40_000)
    pat = a + b
    mat_a, mat_b = list(a), list(b)
    for p in rng.sample(range(1000, 39_000), 60):
        mat_a[p] = {"A": "C", "C": "G", "G": "T", "T": "A"}[mat_a[p]]
    mat = "".join(mat_a) + extra + "".join(mat_b)
    asm = a + extra + b                      # paternal alleles, plus the maternal-only insertion
    d = label(tmp_path, pat, mat, {"h1": asm})
    assert {r["matched_truth"] for r in d} == {"paternal"}
    assert sum(int(r["snv_phase"]) for r in d) == 0
