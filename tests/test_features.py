"""read_features.py and build_dataset.py on a tiny hand-made BAM and inputs."""
import gzip
import re
import os
import subprocess
import sys

import pytest

pysam = pytest.importorskip("pysam")
S = os.path.join(os.path.dirname(__file__), "..", "workflow", "scripts")


def test_read_features_and_dataset(tmp_path):
    W = 1000
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"},
           "SQ": [{"SN": "hap1#c1", "LN": 3000}, {"SN": "hap2#c1", "LN": 2000}]}
    bam = str(tmp_path / "x.bam")
    with pysam.AlignmentFile(bam, "wb", header=hdr) as out:
        def add(name, tid, pos, cigar, mapq=60, nm=0, flag=0):
            r = pysam.AlignedSegment()
            r.query_name, r.reference_id, r.reference_start = name, tid, pos
            r.cigarstring, r.mapping_quality, r.flag = cigar, mapq, flag
            n = sum(int(x) for x in re.findall(r"(\d+)[MIS=X]", cigar))
            r.query_sequence = "A" * n
            r.query_qualities = pysam.qualitystring_to_array("I" * n)
            r.set_tag("NM", nm)
            out.write(r)
        add("r1", 0, 100, "800M", nm=4)
        add("r2", 0, 500, "600S400M", mapq=0)        # long left clip at 500 (window 0)
        add("r3", 0, 1200, "500M700S")               # long right clip at 1700 (window 1)
        add("r4", 0, 1300, "300M", flag=2048)        # supplementary
        add("r7", 0, 2000, "200M21D300M", mapq=0)   # same 21 bp deletion in two MAPQ-0 reads
        add("r8", 0, 2050, "150M21D300M", mapq=0)
        add("r5", 0, 2100, "300M", flag=256)         # secondary: ignored
        add("r9", 0, 2100, "100M8I300M")           # another indel, one read
        add("r6", 1, 50, "500M", mapq=20, nm=10)
    pysam.index(bam)
    rf = tmp_path / "reads.tsv.gz"
    subprocess.check_call([sys.executable, f"{S}/read_features.py", "--bam", bam, "--window", str(W),
                           "--out", str(rf)])
    rows = [l.split("\t") for l in gzip.open(rf, "rt").read().splitlines()]
    h = rows[0]
    d = {(r[0], r[1]): dict(zip(h, r)) for r in rows[1:]}
    w0, w1, w2 = d[("hap1#c1", "0")], d[("hap1#c1", "1000")], d[("hap1#c1", "2000")]
    assert (w0["n_start"], w0["n_mapq0"], w0["clip_events"], w0["nm_sum"]) == ("2", "1", "1", "4")
    assert (w1["n_start"], w1["n_supp"], w1["clip_events"]) == ("2", "1", "1")
    assert w2["n_start"] == "3"                                    # r7-r9; r5 (secondary) skipped
    assert (w2["max_indel_reads"], w2["max_indel_len"]) == ("2", "-21")
    assert float(w2["max_indel_share"]) == pytest.approx(2 / 3, rel=1e-3)

    # dataset for hap1: labels + the other inputs
    with gzip.open(tmp_path / "lab.tsv.gz", "wt") as f:
        f.write("label\tcontig\tstart\tend\tmatched_truth\taligned_bp\tunaligned_bp\tdup_bp\tissue_bp\t"
                "snv_err\tsnv_phase\tindel_err\tindel_phase\n")
        for i in range(3):
            f.write(f"t\tc1\t{i*W}\t{(i+1)*W}\tpaternal\t1000\t0\t0\t0\t{i}\t0\t0\t0\n")
    with gzip.open(tmp_path / "hap1.fa.gz", "wt") as f:
        f.write(">c1\n" + "GC" * 500 + "A" * 12 + "T" * 988 + "N" * 1000 + "\n")
    for q, vals in (("q0", (30, 40, 0)), ("q20", (25, 40, 0))):
        with gzip.open(tmp_path / f"{q}.bed.gz", "wt") as f:
            for i, v in enumerate(vals):
                f.write(f"hap1#c1\t{i*W}\t{(i+1)*W}\t{v}\nhap2#c1\t{i*W}\t{(i+1)*W}\t99\n")
    with gzip.open(tmp_path / "v.vcf.gz", "wt") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n")
        f.write("hap1#c1\t1500\t.\tA\tG\t50\t.\t.\tGT:AD\t0/1:5,5\n")
        f.write("hap1#c1\t1600\t.\tAT\tA\t50\t.\t.\tGT:AD\t1/1:0,9\n")
        f.write("hap2#c1\t100\t.\tA\tG\t50\t.\t.\tGT:AD\t0/1:5,5\n")
    with gzip.open(tmp_path / "k.bed.gz", "wt") as f:
        f.write("c1\t900\t1100\n")
    out = tmp_path / "ds.tsv.gz"
    subprocess.check_call([sys.executable, f"{S}/build_dataset.py", "--labels", str(tmp_path / "lab.tsv.gz"),
                           "--fasta", str(tmp_path / "hap1.fa.gz"), "--hap", "hap1",
                           "--mosdepth", str(tmp_path / "q0.bed.gz"), "--mosdepth-q20", str(tmp_path / "q20.bed.gz"),
                           "--reads", str(rf), "--vcf", str(tmp_path / "v.vcf.gz"), "--kmers", str(tmp_path / "k.bed.gz"),
                           "--window", str(W), "--out", str(out)])
    rows = [l.split("\t") for l in gzip.open(out, "rt").read().splitlines()]
    h = rows[0]
    r = [dict(zip(h, x)) for x in rows[1:]]
    assert float(r[0]["gc"]) == 1.0 and r[1]["hp10"] == "2" and r[2]["n_bp"] == "1000"
    assert float(r[1]["rel_depth"]) == pytest.approx(40 / 35, rel=1e-3)      # median of nonzero depths (30, 40)
    assert (r[1]["het_calls"], r[1]["homalt_calls"], r[1]["indel_calls"]) == ("1", "1", "1")
    assert r[0]["asm_only_kmer_bp"] == "100" and r[1]["asm_only_kmer_bp"] == "100"
    assert r[0]["dist_end"] == "0" and r[1]["dist_end"] == "1000"
