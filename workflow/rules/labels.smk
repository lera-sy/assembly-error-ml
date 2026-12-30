"""Truth labels, in assembly coordinates."""


rule truth_issues:
    input:
        fa=f"{KEEP}/{{trio}}/{{ref}}.fa.gz",
        names=f"{KEEP}/{{trio}}/{{ref}}.names.tsv",
    output:
        f"{WORK}/truth/{{trio}}.{{ref}}.issues.bed",
    params:
        url=lambda w: config.get("truth_issues", {}).get(w.trio, ""),
        hap=lambda w: w.ref.upper(),
        tmp=lambda w: f"{WORK}/truth/{w.trio}.{w.ref}.official.bed",
    log:
        "logs/labels/{trio}_{ref}_issues.log",
    conda:
        "../envs/python.yaml"
    resources:
        runtime=60,
        mem_mb=16000,
    shell:
        r"""
        set -euo pipefail
        off=""
        if [ -n "{params.url}" ]; then
          curl -fsSL --retry 5 "{params.url}" -o {params.tmp} 2> {log}
          off="--official {params.tmp}"
        fi
        python -I workflow/scripts/truth_issues.py --fasta {input.fa} --names {input.names} \
            --hap {params.hap} $off --out {output} 2>> {log}
        rm -f {params.tmp}
        """


rule align_asm_to_truth:
    """Assembly haplotype (query) against one truth haplotype (target), with cs tags."""
    input:
        ref=f"{KEEP}/{{trio}}/{{ref}}.fa.gz",
        asm=f"{KEEP}/{{trio}}/{{mode}}.{{hap}}.fa.gz",
    output:
        f"{WORK}/truth/{{trio}}.{{mode}}.{{hap}}_vs_{{ref}}.paf.gz",
    log:
        "logs/labels/{trio}_{mode}_{hap}_vs_{ref}.log",
    conda:
        "../envs/align.yaml"
    resources:
        runtime=6 * 60,
        mem_mb=80000,
    threads: 32
    shell:
        "minimap2 -t {threads} -cx asm5 --cs {input.ref} {input.asm} 2> {log} | bgzip -@ 4 > {output}"


def _other(ref):
    return "maternal" if ref == "paternal" else "paternal"


rule call_vs_truth:
    """Differences of an assembly haplotype against one truth haplotype, with assembly
    positions (INFO QNAME/QSTART), as in hifiasm-vs-truth: -l 10000 -L 10000 -q 5."""
    input:
        paf=f"{WORK}/truth/{{trio}}.{{mode}}.{{hap}}_vs_{{ref}}.paf.gz",
        ref=f"{KEEP}/{{trio}}/{{ref}}.fa.gz",
    output:
        f"{WORK}/truth/{{trio}}.{{mode}}.{{hap}}_vs_{{ref}}.calls.vcf.gz",
    params:
        tmp=lambda w: f"{WORK}/truth/tmp_call_{w.trio}_{w.mode}_{w.hap}_{w.ref}",
    log:
        "logs/labels/{trio}_{mode}_{hap}_vs_{ref}_call.log",
    conda:
        "../envs/align.yaml"
    resources:
        runtime=2 * 60,
        mem_mb=32000,
    shell:
        r"""
        set -euo pipefail
        rm -rf {params.tmp} && mkdir -p {params.tmp}
        zcat {input.ref} > {params.tmp}/ref.fa
        zcat {input.paf} | sort -k6,6 -k8,8n -S 8G -T {params.tmp}           | paftools.js call -l 10000 -L 10000 -q 5 -f {params.tmp}/ref.fa - 2> {log} | bgzip > {output}
        rm -rf {params.tmp}
        """


rule truth_hets:
    """Heterozygous sites of the truth: the other truth haplotype called against this one."""
    input:
        target=f"{KEEP}/{{trio}}/{{ref}}.fa.gz",
        query=lambda w: f"{KEEP}/{w.trio}/{_other(w.ref)}.fa.gz",
    output:
        f"{WORK}/truth/{{trio}}.{{ref}}.hets.vcf.gz",
    params:
        tmp=lambda w: f"{WORK}/truth/tmp_hets_{w.trio}_{w.ref}",
    log:
        "logs/labels/{trio}_{ref}_hets.log",
    conda:
        "../envs/align.yaml"
    resources:
        runtime=10 * 60,
        mem_mb=80000,
    threads: 32
    shell:
        r"""
        set -euo pipefail
        rm -rf {params.tmp} && mkdir -p {params.tmp}
        zcat {input.target} > {params.tmp}/ref.fa
        minimap2 -t {threads} -cx asm5 --cs {params.tmp}/ref.fa {input.query} 2> {log}           | sort -k6,6 -k8,8n -S 16G -T {params.tmp}           | paftools.js call -l 10000 -L 10000 -q 5 -f {params.tmp}/ref.fa - 2>> {log} | bgzip > {output}
        rm -rf {params.tmp}
        """


rule label_windows:
    input:
        fai=f"{KEEP}/{{trio}}/{{mode}}.{{hap}}.fa.gz.fai",
        paf=expand(f"{WORK}/truth/{{{{trio}}}}.{{{{mode}}}}.{{{{hap}}}}_vs_{{ref}}.paf.gz", ref=REFS),
        calls=expand(f"{WORK}/truth/{{{{trio}}}}.{{{{mode}}}}.{{{{hap}}}}_vs_{{ref}}.calls.vcf.gz", ref=REFS),
        hets=expand(f"{WORK}/truth/{{{{trio}}}}.{{ref}}.hets.vcf.gz", ref=REFS),
        issues=expand(f"{WORK}/truth/{{{{trio}}}}.{{ref}}.issues.bed", ref=REFS),
    output:
        f"{WORK}/labels/{{trio}}.{{mode}}.{{hap}}.windows.tsv.gz",
    params:
        w=config["window"],
        args=lambda w, input: " ".join(
            f"--paf {r}={p} --calls {r}={c} --hets {r}={h} --issues {r}={i}"
            for r, p, c, h, i in zip(REFS, input.paf, input.calls, input.hets, input.issues)),
    log:
        "logs/labels/{trio}_{mode}_{hap}_windows.log",
    conda:
        "../envs/python.yaml"
    resources:
        runtime=2 * 60,
        mem_mb=32000,
    shell:
        "python -I workflow/scripts/label_windows.py --fai {input.fai} {params.args} "
        "--window {params.w} --label {wildcards.trio}:{wildcards.mode}:{wildcards.hap} --out {output} 2> {log}"
