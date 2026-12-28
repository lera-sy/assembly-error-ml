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


rule label_windows:
    input:
        fai=f"{KEEP}/{{trio}}/{{mode}}.{{hap}}.fa.gz.fai",
        paf=expand(f"{WORK}/truth/{{{{trio}}}}.{{{{mode}}}}.{{{{hap}}}}_vs_{{ref}}.paf.gz", ref=REFS),
        issues=expand(f"{WORK}/truth/{{{{trio}}}}.{{ref}}.issues.bed", ref=REFS),
    output:
        f"{WORK}/labels/{{trio}}.{{mode}}.{{hap}}.windows.tsv.gz",
    params:
        w=config["window"],
        pafs=lambda w, input: " ".join(f"--paf {r}={p}" for r, p in zip(REFS, input.paf)),
        iss=lambda w, input: " ".join(f"--issues {r}={p}" for r, p in zip(REFS, input.issues)),
    log:
        "logs/labels/{trio}_{mode}_{hap}_windows.log",
    conda:
        "../envs/python.yaml"
    resources:
        runtime=2 * 60,
        mem_mb=32000,
    shell:
        "python -I workflow/scripts/label_windows.py --fai {input.fai} {params.pafs} {params.iss} "
        "--window {params.w} --label {wildcards.trio}:{wildcards.mode}:{wildcards.hap} --out {output} 2> {log}"
