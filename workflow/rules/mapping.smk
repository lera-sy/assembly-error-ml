"""Child HiFi reads mapped to BOTH haplotypes of an assembly at once, so reads choose the
haplotype they fit best (as in the HPRC's read-based assembly QC). Contigs are renamed
hap1#<name> / hap2#<name>."""


rule dual_assembly:
    input:
        h1=f"{KEEP}/{{trio}}/{{mode}}.hap1.fa.gz",
        h2=f"{KEEP}/{{trio}}/{{mode}}.hap2.fa.gz",
    output:
        fa=f"{WORK}/dual/{{trio}}.{{mode}}.fa.gz",
        fai=f"{WORK}/dual/{{trio}}.{{mode}}.fa.gz.fai",
    conda:
        "../envs/align.yaml"
    resources:
        runtime=60,
        mem_mb=8000,
    threads: 4
    shell:
        r"""
        set -euo pipefail
        ( zcat {input.h1} | sed 's/^>/>hap1#/' ; zcat {input.h2} | sed 's/^>/>hap2#/' ) \
          | bgzip -@ {threads} > {output.fa}
        samtools faidx {output.fa}
        """


rule map_reads_to_assembly:
    input:
        fa=f"{WORK}/dual/{{trio}}.{{mode}}.fa.gz",
        reads=lambda w: P["reads"].format(trio=w.trio),
    output:
        bam=f"{BAM}/{{trio}}.{{mode}}.bam",
        bai=f"{BAM}/{{trio}}.{{mode}}.bam.bai",
    params:
        tmp=lambda w: f"{BAM}/tmp_{w.trio}_{w.mode}",
    log:
        "logs/mapping/{trio}_{mode}.log",
    conda:
        "../envs/align.yaml"
    resources:
        runtime=16 * 60,
        mem_mb=120000,
    threads: 48
    shell:
        r"""
        set -euo pipefail
        rm -rf {params.tmp} && mkdir -p {params.tmp}
        minimap2 -t {threads} -ax map-hifi --MD {input.fa} {input.reads} 2> {log} \
          | samtools sort -@ 8 -m 3G -T {params.tmp}/s -o {output.bam} - 2>> {log}
        samtools index -@ 8 {output.bam}
        rm -rf {params.tmp}
        """
