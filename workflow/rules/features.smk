"""Phase 2: reference-free features per 10 kb window (nothing here looks at the truth)."""

FEAT = f"{WORK}/features"


rule mosdepth:
    input:
        bam=f"{BAM}/{{trio}}.{{mode}}.bam",
        bai=f"{BAM}/{{trio}}.{{mode}}.bam.bai",
    output:
        all=f"{FEAT}/{{trio}}.{{mode}}.q0.regions.bed.gz",
        q20=f"{FEAT}/{{trio}}.{{mode}}.q20.regions.bed.gz",
    params:
        w=config["window"],
        p0=lambda w: f"{FEAT}/{w.trio}.{w.mode}.q0",
        p20=lambda w: f"{FEAT}/{w.trio}.{w.mode}.q20",
    conda:
        "../envs/features.yaml"
    resources:
        runtime=3 * 60,
        mem_mb=16000,
    threads: 4
    shell:
        r"""
        mosdepth -t {threads} -n --fast-mode --by {params.w} -Q 0 {params.p0} {input.bam}
        mosdepth -t {threads} -n --fast-mode --by {params.w} -Q 20 {params.p20} {input.bam}
        """


rule read_features:
    input:
        bam=f"{BAM}/{{trio}}.{{mode}}.bam",
        bai=f"{BAM}/{{trio}}.{{mode}}.bam.bai",
    output:
        f"{FEAT}/{{trio}}.{{mode}}.reads.tsv.gz",
    params:
        w=config["window"],
    log:
        "logs/features/{trio}_{mode}_reads.log",
    conda:
        "../envs/features.yaml"
    resources:
        runtime=8 * 60,
        mem_mb=8000,
    shell:
        "python -I workflow/scripts/read_features.py --bam {input.bam} --window {params.w} --out {output} 2> {log}"


rule call_variants:
    """Where the assembly's own reads disagree with it (per contig, in parallel)."""
    input:
        bam=f"{BAM}/{{trio}}.{{mode}}.bam",
        bai=f"{BAM}/{{trio}}.{{mode}}.bam.bai",
        fa=f"{WORK}/dual/{{trio}}.{{mode}}.fa.gz",
        fai=f"{WORK}/dual/{{trio}}.{{mode}}.fa.gz.fai",
    output:
        f"{FEAT}/{{trio}}.{{mode}}.calls.vcf.gz",
    params:
        tmp=lambda w: f"{FEAT}/tmp_calls_{w.trio}_{w.mode}",
    log:
        "logs/features/{trio}_{mode}_calls.log",
    conda:
        "../envs/features.yaml"
    resources:
        runtime=16 * 60,
        mem_mb=64000,
    threads: 32
    shell:
        r"""
        set -euo pipefail
        rm -rf {params.tmp} && mkdir -p {params.tmp}
        export BAM={input.bam} FA={input.fa} TMP={params.tmp}
        cut -f1 {input.fai} > {params.tmp}/contigs.txt
        awk '{{print NR"\t"$1}}' {params.tmp}/contigs.txt | xargs -P {threads} -L 1 bash -c \
          'bcftools mpileup -X pacbio-ccs -f "$FA" -r "$1" -a AD,DP -Ou "$BAM" 2>/dev/null \
             | bcftools call -mv -Oz -o "$TMP/$0.vcf.gz"' 2> {log}
        n=$(wc -l < {params.tmp}/contigs.txt); d=$(ls {params.tmp}/*.vcf.gz | wc -l)
        [ "$n" -eq "$d" ] || {{ echo "[error] $d of $n contigs called" >> {log}; exit 1; }}
        for i in $(seq 1 $n); do echo "{params.tmp}/$i.vcf.gz"; done > {params.tmp}/list.txt
        bcftools concat -f {params.tmp}/list.txt -Oz -o {output} 2>> {log}
        rm -rf {params.tmp}
        """


rule count_read_kmers:
    input:
        reads=lambda w: P["reads"].format(trio=w.trio),
    output:
        temp(directory(f"{WORK}/kmers/{{trio}}.reads.k21.meryl")),
    params:
        mem=lambda w, resources: int(resources.mem_mb / 1000 * 0.8),
    log:
        "logs/features/{trio}_read_kmers.log",
    conda:
        "../envs/meryl.yaml"
    resources:
        runtime=6 * 60,
        mem_mb=120000,
    threads: 32
    shell:
        "meryl count k=21 threads={threads} memory={params.mem} output {output} {input.reads} 2> {log}"


rule asm_only_kmers:
    """Assembly 21-mers never seen in the reads (Merqury's error k-mers), as merged regions."""
    input:
        fa=f"{KEEP}/{{trio}}/{{mode}}.{{hap}}.fa.gz",
        reads=f"{WORK}/kmers/{{trio}}.reads.k21.meryl",
    output:
        f"{FEAT}/{{trio}}.{{mode}}.{{hap}}.asm_only.bed.gz",
    params:
        tmp=lambda w: f"{WORK}/kmers/tmp_{w.trio}_{w.mode}_{w.hap}",
        mem=lambda w, resources: int(resources.mem_mb / 1000 * 0.8),
    log:
        "logs/features/{trio}_{mode}_{hap}_asm_only.log",
    conda:
        "../envs/meryl.yaml"
    resources:
        runtime=4 * 60,
        mem_mb=48000,
    threads: 16
    shell:
        r"""
        set -euo pipefail
        rm -rf {params.tmp} && mkdir -p {params.tmp}
        meryl count k=21 threads={threads} memory={params.mem} output {params.tmp}/asm.meryl {input.fa} 2> {log}
        meryl difference output {params.tmp}/only.meryl {params.tmp}/asm.meryl {input.reads} 2>> {log}
        meryl-lookup -bed -sequence {input.fa} -mers {params.tmp}/only.meryl 2>> {log} \
          | awk -F'\t' 'NF>=3 && $2 ~ /^[0-9]+$/ {{print $1"\t"$2"\t"$3}}' \
          | sort -k1,1 -k2,2n -S 4G -T {params.tmp} \
          | awk -F'\t' 'BEGIN{{OFS="\t"}} $1!=c || $2>e {{if(c!="")print c,s,e; c=$1;s=$2;e=$3; next}} $3>e{{e=$3}} END{{if(c!="")print c,s,e}}' \
          | gzip > {output}
        rm -rf {params.tmp}
        """


rule build_dataset:
    input:
        labels=f"{WORK}/labels/{{trio}}.{{mode}}.{{hap}}.windows.tsv.gz",
        fa=f"{KEEP}/{{trio}}/{{mode}}.{{hap}}.fa.gz",
        q0=f"{FEAT}/{{trio}}.{{mode}}.q0.regions.bed.gz",
        q20=f"{FEAT}/{{trio}}.{{mode}}.q20.regions.bed.gz",
        reads=f"{FEAT}/{{trio}}.{{mode}}.reads.tsv.gz",
        vcf=f"{FEAT}/{{trio}}.{{mode}}.calls.vcf.gz",
        kmers=f"{FEAT}/{{trio}}.{{mode}}.{{hap}}.asm_only.bed.gz",
    output:
        f"{WORK}/dataset/{{trio}}.{{mode}}.{{hap}}.tsv.gz",
    params:
        w=config["window"],
    log:
        "logs/features/{trio}_{mode}_{hap}_dataset.log",
    conda:
        "../envs/features.yaml"
    resources:
        runtime=2 * 60,
        mem_mb=24000,
    shell:
        "python -I workflow/scripts/build_dataset.py --labels {input.labels} --fasta {input.fa} --hap {wildcards.hap} "
        "--mosdepth {input.q0} --mosdepth-q20 {input.q20} --reads {input.reads} --vcf {input.vcf} "
        "--kmers {input.kmers} --window {params.w} --out {output} 2> {log}"


rule repeat_loci:
    """Disease-repeat loci from the repeat project as named test cases (never used in training)."""
    input:
        loci="config/repeat_loci.tsv",
        ds=expand(f"{WORK}/dataset/{{trio}}.{{mode}}.{{hap}}.tsv.gz", trio=TRIOS, mode=MODES, hap=HAPS),
    output:
        windows="results/repeat_loci/windows.tsv",
        test="results/repeat_loci/lost_allele_test.tsv",
    params:
        d=f"{WORK}/dataset",
    log:
        "logs/features/repeat_loci.log",
    conda:
        "../envs/python.yaml"
    resources:
        runtime=60,
        mem_mb=8000,
    shell:
        "python -I workflow/scripts/check_repeat_loci.py --loci {input.loci} --dataset-dir {params.d} "
        "--out-windows {output.windows} --out-test {output.test} 2> {log}"
