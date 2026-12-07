rule alignment:
    input:
        reference="data/reference/s288c.fa",
        r1="results/qc/fastp/{sample}_R1.clean.fastq.gz",
        r2="results/qc/fastp/{sample}_R2.clean.fastq.gz",
    output:
        bam="results/alignment/{sample}.aligned.bam",
        bai="results/alignment/{sample}.aligned.bam.bai",
    log:
        "logs/alignment/{sample}.bwa.log"
    threads: 4
    conda:
        "../../environments/alignment.yaml"
    params:
        sample_id="{wildcards.sample}",
        run_accession="REPLACE_WITH_REAL_RUN_ACCESSION",
        platform="{config[samples][platform] if 'platform' in config[samples] else 'ILLUMINA'}",
    shell:
        "python scripts/run_alignment.py {input.reference} {input.r1} {input.r2} "
        "{params.sample_id} {params.run_accession} {params.platform} {output.bam} "
        "--threads {threads} > {log} 2>&1"
