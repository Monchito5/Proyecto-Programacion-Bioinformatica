rule download_fastq:
    input:
        manifest=MANIFEST,
    output:
        r1=f"{FASTQ_DIR}/{{sample}}_R1.fastq.gz",
        r2=f"{FASTQ_DIR}/{{sample}}_R2.fastq.gz",
    log:
        "logs/fastq/{sample}.download.log",
    threads: 1
    conda:
        "../../environments/workflow.yaml"
    params:
        outdir=lambda wc, output: str(Path(output.r1).parent),
    shell:
        "python -m scripts.download_ena_fastq {input.manifest} {params.outdir} "
        "--sample {wildcards.sample} > {log} 2>&1"
