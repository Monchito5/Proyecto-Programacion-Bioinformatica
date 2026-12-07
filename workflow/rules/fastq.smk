rule download_fastq:
    input:
        manifest="config/samples.tsv"
    output:
        r1="data/raw/fastq/{sample}_R1.fastq.gz",
        r2="data/raw/fastq/{sample}_R2.fastq.gz",
    log:
        "logs/fastq/{sample}.download.log"
    threads: 1
    conda:
        "../../environments/workflow.yaml"
    shell:
        "python scripts/download_ena_fastq.py {input.manifest} data/raw/fastq --sample {wildcards.sample} > {log} 2>&1"
