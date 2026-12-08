rule bam_processing:
    input:
        bam="results/alignment/{sample}.aligned.bam",
    output:
        bam="results/alignment/{sample}.sorted.bam",
        bai="results/alignment/{sample}.sorted.bam.bai",
        flagstat="results/alignment/{sample}.flagstat.txt",
        coverage="results/alignment/{sample}.coverage.tsv",
    log:
        "logs/bam_processing/{sample}.bam.log",
    threads: 4
    resources:
        mem_mb=600,
    conda:
        "../../environments/alignment.yaml"
    shell:
        "python -m scripts.run_bam_processing {input.bam} {wildcards.sample} "
        "{output.bam} {output.bai} {output.flagstat} {output.coverage} "
        "--threads {threads} > {log} 2>&1"
