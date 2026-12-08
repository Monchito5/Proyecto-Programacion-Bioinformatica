rule index_reference:
    input:
        fasta=REF_FASTA,
    output:
        fai=f"{REF_FASTA}.fai",
        bwt=f"{REF_FASTA}.bwt",
        amb=f"{REF_FASTA}.amb",
        ann=f"{REF_FASTA}.ann",
        pac=f"{REF_FASTA}.pac",
        sa=f"{REF_FASTA}.sa",
    log:
        "logs/prepare_reference/index_reference.log",
    threads: 1
    conda:
        "../../environments/alignment.yaml"
    shell:
        "samtools faidx {input.fasta} > {log} 2>&1 && "
        "bwa index {input.fasta} >> {log} 2>&1"


rule alignment:
    input:
        reference=REF_FASTA,
        fai=f"{REF_FASTA}.fai",
        bwt=f"{REF_FASTA}.bwt",
        amb=f"{REF_FASTA}.amb",
        ann=f"{REF_FASTA}.ann",
        pac=f"{REF_FASTA}.pac",
        sa=f"{REF_FASTA}.sa",
        r1="results/qc/fastp/{sample}_R1.clean.fastq.gz",
        r2="results/qc/fastp/{sample}_R2.clean.fastq.gz",
    output:
        bam="results/alignment/{sample}.aligned.bam",
        bai="results/alignment/{sample}.aligned.bam.bai",
    log:
        "logs/alignment/{sample}.bwa.log",
    threads: 4
    resources:
        mem_mb=600,
    conda:
        "../../environments/alignment.yaml"
    params:
        run_accession=lambda wc: sample_table.loc[wc.sample, "run_accession"],
        platform=lambda wc: sample_table.loc[wc.sample, "platform"],
    shell:
        "python -m scripts.run_alignment {input.reference} {input.r1} {input.r2} "
        "{wildcards.sample} {params.run_accession} {params.platform} {output.bam} "
        "--threads {threads} > {log} 2>&1"
