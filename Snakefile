configfile: "config/config.yaml"

import pandas as pd

sample_table = pd.read_csv(
    config["samples"]["manifest"], sep="\t", dtype=str
)
SAMPLES = sample_table["sample_id"].tolist() if not sample_table.empty else []

def read_group_for(sample):
    row = sample_table.set_index("sample_id").loc[sample]
    return (r"@RG\tID:" + row["run_accession"] +
            r"\tSM:" + sample + r"\tPL:" + row["platform"])

include: "workflow/rules/samples.smk"
include: "workflow/rules/fastq.smk"
include: "workflow/rules/reference.smk"
include: "workflow/rules/read_qc.smk"
include: "workflow/rules/alignment.smk"
include: "workflow/rules/bam_processing.smk"
include: "workflow/rules/variants.smk"
include: "workflow/rules/filter_variants.smk"
include: "workflow/rules/annotate_variants.smk"
include: "workflow/rules/population.smk"
include: "workflow/rules/report.smk"

rule all:
    input:
        "results/samples/manifest.validado",
        expand("data/raw/fastq/{sample}_R1.fastq.gz", sample=SAMPLES),
        expand("data/raw/fastq/{sample}_R2.fastq.gz", sample=SAMPLES),
        "data/reference/s288c.fa.fai",
        expand("results/qc/fastp/{sample}.fastp.html", sample=SAMPLES),
        expand("results/qc/fastp/{sample}.fastp.json", sample=SAMPLES),
        expand("results/alignment/{sample}.sorted.bam.bai", sample=SAMPLES),
        expand("results/alignment/{sample}.flagstat.txt", sample=SAMPLES),
        expand("results/alignment/{sample}.coverage.tsv", sample=SAMPLES),
        "results/variants/variants.raw.vcf.gz",
        "results/variants/variants.filtered.vcf.gz",
        "results/variants/filtering_statistics.tsv",
        "results/annotation/variants.annotated.vcf.gz",
        "results/annotation/variant_annotations.tsv",
        "data/published_variants/1011GWASMatrix.bed",
        "data/published_variants/1011GWASMatrix.bim",
        "data/published_variants/1011GWASMatrix.fam",
        "results/population/1011GWASMatrix.qc.bed",
        "results/population/1011GWASMatrix.qc.bim",
        "results/population/1011GWASMatrix.qc.fam",
        "results/population/1011GWASMatrix.qc.pca.eigenvec",
        "results/population/1011GWASMatrix.qc.pca.eigenval",
        "results/matching/matched_samples.tsv",
        "results/matching/excluded_samples.tsv",
        "results/matching/phenotypes.plink.tsv",
        "results/matching/covariates.plink.tsv",
        "results/matching/sample_matching_report.tsv",
        "results/gwas/{config[gwas][phenotype_column]}.glm.linear",
        "results/report/final_summary.md",
