from pathlib import Path
import yaml
import pandas as pd

configfile: "config/config.yaml"

MODE = config.get("mode", "simulation")
if MODE not in {"simulation", "real"}:
    raise ValueError(
        f"Invalid config['mode']={MODE!r}; expected 'simulation' or 'real'."
    )

if MODE == "simulation":
    MANIFEST = config["simulation"]["manifest"]
    FASTQ_DIR = "data/simulated/fastq"
    REF_FASTA = "data/simulated/reference/sim_genome.fa"
    REF_GFF3 = "data/simulated/reference/sim_genome.gff3"
    GENO_PREFIX = "data/simulated/published_variants/sim_population"
    MAPPING = "data/simulated/metadata/sample_id_mapping.tsv"
    PHENO_FILE = "data/simulated/phenotypes/phenotypes.tsv"
    SNPEFF_GENOME = config["simulation"]["snpeff_genome"]
    SNPEFF_CONFIG = "data/simulated/snpeff/snpEff.config"
    SNPEFF_DATA_DIR = "data/simulated/snpeff/data"
else:
    MANIFEST = config["samples"]["manifest"]
    FASTQ_DIR = "data/raw/fastq"
    REF_FASTA = config["reference"]["fasta"]
    REF_GFF3 = config["reference"]["gff3"]
    GENO_PREFIX = config["population"]["plink_prefix"]
    MAPPING = config["samples"]["mapping"]
    with open("config/phenotype_config.yaml", encoding="utf-8") as _fh:
        _pheno_cfg = yaml.safe_load(_fh)
    PHENO_FILE = _pheno_cfg["phenotype"]["source_file"]
    SNPEFF_GENOME = config["annotation"]["snpeff_genome"]
    SNPEFF_CONFIG = ""
    SNPEFF_DATA_DIR = ""

PHENO_COL = config["gwas"]["phenotype_column"]

sample_table = pd.read_csv(
    MANIFEST, sep="\t", dtype=str
).set_index("sample_id", verify_integrity=True)
SAMPLES = sample_table.index.tolist() if not sample_table.empty else []

include: "workflow/rules/samples.smk"
if MODE == "simulation":
    include: "workflow/rules/simulation.smk"
else:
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
        expand(f"{FASTQ_DIR}/{{sample}}_R1.fastq.gz", sample=SAMPLES),
        expand(f"{FASTQ_DIR}/{{sample}}_R2.fastq.gz", sample=SAMPLES),
        f"{REF_FASTA}.fai",
        expand("results/qc/fastp/{sample}.fastp.html", sample=SAMPLES),
        expand("results/qc/fastp/{sample}.fastp.json", sample=SAMPLES),
        expand("results/alignment/{sample}.sorted.bam.bai", sample=SAMPLES),
        expand("results/alignment/{sample}.flagstat.txt", sample=SAMPLES),
        expand("results/alignment/{sample}.coverage.tsv", sample=SAMPLES),
        "results/variants/variants.raw.vcf.gz",
        "results/variants/variants.raw.vcf.gz.tbi",
        "results/variants/variants.filtered.vcf.gz",
        "results/variants/variants.filtered.vcf.gz.tbi",
        "results/variants/filtering_statistics.tsv",
        "results/annotation/variants.annotated.vcf.gz",
        "results/annotation/variants.annotated.vcf.gz.tbi",
        "results/annotation/variant_annotations.tsv",
        "results/population/genotypes.snps.bed",
        "results/population/genotypes.snps.bim",
        "results/population/genotypes.snps.fam",
        "results/population/published_genotypes_validation.tsv",
        "results/population/genotypes.qc.bed",
        "results/population/genotypes.qc.bim",
        "results/population/genotypes.qc.fam",
        "results/population/genotypes.qc.pca.eigenvec",
        "results/population/genotypes.qc.pca.eigenval",
        "results/matching/matched_samples.tsv",
        "results/matching/excluded_samples.tsv",
        "results/matching/phenotypes.plink.tsv",
        "results/matching/covariates.plink.tsv",
        "results/matching/sample_matching_report.tsv",
        f"results/gwas/gwas.{PHENO_COL}.glm.linear",
        "results/gwas/gwas_summary.tsv",
        "results/gwas/significant_hits.tsv",
        "results/figures/fig1_variantes_filtrado.png",
        "results/figures/fig2_consecuencias_funcionales.png",
        "results/figures/fig3_pca.png",
        "results/figures/fig4_manhattan.png",
        "results/figures/fig5_qq.png",
        "results/figures/fig6_genotipo_fenotipo.png",
        "results/report/final_summary.md",
        *(
            [
                "data/simulated/truth/branch_a_variants.tsv",
                "data/simulated/truth/causal_variants.tsv",
            ]
            if MODE == "simulation"
            else []
        ),
