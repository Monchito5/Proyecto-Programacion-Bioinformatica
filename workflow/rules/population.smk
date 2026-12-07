rule prepare_published_genotypes:
    output:
        bed="data/published_variants/1011GWASMatrix.bed",
        bim="data/published_variants/1011GWASMatrix.bim",
        fam="data/published_variants/1011GWASMatrix.fam",
    log:
        "logs/population/prepare_published_genotypes.log"
    threads: 1
    conda:
        "../../environments/plink.yaml"
    params:
        prefix="data/published_variants/1011GWASMatrix",
        format="bed",
    shell:
        "python scripts/prepare_published_genotypes.py {params.prefix} --format {params.format} > {log} 2>&1"

rule population_qc:
    input:
        bed="data/published_variants/1011GWASMatrix.bed",
        bim="data/published_variants/1011GWASMatrix.bim",
        fam="data/published_variants/1011GWASMatrix.fam",
    output:
        bed="results/population/1011GWASMatrix.qc.bed",
        bim="results/population/1011GWASMatrix.qc.bim",
        fam="results/population/1011GWASMatrix.qc.fam",
    log:
        "logs/population/population_qc.log"
    threads: 4
    conda:
        "../../environments/plink.yaml"
    params:
        min_maf="{config[population][min_maf]}",
        max_sample_missing="{config[population][max_sample_missing]}",
        max_variant_missing="{config[population][max_variant_missing]}",
    shell:
        "python scripts/run_plink_qc.py data/published_variants/1011GWASMatrix results/population/1011GWASMatrix.qc "
        "--min-maf {params.min_maf} --max-sample-missing {params.max_sample_missing} --max-variant-missing {params.max_variant_missing} > {log} 2>&1"

rule pca:
    input:
        bed="results/population/1011GWASMatrix.qc.bed",
        bim="results/population/1011GWASMatrix.qc.bim",
        fam="results/population/1011GWASMatrix.qc.fam",
    output:
        eigenvec="results/population/1011GWASMatrix.qc.eigenvec",
        eigenval="results/population/1011GWASMatrix.qc.eigenval",
    log:
        "logs/population/pca.log"
    threads: 4
    conda:
        "../../environments/plink.yaml"
    params:
        pca_components="{config[population][pca_components]}",
        ld_window="50",
        ld_step="5",
        ld_r2="0.2",
    shell:
        "python scripts/run_pca.py results/population/1011GWASMatrix.qc results/population/1011GWASMatrix.qc.pca "
        "--pca-components {params.pca_components} --ld-window {params.ld_window} --ld-step {params.ld_step} --ld-r2 {params.ld_r2} > {log} 2>&1"

rule match_samples:
    input:
        mapping="config/sample_id_mapping.tsv",
        genotypes="results/population/1011GWASMatrix.qc.fam",
        phenotypes="data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz",
        pcs="results/population/1011GWASMatrix.qc.pca.eigenvec",
    output:
        matched="results/matching/matched_samples.tsv",
        excluded="results/matching/excluded_samples.tsv",
        phenotypes_plink="results/matching/phenotypes.plink.tsv",
        covariates_plink="results/matching/covariates.plink.tsv",
        report="results/matching/sample_matching_report.tsv",
    log:
        "logs/matching/match_samples.log"
    threads: 1
    conda:
        "../../environments/workflow.yaml"
    params:
        phenotype_column="{config[gwas][phenotype_column]}",
    shell:
        "python scripts/match_samples.py {input.mapping} {input.genotypes} {input.phenotypes} {input.pcs} "
        "{params.phenotype_column} {output.matched} {output.excluded} {output.phenotypes_plink} {output.covariates_plink} {output.report} > {log} 2>&1"

rule gwas:
    input:
        bed="results/population/1011GWASMatrix.qc.bed",
        bim="results/population/1011GWASMatrix.qc.bim",
        fam="results/population/1011GWASMatrix.qc.fam",
        pheno="results/matching/phenotypes.plink.tsv",
        covar="results/matching/covariates.plink.tsv",
    output:
        glm="results/gwas/{config[gwas][phenotype_column]}.glm.linear",
    log:
        "logs/gwas/gwas.log"
    threads: 4
    conda:
        "../../environments/plink.yaml"
    params:
        pca_covariates="{config[population][pca_covariates_gwas]}",
    shell:
        "python scripts/run_gwas.py results/population/1011GWASMatrix.qc {input.pheno} {input.covar} results/gwas/{config[gwas][phenotype_column]} "
        "--pca-covariates {params.pca_covariates} > {log} 2>&1"
