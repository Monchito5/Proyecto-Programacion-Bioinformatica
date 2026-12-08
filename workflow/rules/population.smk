rule prepare_published_genotypes:
    input:
        bed=f"{GENO_PREFIX}.bed",
        bim=f"{GENO_PREFIX}.bim",
        fam=f"{GENO_PREFIX}.fam",
    output:
        bed="results/population/genotypes.snps.bed",
        bim="results/population/genotypes.snps.bim",
        fam="results/population/genotypes.snps.fam",
        report="results/population/published_genotypes_validation.tsv",
    log:
        "logs/population/prepare_published_genotypes.log",
    threads: 1
    resources:
        mem_mb=760,
    conda:
        "../../environments/plink.yaml"
    params:
        in_prefix=lambda wc, input: str(Path(input.bed).with_suffix("")),
        out_prefix=lambda wc, output: str(Path(output.bed).with_suffix("")),
        format="bed",
        chr_set=config["population"]["chr_set"],
        memory_mb=config["population"]["plink_memory_mb"],
    shell:
        "python -m scripts.prepare_published_genotypes {params.in_prefix} "
        "--out-prefix {params.out_prefix} --out-report {output.report} "
        "--format {params.format} --chr-set {params.chr_set} "
        "--threads {threads} --memory {params.memory_mb} > {log} 2>&1"


rule population_qc:
    input:
        bed="results/population/genotypes.snps.bed",
        bim="results/population/genotypes.snps.bim",
        fam="results/population/genotypes.snps.fam",
    output:
        bed="results/population/genotypes.qc.bed",
        bim="results/population/genotypes.qc.bim",
        fam="results/population/genotypes.qc.fam",
    log:
        "logs/population/population_qc.log",
    threads: 4
    resources:
        mem_mb=760,
    conda:
        "../../environments/plink.yaml"
    params:
        in_prefix=lambda wc, input: str(Path(input.bed).with_suffix("")),
        out_prefix=lambda wc, output: str(Path(output.bed).with_suffix("")),
        min_maf=config["population"]["min_maf"],
        max_sample_missing=config["population"]["max_sample_missing"],
        max_variant_missing=config["population"]["max_variant_missing"],
        chr_set=config["population"]["chr_set"],
        memory_mb=config["population"]["plink_memory_mb"],
    shell:
        "python -m scripts.run_plink_qc {params.in_prefix} {params.out_prefix} "
        "--min-maf {params.min_maf} "
        "--max-sample-missing {params.max_sample_missing} "
        "--max-variant-missing {params.max_variant_missing} "
        "--chr-set {params.chr_set} --threads {threads} "
        "--memory {params.memory_mb} > {log} 2>&1"


rule pca:
    input:
        bed="results/population/genotypes.qc.bed",
        bim="results/population/genotypes.qc.bim",
        fam="results/population/genotypes.qc.fam",
    output:
        eigenvec="results/population/genotypes.qc.pca.eigenvec",
        eigenval="results/population/genotypes.qc.pca.eigenval",
    log:
        "logs/population/pca.log",
    threads: 4
    resources:
        mem_mb=760,
    conda:
        "../../environments/plink.yaml"
    params:
        in_prefix=lambda wc, input: str(Path(input.bed).with_suffix("")),
        out_prefix=lambda wc, output: str(Path(output.eigenvec).with_suffix("")),
        pca_components=config["population"]["pca_components"],
        ld_window=config["population"]["ld_window"],
        ld_step=config["population"]["ld_step"],
        ld_r2=config["population"]["ld_r2"],
        chr_set=config["population"]["chr_set"],
        memory_mb=config["population"]["plink_memory_mb"],
    shell:
        "python -m scripts.run_pca {params.in_prefix} {params.out_prefix} "
        "--pca-components {params.pca_components} "
        "--ld-window {params.ld_window} "
        "--ld-step {params.ld_step} "
        "--ld-r2 {params.ld_r2} "
        "--chr-set {params.chr_set} --threads {threads} "
        "--memory {params.memory_mb} > {log} 2>&1"


rule match_samples:
    input:
        mapping=MAPPING,
        genotypes="results/population/genotypes.qc.fam",
        phenotypes=PHENO_FILE,
        pcs="results/population/genotypes.qc.pca.eigenvec",
    output:
        matched="results/matching/matched_samples.tsv",
        excluded="results/matching/excluded_samples.tsv",
        phenotypes_plink="results/matching/phenotypes.plink.tsv",
        covariates_plink="results/matching/covariates.plink.tsv",
        report="results/matching/sample_matching_report.tsv",
    log:
        "logs/matching/match_samples.log",
    threads: 1
    conda:
        "../../environments/workflow.yaml"
    params:
        phenotype_column=PHENO_COL,
    shell:
        "python -m scripts.match_samples {input.mapping} {input.genotypes} "
        "{input.phenotypes} {input.pcs} {params.phenotype_column} "
        "{output.matched} {output.excluded} {output.phenotypes_plink} "
        "{output.covariates_plink} {output.report} > {log} 2>&1"


rule gwas:
    input:
        bed="results/population/genotypes.qc.bed",
        bim="results/population/genotypes.qc.bim",
        fam="results/population/genotypes.qc.fam",
        pheno="results/matching/phenotypes.plink.tsv",
        covar="results/matching/covariates.plink.tsv",
    output:
        glm=f"results/gwas/gwas.{PHENO_COL}.glm.linear",
        summary="results/gwas/gwas_summary.tsv",
        hits="results/gwas/significant_hits.tsv",
    log:
        "logs/gwas/gwas.log",
    threads: 4
    resources:
        mem_mb=760,
    conda:
        "../../environments/plink.yaml"
    params:
        in_prefix=lambda wc, input: str(Path(input.bed).with_suffix("")),
        out_prefix=lambda wc, output: str(Path(output.summary).parent / "gwas"),
        phenotype_column=PHENO_COL,
        pca_covariates=config["population"]["pca_covariates_gwas"],
        alpha=config["gwas"]["alpha"],
        chr_set=config["population"]["chr_set"],
        memory_mb=config["population"]["plink_memory_mb"],
    shell:
        "python -m scripts.run_gwas {params.in_prefix} {input.pheno} {input.covar} "
        "{params.out_prefix} --phenotype-column {params.phenotype_column} "
        "--pca-covariates {params.pca_covariates} --alpha {params.alpha} "
        "--chr-set {params.chr_set} --threads {threads} --memory {params.memory_mb} "
        "--out-summary {output.summary} --out-hits {output.hits} > {log} 2>&1"
