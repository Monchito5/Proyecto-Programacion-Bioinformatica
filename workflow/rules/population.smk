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
