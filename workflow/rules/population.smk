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
