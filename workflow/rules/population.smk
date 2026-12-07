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
