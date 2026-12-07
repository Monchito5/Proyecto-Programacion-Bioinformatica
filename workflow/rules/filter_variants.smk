rule filter_variants:
    input:
        vcf="results/variants/variants.raw.vcf.gz",
        reference="data/reference/s288c.fa",
    output:
        vcf="results/variants/variants.filtered.vcf.gz",
        stats="results/variants/filtering_statistics.tsv",
    log:
        "logs/variants/filter_variants.log"
    threads: 4
    conda:
        "../../environments/variants.yaml"
    params:
        min_qual="{config[variants][min_qual]}",
        min_dp="{config[variants][min_dp]}",
        min_gq="{config[variants][min_gq]}",
        max_missing="{config[variants][max_missing]}",
    shell:
        "python scripts/run_variant_filtering.py {input.vcf} {input.reference} {output.vcf} {output.stats} "
        "--min-qual {params.min_qual} --min-dp {params.min_dp} --min-gq {params.min_gq} --max-missing {params.max_missing} > {log} 2>&1"
