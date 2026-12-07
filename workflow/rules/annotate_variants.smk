rule annotate_variants:
    input:
        vcf="results/variants/variants.filtered.vcf.gz",
    output:
        vcf="results/annotation/variants.annotated.vcf.gz",
        ann="results/annotation/variant_annotations.tsv",
    log:
        "logs/annotation/snpeff.log"
    threads: 4
    conda:
        "../../environments/snpeff.yaml"
    params:
        genome_name="REPLACE_WITH_REAL_SNPEFF_GENOME",
    shell:
        "python scripts/run_snpeff.py {input.vcf} {params.genome_name} {output.vcf} {output.ann} > {log} 2>&1"
