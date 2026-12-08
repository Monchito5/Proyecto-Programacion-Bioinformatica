rule annotate_variants:
    input:
        vcf="results/variants/variants.filtered.vcf.gz",
        tbi="results/variants/variants.filtered.vcf.gz.tbi",
        snpeff_db=(
            ["data/simulated/snpeff/data/sim_genome/snpEffectPredictor.bin"]
            if MODE == "simulation"
            else []
        ),
    output:
        vcf="results/annotation/variants.annotated.vcf.gz",
        tbi="results/annotation/variants.annotated.vcf.gz.tbi",
        ann="results/annotation/variant_annotations.tsv",
    log:
        "logs/annotation/snpeff.log",
    threads: 4
    resources:
        mem_mb=600,
    conda:
        "../../environments/snpeff.yaml"
    params:
        genome_name=SNPEFF_GENOME,
        extra_args=(
            f"--config {SNPEFF_CONFIG} --data-dir $(realpath {SNPEFF_DATA_DIR})"
            if MODE == "simulation"
            else ""
        ),
    shell:
        "python -m scripts.run_snpeff {input.vcf} {params.genome_name} "
        "{output.vcf} {output.ann} {params.extra_args} > {log} 2>&1"
