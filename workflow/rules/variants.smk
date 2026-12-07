rule joint_variant_calling:
    input:
        reference="data/reference/s288c.fa",
        bams=expand("results/alignment/{sample}.sorted.bam", sample=SAMPLES),
    output:
        vcf="results/variants/variants.raw.vcf.gz",
    log:
        "logs/variants/joint_variant_calling.log"
    threads: 4
    conda:
        "../../environments/variants.yaml"
    params:
        bam_list="results/variants/bam_list.txt",
        ploidy="{config[variants][ploidy] if 'ploidy' in config[variants] else '2'}",
        min_mapq="{config[variants][min_mapq]}",
        min_baseq="{config[variants][min_baseq]}",
        min_qual="{config[variants][min_qual]}",
    shell:
        "printf '%s\\n' {input.bams} > {params.bam_list} && "
        "python scripts/run_variant_calling.py {input.reference} {params.bam_list} {output.vcf} "
        "--ploidy {params.ploidy} --min-mapq {params.min_mapq} --min-baseq {params.min_baseq} --min-qual {params.min_qual} > {log} 2>&1"
