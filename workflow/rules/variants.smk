rule joint_variant_calling:
    input:
        reference=REF_FASTA,
        fai=f"{REF_FASTA}.fai",
        bams=expand("results/alignment/{sample}.sorted.bam", sample=SAMPLES),
        bais=expand("results/alignment/{sample}.sorted.bam.bai", sample=SAMPLES),
        manifest=MANIFEST,
    output:
        vcf="results/variants/variants.raw.vcf.gz",
        tbi="results/variants/variants.raw.vcf.gz.tbi",
    log:
        "logs/variants/joint_variant_calling.log",
    threads: 4
    resources:
        mem_mb=600,
    conda:
        "../../environments/variants.yaml"
    params:
        bam_list=lambda wc, output: str(Path(output.vcf).parent / "bam_list.txt"),
        min_mapq=config["variants"]["min_mapq"],
        min_baseq=config["variants"]["min_baseq"],
        min_qual=config["variants"]["min_qual"],
    shell:
        "printf '%s\\n' {input.bams} > {params.bam_list} && "
        "python -m scripts.run_variant_calling {input.reference} {params.bam_list} {output.vcf} "
        "--manifest {input.manifest} --min-mapq {params.min_mapq} "
        "--min-baseq {params.min_baseq} --min-qual {params.min_qual} > {log} 2>&1"
