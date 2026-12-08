rule read_qc:
    input:
        r1=f"{FASTQ_DIR}/{{sample}}_R1.fastq.gz",
        r2=f"{FASTQ_DIR}/{{sample}}_R2.fastq.gz",
    output:
        r1="results/qc/fastp/{sample}_R1.clean.fastq.gz",
        r2="results/qc/fastp/{sample}_R2.clean.fastq.gz",
        html="results/qc/fastp/{sample}.fastp.html",
        json="results/qc/fastp/{sample}.fastp.json",
    log:
        "logs/fastp/{sample}.fastp.log",
    threads: 4
    conda:
        "../../environments/fastp.yaml"
    params:
        qualified_quality_phred=config["fastp"]["qualified_quality_phred"],
        length_required=config["fastp"]["length_required"],
        adapter_flag="--detect-adapter-for-pe" if config["fastp"]["detect_adapter_for_pe"] else "",
    shell:
        "python -m scripts.run_fastp {input.r1} {input.r2} {output.r1} {output.r2} "
        "{output.html} {output.json} "
        "--qualified-quality-phred {params.qualified_quality_phred} "
        "--length-required {params.length_required} "
        "--threads {threads} {params.adapter_flag} > {log} 2>&1"
