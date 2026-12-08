rule prepare_reference:
    output:
        fasta=REF_FASTA,
        gff3=REF_GFF3,
    log:
        "logs/prepare_reference/prepare_reference.log",
    threads: 1
    conda:
        "../../environments/alignment.yaml"
    params:
        fasta_url=config["reference"]["fasta_url"],
        gff3_url=config["reference"]["gff3_url"],
        expected_md5_fasta=config["reference"]["expected_md5_fasta"],
        expected_md5_gff3=config["reference"]["expected_md5_gff3"],
        outdir=lambda wc, output: str(Path(output.fasta).parent),
    shell:
        "python -m scripts.download_reference {params.fasta_url} {params.gff3_url} "
        "{params.outdir} --no-index --expected-md5-fasta {params.expected_md5_fasta} "
        "--expected-md5-gff3 {params.expected_md5_gff3} > {log} 2>&1"
