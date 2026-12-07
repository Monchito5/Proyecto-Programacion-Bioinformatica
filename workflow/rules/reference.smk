rule prepare_reference:
    output:
        fasta="data/reference/s288c.fa",
        gff3="data/reference/s288c.gff3",
        fai="data/reference/s288c.fa.fai",
        bwt="data/reference/s288c.fa.bwt",
        amb="data/reference/s288c.fa.amb",
        ann="data/reference/s288c.fa.ann",
        pac="data/reference/s288c.fa.pac",
        sa="data/reference/s288c.fa.sa",
    log:
        "logs/prepare_reference/prepare_reference.log"
    threads: 4
    conda:
        "../../environments/workflow.yaml"
    params:
        fasta_url="REPLACE_WITH_REAL_FASTA_URL",
        gff3_url="REPLACE_WITH_REAL_GFF3_URL",
        expected_md5_fasta="REPLACE_WITH_REAL_MD5_FASTA",
        expected_md5_gff3="REPLACE_WITH_REAL_MD5_GFF3",
    shell:
        "python scripts/download_reference.py {params.fasta_url} {params.gff3_url} "
        "data/reference --expected-md5-fasta {params.expected_md5_fasta} "
        "--expected-md5-gff3 {params.expected_md5_gff3} > {log} 2>&1"
