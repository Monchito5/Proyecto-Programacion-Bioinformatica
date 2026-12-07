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
        "../../environments/alignment.yaml"
    params:
        fasta_url="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/GCF_000146045.2_R64/GCF_000146045.2_R64_genomic.fna.gz",
        gff3_url="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/GCF_000146045.2_R64/GCF_000146045.2_R64_genomic.gff.gz",
        expected_md5_fasta="88c38b957b721dfc50e6c4df03b6242e",
        expected_md5_gff3="1fddbd976c4ce61e8a36a3908d46c25d",
    shell:
        "python scripts/download_reference.py {params.fasta_url} {params.gff3_url} "
        "data/reference --expected-md5-fasta {params.expected_md5_fasta} "
        "--expected-md5-gff3 {params.expected_md5_gff3} > {log} 2>&1"
