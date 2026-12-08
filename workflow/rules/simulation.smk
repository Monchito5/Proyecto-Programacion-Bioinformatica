rule simulate_reference:
    output:
        fasta=REF_FASTA,
        gff3=REF_GFF3,
    log:
        "logs/simulation/simulate_reference.log",
    threads: 1
    conda:
        "../../environments/workflow.yaml"
    params:
        n_chromosomes=config["simulation"]["reference"]["n_chromosomes"],
        chromosome_length=config["simulation"]["reference"]["chromosome_length"],
        genes_per_chromosome=config["simulation"]["reference"]["genes_per_chromosome"],
        seed=config["simulation"]["seed"],
    shell:
        "python -m scripts.simulate_reference "
        "--out-fasta {output.fasta} --out-gff3 {output.gff3} "
        "--n-chromosomes {params.n_chromosomes} "
        "--chromosome-length {params.chromosome_length} "
        "--genes-per-chromosome {params.genes_per_chromosome} "
        "--seed {params.seed} > {log} 2>&1"


rule simulate_fastq_truth:
    input:
        manifest=MANIFEST,
        reference=REF_FASTA,
    output:
        truth="data/simulated/truth/branch_a_variants.tsv",
    log:
        "logs/simulation/simulate_fastq_truth.log",
    threads: 1
    conda:
        "../../environments/workflow.yaml"
    params:
        n_variant_sites=config["simulation"]["reads"]["n_variant_sites"],
        seed=config["simulation"]["seed"],
    shell:
        "python -m scripts.simulate_fastq "
        "--manifest {input.manifest} --reference {input.reference} "
        "--truth-out {output.truth} --truth-only "
        "--n-variant-sites {params.n_variant_sites} "
        "--seed {params.seed} > {log} 2>&1"


rule simulate_fastq:
    input:
        manifest=MANIFEST,
        reference=REF_FASTA,
    output:
        r1=f"{FASTQ_DIR}/{{sample}}_R1.fastq.gz",
        r2=f"{FASTQ_DIR}/{{sample}}_R2.fastq.gz",
    log:
        "logs/simulation/simulate_fastq_{sample}.log",
    threads: 1
    conda:
        "../../environments/workflow.yaml"
    params:
        outdir=lambda wc, output: str(Path(output.r1).parent),
        read_length=config["simulation"]["reads"]["read_length"],
        coverage=config["simulation"]["reads"]["coverage"],
        fragment_mean=config["simulation"]["reads"]["fragment_mean"],
        fragment_sd=config["simulation"]["reads"]["fragment_sd"],
        error_rate=config["simulation"]["reads"]["error_rate"],
        adapter=config["simulation"]["reads"]["adapter"],
        n_variant_sites=config["simulation"]["reads"]["n_variant_sites"],
        seed=config["simulation"]["seed"],
    shell:
        "python -m scripts.simulate_fastq "
        "--manifest {input.manifest} --reference {input.reference} "
        "--out-dir {params.outdir} --sample {wildcards.sample} "
        "--read-length {params.read_length} --coverage {params.coverage} "
        "--fragment-mean {params.fragment_mean} --fragment-sd {params.fragment_sd} "
        "--error-rate {params.error_rate} --adapter {params.adapter} "
        "--n-variant-sites {params.n_variant_sites} "
        "--seed {params.seed} > {log} 2>&1"


rule simulate_population:
    input:
        manifest=MANIFEST,
    output:
        bed=f"{GENO_PREFIX}.bed",
        bim=f"{GENO_PREFIX}.bim",
        fam=f"{GENO_PREFIX}.fam",
        pheno=PHENO_FILE,
        mapping=MAPPING,
        truth="data/simulated/truth/causal_variants.tsv",
    log:
        "logs/simulation/simulate_population.log",
    threads: 1
    conda:
        "../../environments/workflow.yaml"
    params:
        out_prefix=lambda wc, output: str(Path(output.bed).with_suffix("")),
        phenotype_column=PHENO_COL,
        n_samples=config["simulation"]["population"]["n_samples"],
        n_variants=config["simulation"]["population"]["n_variants"],
        n_chromosomes=config["simulation"]["reference"]["n_chromosomes"],
        n_subpopulations=config["simulation"]["population"]["n_subpopulations"],
        fst=config["simulation"]["population"]["fst"],
        n_causal=config["simulation"]["population"]["n_causal"],
        heritability=config["simulation"]["population"]["heritability"],
        missing_rate=config["simulation"]["population"]["missing_rate"],
        cnv_fraction=config["simulation"]["population"]["cnv_fraction"],
        n_unmapped=config["simulation"]["population"]["n_unmapped"],
        n_missing_pheno=config["simulation"]["population"]["n_missing_pheno"],
        seed=config["simulation"]["seed"],
    shell:
        "python -m scripts.simulate_population "
        "--out-prefix {params.out_prefix} --out-pheno {output.pheno} "
        "--out-mapping {output.mapping} --out-truth {output.truth} "
        "--phenotype-column {params.phenotype_column} --manifest {input.manifest} "
        "--n-samples {params.n_samples} --n-variants {params.n_variants} "
        "--n-chromosomes {params.n_chromosomes} "
        "--n-subpopulations {params.n_subpopulations} --fst {params.fst} "
        "--n-causal {params.n_causal} --heritability {params.heritability} "
        "--missing-rate {params.missing_rate} --cnv-fraction {params.cnv_fraction} "
        "--n-unmapped {params.n_unmapped} --n-missing-pheno {params.n_missing_pheno} "
        "--seed {params.seed} > {log} 2>&1"


rule build_snpeff_db_simulation:
    input:
        fasta=REF_FASTA,
        gff3=REF_GFF3,
    output:
        config=SNPEFF_CONFIG,
        seq=f"{SNPEFF_DATA_DIR}/{SNPEFF_GENOME}/sequences.fa",
        gff=f"{SNPEFF_DATA_DIR}/{SNPEFF_GENOME}/genes.gff",
        db=f"{SNPEFF_DATA_DIR}/{SNPEFF_GENOME}/snpEffectPredictor.bin",
    log:
        "logs/simulation/build_snpeff_db.log",
    threads: 1
    resources:
        mem_mb=600,
    conda:
        "../../environments/snpeff.yaml"
    params:
        genome=SNPEFF_GENOME,
        data_dir=lambda wc, output: str(Path(output.db).parent.parent),
    shell:
        "cp {input.fasta} {output.seq} && cp {input.gff3} {output.gff} && "
        "base_cfg=\"$(dirname \"$(realpath \"$(which snpEff)\")\")/snpEff.config\" && "
        "grep -E '^(data\\.dir|lof\\.|codon\\.)' \"$base_cfg\" > {output.config} && "
        "printf '%s\\n' '{params.genome}.genome : SyntheticYeast' >> {output.config} && "
        "snpEff -Xmx512m build -gff3 -noCheckCds -noCheckProtein "
        "-c {output.config} -dataDir \"$(realpath {params.data_dir})\" -v {params.genome} > {log} 2>&1"
