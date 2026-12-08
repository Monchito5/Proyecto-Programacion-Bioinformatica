rule report_results:
    input:
        filtering_stats="results/variants/filtering_statistics.tsv",
        filtered_vcf="results/variants/variants.filtered.vcf.gz",
        annotations="results/annotation/variant_annotations.tsv",
        pca_eigenvec="results/population/genotypes.qc.pca.eigenvec",
        pca_eigenval="results/population/genotypes.qc.pca.eigenval",
        gwas_table=f"results/gwas/gwas.{PHENO_COL}.glm.linear",
        gwas_summary="results/gwas/gwas_summary.tsv",
        matched_samples="results/matching/matched_samples.tsv",
        qc_bed="results/population/genotypes.qc.bed",
        qc_bim="results/population/genotypes.qc.bim",
        qc_fam="results/population/genotypes.qc.fam",
        truth_a=(
            ["data/simulated/truth/branch_a_variants.tsv"]
            if MODE == "simulation"
            else []
        ),
        truth_causal=(
            ["data/simulated/truth/causal_variants.tsv"]
            if MODE == "simulation"
            else []
        ),
    output:
        fig1="results/figures/fig1_variantes_filtrado.png",
        fig2="results/figures/fig2_consecuencias_funcionales.png",
        fig3="results/figures/fig3_pca.png",
        fig4="results/figures/fig4_manhattan.png",
        fig5="results/figures/fig5_qq.png",
        fig6="results/figures/fig6_genotipo_fenotipo.png",
        report="results/report/final_summary.md",
    log:
        "logs/report/report_results.log",
    threads: 1
    conda:
        "../../environments/report.yaml"
    params:
        phenotype_column=PHENO_COL,
        mode=MODE,
        alpha=config["gwas"]["alpha"],
        out_dir=lambda wc, output: str(Path(output.fig1).parent),
        bfile_prefix=lambda wc, input: str(Path(input.qc_bed).with_suffix("")),
        truth_args=(
            "--truth-branch-a data/simulated/truth/branch_a_variants.tsv "
            "--truth-causal data/simulated/truth/causal_variants.tsv"
            if MODE == "simulation"
            else ""
        ),
    shell:
        "python -m scripts.plot_results {input.filtering_stats} {input.annotations} "
        "{input.pca_eigenvec} {input.gwas_table} {input.matched_samples} "
        "{params.phenotype_column} {params.out_dir} {output.report} "
        "--mode {params.mode} --alpha {params.alpha} "
        "--pca-eigenval {input.pca_eigenval} --gwas-summary {input.gwas_summary} "
        "--bfile-prefix {params.bfile_prefix} --filtered-vcf {input.filtered_vcf} "
        "{params.truth_args} > {log} 2>&1"
