rule report_results:
    input:
        filtering_stats="results/variants/filtering_statistics.tsv",
        annotations="results/annotation/variant_annotations.tsv",
        pca_eigenvec="results/population/genotypes.qc.pca.eigenvec",
        gwas_table=f"results/gwas/gwas.{PHENO_COL}.glm.linear",
        matched_samples="results/matching/matched_samples.tsv",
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
        out_dir=lambda wc, output: str(Path(output.fig1).parent),
    shell:
        "python -m scripts.plot_results {input.filtering_stats} {input.annotations} "
        "{input.pca_eigenvec} {input.gwas_table} {input.matched_samples} "
        "{params.phenotype_column} {params.out_dir} {output.report} > {log} 2>&1"
