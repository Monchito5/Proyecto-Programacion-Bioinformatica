rule report_results:
    input:
        filtering_stats="results/variants/filtering_statistics.tsv",
        annotations="results/annotation/variant_annotations.tsv",
        pca_eigenvec="results/population/1011GWASMatrix.qc.pca.eigenvec",
        gwas_table="results/gwas/{config[gwas][phenotype_column]}.glm.linear",
        matched_samples="results/matching/matched_samples.tsv",
    output:
        figures=directory("results/figures"),
        report="results/report/final_summary.md",
    log:
        "logs/report/report_results.log"
    threads: 1
    conda:
        "../../environments/report.yaml"
    params:
        phenotype_column="{config[gwas][phenotype_column]}",
    shell:
        "python scripts/plot_results.py {input.filtering_stats} {input.annotations} {input.pca_eigenvec} {input.gwas_table} {input.matched_samples} {params.phenotype_column} results/figures results/report/final_summary.md > {log} 2>&1"
