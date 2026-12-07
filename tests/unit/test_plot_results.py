"""Pruebas unitarias para plot_results."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from scripts.plot_results import (
    plot_annotation,
    plot_filtering,
    plot_genotype_phenotype,
    plot_manhattan,
    plot_pca,
    plot_qq,
)


def test_plot_filtering(tmp_path):
    stats = tmp_path / "stats.tsv"
    pd.DataFrame(
        [["variants_before", 150000], ["variants_after", 108000]],
        columns=["metric", "value"],
    ).to_csv(stats, sep="\t", index=False)
    out_dir = tmp_path / "figs"
    plot_filtering(stats, out_dir)
    assert (out_dir / "fig1_variantes_filtrado.png").is_file()


def test_plot_annotation(tmp_path):
    ann = tmp_path / "ann.tsv"
    pd.DataFrame(
        [
            ["1", "100", "A", "G", "missense_variant", "MODERATE", "GENE1"],
            ["1", "200", "C", "T", "synonymous_variant", "LOW", "GENE2"],
        ],
        columns=["CHROM", "POS", "REF", "ALT", "ANN_Effect", "ANN_Impact", "ANN_Gene"],
    ).to_csv(ann, sep="\t", index=False)
    out_dir = tmp_path / "figs"
    plot_annotation(ann, out_dir)
    assert (out_dir / "fig2_consecuencias_funcionales.png").is_file()


def test_plot_pca(tmp_path):
    eig = tmp_path / "eigenvec"
    pd.DataFrame(
        [["0", "YEAST_001", "0.1", "0.2"], ["0", "YEAST_002", "-0.1", "0.3"]],
        columns=["FID", "IID", "PC1", "PC2"],
    ).to_csv(eig, sep="\t", index=False)
    out_dir = tmp_path / "figs"
    plot_pca(eig, out_dir)
    assert (out_dir / "fig3_pca.png").is_file()


def test_plot_manhattan(tmp_path):
    gwas = tmp_path / "gwas.glm.linear"
    rows = []
    for i, chrom in enumerate([f"chr{j}" for j in range(1, 5)]):
        rows.append([chrom, 1000 + i * 500, ".", "A", "G", "G", "10", "0.1", "0.05", str(10 ** (-6 - i))])
    pd.DataFrame(
        rows,
        columns=["CHROM", "POS", "ID", "REF", "ALT", "A1", "OBS_CT", "BETA", "SE", "P"],
    ).to_csv(gwas, sep="\t", index=False)
    out_dir = tmp_path / "figs"
    plot_manhattan(gwas, out_dir)
    assert (out_dir / "fig4_manhattan.png").is_file()


def test_plot_qq(tmp_path):
    gwas = tmp_path / "gwas.glm.linear"
    pd.DataFrame(
        [["1", "100", ".", "A", "G", "G", "10", "0.1", "0.05", str(10 ** (-i))] for i in range(1, 6)],
        columns=["CHROM", "POS", "ID", "REF", "ALT", "A1", "OBS_CT", "BETA", "SE", "P"],
    ).to_csv(gwas, sep="\t", index=False)
    out_dir = tmp_path / "figs"
    plot_qq(gwas, out_dir)
    assert (out_dir / "fig5_qq.png").is_file()


def test_plot_genotype_phenotype(tmp_path):
    matched = tmp_path / "matched.tsv"
    pd.DataFrame(
        [["0", "YEAST_001", "0.8"], ["0", "YEAST_002", "0.4"], ["0", "YEAST_003", "0.9"]],
        columns=["FID", "IID", "stress_growth"],
    ).to_csv(matched, sep="\t", index=False)
    out_dir = tmp_path / "figs"
    plot_genotype_phenotype(matched, "stress_growth", out_dir)
    assert (out_dir / "fig6_genotipo_fenotipo.png").is_file()
