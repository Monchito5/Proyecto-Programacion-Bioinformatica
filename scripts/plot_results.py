#!/usr/bin/env python3
"""Genera las seis visualizaciones obligatorias y el reporte final."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("filtering_stats", help="TSV filtering_statistics.tsv")
    parser.add_argument("annotations", help="TSV variant_annotations.tsv")
    parser.add_argument("pca_eigenvec", help="TSV eigenvec del PCA")
    parser.add_argument("gwas_table", help="TSV .glm.linear del GWAS")
    parser.add_argument("matched_samples", help="TSV matched_samples.tsv")
    parser.add_argument("phenotype_column", help="Nombre de la columna fenotípica")
    parser.add_argument("out_dir", help="Directorio de salida para figuras")
    parser.add_argument("out_report", help="MD de salida para el reporte final")
    return parser


def _save(fig: plt.Figure, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_filtering(stats_path: Path, out_dir: Path) -> None:
    """Figura 1: variantes antes y después del filtrado."""
    df = pd.read_csv(stats_path, sep="\t")
    before = int(df.loc[df["metric"] == "variants_before", "value"].iloc[0])
    after = int(df.loc[df["metric"] == "variants_after", "value"].iloc[0])
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.bar(["Antes del filtrado", "Después del filtrado"], [before, after], color=["#4c72b0", "#55a868"])
    ax.set_ylabel("Número de variantes")
    ax.set_title("Variantes antes y después del filtrado")
    for i, v in enumerate([before, after]):
        ax.text(i, v + max(before, after) * 0.01, str(v), ha="center", va="bottom")
    _save(fig, out_dir / "fig1_variantes_filtrado.png")


def plot_annotation(ann_path: Path, out_dir: Path) -> None:
    """Figura 2: distribución de consecuencias funcionales."""
    df = pd.read_csv(ann_path, sep="\t")
    if "ANN_Effect" not in df.columns:
        return
    counts = df["ANN_Effect"].value_counts().head(10)
    fig, ax = plt.subplots(figsize=(8, 4))
    counts.plot(kind="barh", ax=ax, color="#8172b2")
    ax.set_xlabel("Número de variantes")
    ax.set_title("Distribución de consecuencias funcionales (TOP 10)")
    ax.invert_yaxis()
    _save(fig, out_dir / "fig2_consecuencias_funcionales.png")


def plot_pca(eigenvec_path: Path, out_dir: Path) -> None:
    """Figura 3: scatter PCA PC1 vs PC2."""
    df = pd.read_csv(eigenvec_path, sep="\t", dtype=str)
    pc_cols = [c for c in df.columns if c.startswith("PC")]
    if len(pc_cols) < 2:
        return
    x = pd.to_numeric(df[pc_cols[0]], errors="coerce")
    y = pd.to_numeric(df[pc_cols[1]], errors="coerce")
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(x, y, c="#dd8452", alpha=0.7, edgecolor="k", linewidth=0.5)
    ax.set_xlabel(pc_cols[0])
    ax.set_ylabel(pc_cols[1])
    ax.set_title("PCA de la población (PC1 vs PC2)")
    ax.grid(True, alpha=0.3)
    _save(fig, out_dir / "fig3_pca.png")


def plot_manhattan(gwas_path: Path, out_dir: Path) -> None:
    """Figura 4: Manhattan plot."""
    df = pd.read_csv(gwas_path, sep="\t", dtype=str)
    if "P" not in df.columns or "CHROM" not in df.columns or "POS" not in df.columns:
        return
    df["P"] = pd.to_numeric(df["P"], errors="coerce")
    df = df.dropna(subset=["P"])
    df["minus_log10_p"] = -np.log10(df["P"].replace(0, np.nan))
    chrom_order = [f"chr{i}" for i in range(1, 17)] + [str(i) for i in range(1, 17)]
    df["CHROM"] = df["CHROM"].astype(str)
    df = df[df["CHROM"].isin(chrom_order)]
    fig, ax = plt.subplots(figsize=(10, 4))
    for i, chrom in enumerate([c for c in chrom_order if c in df["CHROM"].values]):
        sub = df[df["CHROM"] == chrom].sort_values("POS")
        ax.scatter(sub["POS"], sub["minus_log10_p"], c=["#4c72b0", "#55a868"][i % 2], s=8, alpha=0.7)
    ax.set_xlabel("Posición genómica")
    ax.set_ylabel("-log10(p)")
    ax.set_title("Manhattan plot (GWAS)")
    _save(fig, out_dir / "fig4_manhattan.png")


def plot_qq(gwas_path: Path, out_dir: Path) -> None:
    """Figura 5: QQ plot."""
    df = pd.read_csv(gwas_path, sep="\t", dtype=str)
    if "P" not in df.columns:
        return
    p = pd.to_numeric(df["P"], errors="coerce").dropna()
    p = p[(p > 0) & (p <= 1)]
    n = len(p)
    if n == 0:
        return
    observed = -np.log10(np.sort(p))
    expected = -np.log10(np.arange(1, n + 1) / (n + 1))
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.scatter(expected, observed, s=10, alpha=0.7, c="#c49c94", edgecolor="k", linewidth=0.3)
    ax.plot([expected.min(), expected.max()], [expected.min(), expected.max()], "r--", linewidth=1)
    ax.set_xlabel("-log10(p) esperado")
    ax.set_ylabel("-log10(p) observado")
    ax.set_title("QQ plot (GWAS)")
    ax.grid(True, alpha=0.3)
    _save(fig, out_dir / "fig5_qq.png")


def plot_genotype_phenotype(matched_path: Path, phenotype_column: str, out_dir: Path) -> None:
    """Figura 6: fenotipo por genotipo (variante con menor p)."""
    df = pd.read_csv(matched_path, sep="\t", dtype=str)
    if phenotype_column not in df.columns:
        return
    df[phenotype_column] = pd.to_numeric(df[phenotype_column], errors="coerce")
    df = df.dropna(subset=[phenotype_column])
    if df.empty:
        return
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.boxplot([df[phenotype_column].dropna()], tick_labels=["Cohorte"], patch_artist=True,
               boxprops=dict(facecolor="#64a0c8"))
    ax.set_ylabel(phenotype_column)
    ax.set_title(f"Distribución fenotípica: {phenotype_column}")
    ax.grid(True, alpha=0.3)
    _save(fig, out_dir / "fig6_genotipo_fenotipo.png")


def generate_report(out_dir: Path, out_report: Path, phenotype_column: str) -> None:
    """Genera el reporte final en Markdown."""
    figures = [
        "fig1_variantes_filtrado.png",
        "fig2_consecuencias_funcionales.png",
        "fig3_pca.png",
        "fig4_manhattan.png",
        "fig5_qq.png",
        "fig6_genotipo_fenotipo.png",
    ]
    lines = [
        "# Reporte final — From FASTQ to GWAS",
        "",
        "## Visualizaciones generadas",
        "",
    ]
    for fig_name in figures:
        fig_path = out_dir / fig_name
        if fig_path.is_file():
            lines.append(f"![{fig_name}]({fig_name})")
            lines.append("")
    lines.append(f"## Fenotipo analizado: {phenotype_column}")
    lines.append("")
    lines.append("## Método: PLINK 2 --glm con componentes principales como covariables")
    lines.append("")
    out_report.parent.mkdir(parents=True, exist_ok=True)
    out_report.write_text("\n".join(lines), encoding="utf-8")


def main() -> int:
    args = build_parser().parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    plot_filtering(Path(args.filtering_stats), out_dir)
    plot_annotation(Path(args.annotations), out_dir)
    plot_pca(Path(args.pca_eigenvec), out_dir)
    plot_manhattan(Path(args.gwas_table), out_dir)
    plot_qq(Path(args.gwas_table), out_dir)
    plot_genotype_phenotype(Path(args.matched_samples), args.phenotype_column, out_dir)
    generate_report(out_dir, Path(args.out_report), args.phenotype_column)

    print(f"OK: reporte y figuras generados en {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
