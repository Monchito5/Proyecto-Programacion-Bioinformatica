#!/usr/bin/env python3
"""Generate the six required visualizations and final Markdown scientific report."""

from __future__ import annotations

import argparse
import gzip
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROMAN_CHROMS = (
    "I", "II", "III", "IV", "V", "VI", "VII", "VIII",
    "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI",
)


def build_parser() -> argparse.ArgumentParser:
    """Build CLI argument parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("filtering_stats", help="filtering_statistics.tsv")
    parser.add_argument("annotations", help="variant_annotations.tsv")
    parser.add_argument("pca_eigenvec", help="PCA .eigenvec file")
    parser.add_argument("gwas_table", help="PLINK 2 .glm.linear file")
    parser.add_argument("matched_samples", help="matched_samples.tsv")
    parser.add_argument("phenotype_column", help="Quantitative trait column name")
    parser.add_argument("out_dir", help="Output figures directory")
    parser.add_argument("out_report", help="Output Markdown summary report")
    parser.add_argument("--mode", choices=["simulation", "real"], default="simulation")
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--pca-eigenval", type=Path, default=None)
    parser.add_argument("--gwas-summary", type=Path, default=None)
    parser.add_argument("--bfile-prefix", type=Path, default=None)
    parser.add_argument("--filtered-vcf", type=Path, default=None)
    parser.add_argument("--truth-branch-a", type=Path, default=None)
    parser.add_argument("--truth-causal", type=Path, default=None)
    return parser


def _save(fig: plt.Figure, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def _chrom_order_key(value: object) -> int:
    s = str(value).upper().replace("CHR", "").strip()
    if s in ROMAN_CHROMS:
        return ROMAN_CHROMS.index(s) + 1
    try:
        return int(s)
    except ValueError:
        return 999


def plot_filtering(stats_path: Path, out_dir: Path) -> None:
    """Figure 1: variant retention across filtering stages."""
    df = pd.read_csv(stats_path, sep="\t", dtype=str)
    stage_order = [
        ("variants_before", "Raw"),
        ("variants_normalized", "Normalized"),
        ("variants_site_filtered", "Site/SNP filtered"),
        ("variants_after", "Final (DP/GQ/Missing)"),
    ]
    labels: list[str] = []
    values: list[int] = []
    for key, label in stage_order:
        sub = df.loc[df["metric"] == key, "value"]
        if not sub.empty:
            labels.append(label)
            values.append(int(float(sub.iloc[0])))

    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.bar(labels, values, color=["#4c72b0", "#64b5cd", "#8172b2", "#55a868"][: len(labels)])
    ax.set_ylabel("Number of variants")
    ax.set_xlabel("Filtering stage")
    ax.set_title("Variant retention across filtering pipeline")
    top = max(values) if values else 1
    for i, val in enumerate(values):
        ax.text(i, val + max(top * 0.02, 0.5), str(val), ha="center", va="bottom")
    _save(fig, out_dir / "fig1_variantes_filtrado.png")


def plot_annotation(ann_path: Path, out_dir: Path) -> None:
    """Figure 2: distribution of predicted SnpEff functional consequences."""
    df = pd.read_csv(ann_path, sep="\t", dtype=str)
    col = "consequence" if "consequence" in df.columns else "ANN_Effect"
    fig, ax = plt.subplots(figsize=(8, 4.5))
    if col in df.columns and not df.empty:
        counts = df[col].fillna("UNKNOWN").value_counts().head(10)
        counts.plot(kind="barh", ax=ax, color="#8172b2")
        ax.invert_yaxis()
        ax.set_xlabel("Number of annotations (in silico SnpEff)")
        ax.set_title(f"Functional consequences (Top 10, n={len(df)} annotations)")
    else:
        ax.text(0.5, 0.5, "No annotations recorded", ha="center", va="center")
        ax.set_title("Functional consequences")
    _save(fig, out_dir / "fig2_consecuencias_funcionales.png")


def plot_pca(eigenvec_path: Path, out_dir: Path, eigenval_path: Path | None = None) -> None:
    """Figure 3: population PCA scatter (PC1 vs PC2) with variance explained."""
    df = pd.read_csv(eigenvec_path, sep=r"\s+", dtype=str)
    df.columns = [c.lstrip("#") for c in df.columns]
    pc_cols = [c for c in df.columns if c.startswith("PC")]
    fig, ax = plt.subplots(figsize=(6.5, 5))
    if len(pc_cols) < 2:
        ax.text(0.5, 0.5, "Insufficient PCs", ha="center", va="center")
        _save(fig, out_dir / "fig3_pca.png")
        return

    x = pd.to_numeric(df[pc_cols[0]], errors="coerce")
    y = pd.to_numeric(df[pc_cols[1]], errors="coerce")
    var_labels = [pc_cols[0], pc_cols[1]]
    if eigenval_path is not None and eigenval_path.is_file():
        evals = pd.to_numeric(
            pd.Series(eigenval_path.read_text(encoding="utf-8").splitlines()),
            errors="coerce",
        ).dropna()
        if len(evals) >= 2 and evals.sum() > 0:
            pct = 100.0 * evals / evals.sum()
            var_labels = [f"PC1 ({pct.iloc[0]:.1f}%)", f"PC2 ({pct.iloc[1]:.1f}%)"]

    ax.scatter(x, y, c="#dd8452", alpha=0.75, edgecolor="k", linewidth=0.4, s=24)
    ax.set_xlabel(var_labels[0])
    ax.set_ylabel(var_labels[1])
    ax.set_title(f"Population PCA (n={len(df)} strains)")
    ax.grid(True, alpha=0.3)
    _save(fig, out_dir / "fig3_pca.png")


def _load_valid_gwas_add(gwas_path: Path) -> pd.DataFrame:
    df = pd.read_csv(gwas_path, sep=r"\s+", dtype=str)
    df.columns = [c.lstrip("#") for c in df.columns]
    if "TEST" in df.columns:
        df = df[df["TEST"] == "ADD"].copy()
    chr_col = "CHROM" if "CHROM" in df.columns else "CHR"
    df["P"] = pd.to_numeric(df.get("P"), errors="coerce")
    df["POS"] = pd.to_numeric(df.get("POS"), errors="coerce")
    df = df.dropna(subset=[chr_col, "POS", "P"])
    df = df[(df["P"] > 0.0) & (df["P"] <= 1.0)].copy()
    df["chr_order"] = df[chr_col].map(_chrom_order_key)
    return df.sort_values(["chr_order", "POS"]).reset_index(drop=True)


def plot_manhattan(gwas_path: Path, out_dir: Path, alpha: float = 0.05) -> None:
    """Figure 4: cumulative genome-wide Manhattan plot with Bonferroni threshold."""
    df = _load_valid_gwas_add(gwas_path)
    fig, ax = plt.subplots(figsize=(11, 4.5))
    if df.empty:
        ax.text(0.5, 0.5, "No valid GWAS p-values", ha="center", va="center")
        _save(fig, out_dir / "fig4_manhattan.png")
        return

    chroms = sorted(df["chr_order"].unique().tolist())
    lengths = df.groupby("chr_order")["POS"].max()
    offset = 0.0
    centers: list[float] = []
    labels: list[str] = []
    colors = ["#4c72b0", "#55a868"]

    for idx, c in enumerate(chroms):
        sub = df[df["chr_order"] == c]
        x_vals = sub["POS"].to_numpy(dtype=float) + offset
        y_vals = -np.log10(sub["P"].to_numpy(dtype=float))
        ax.scatter(x_vals, y_vals, c=colors[idx % 2], s=8, alpha=0.75)
        span = float(lengths.loc[c])
        centers.append(offset + span / 2.0)
        labels.append(f"chr{ROMAN_CHROMS[c - 1]}" if 1 <= c <= 16 else str(c))
        offset += span

    m_tests = len(df)
    bonf = alpha / m_tests
    ax.axhline(-math.log10(bonf), color="#c44e52", linestyle="--", linewidth=1.2,
               label=f"Bonferroni (alpha={alpha}/{m_tests} = {bonf:.2e})")
    ax.set_xticks(centers)
    ax.set_xticklabels(labels)
    ax.set_xlabel("Nuclear chromosome")
    ax.set_ylabel("-log10(p)")
    ax.set_title(f"GWAS Manhattan plot (M={m_tests} valid ADD tests)")
    ax.legend(frameon=False, loc="upper right")
    _save(fig, out_dir / "fig4_manhattan.png")


def plot_qq(gwas_path: Path, out_dir: Path) -> None:
    """Figure 5: QQ plot of observed vs expected -log10(p) under null."""
    df = _load_valid_gwas_add(gwas_path)
    fig, ax = plt.subplots(figsize=(5.5, 5.5))
    if len(df) < 2:
        ax.text(0.5, 0.5, "Insufficient valid GWAS p-values", ha="center", va="center")
        _save(fig, out_dir / "fig5_qq.png")
        return

    p = np.sort(df["P"].to_numpy(dtype=float))
    n = len(p)
    observed = -np.log10(p)
    expected = -np.log10((np.arange(1, n + 1) - 0.5) / n)
    limit = max(float(expected.max()), float(observed.max()))
    ax.scatter(expected, observed, s=10, alpha=0.7, c="#c49c94", edgecolor="k", linewidth=0.3)
    ax.plot([0.0, limit], [0.0, limit], "r--", linewidth=1.0)
    ax.set_xlabel("-log10(p) expected")
    ax.set_ylabel("-log10(p) observed")
    ax.set_title(f"GWAS QQ plot (M={n})")
    ax.grid(True, alpha=0.3)
    _save(fig, out_dir / "fig5_qq.png")


def _extract_bed_variant_dosage(bfile_prefix: Path, variant_id: str) -> dict[str, int] | None:
    """Decode PLINK1 .bed dosages (2=hom A1, 1=het, 0=hom A2) for one variant."""
    bim_path = bfile_prefix.with_suffix(".bim")
    fam_path = bfile_prefix.with_suffix(".fam")
    bed_path = bfile_prefix.with_suffix(".bed")
    if not (bim_path.is_file() and fam_path.is_file() and bed_path.is_file()):
        return None

    var_idx: int | None = None
    with open(bim_path, encoding="utf-8") as fh:
        for i, line in enumerate(fh):
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[1].strip() == variant_id:
                var_idx = i
                break
    if var_idx is None:
        return None

    iids = [ln.split()[1] for ln in fam_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    n_samples = len(iids)
    bytes_per_var = math.ceil(n_samples / 4)
    offset = 3 + var_idx * bytes_per_var
    with open(bed_path, "rb") as fh:
        fh.seek(offset)
        chunk = fh.read(bytes_per_var)
    if len(chunk) < bytes_per_var:
        return None

    code_to_dos = {0: 2, 2: 1, 3: 0}
    dosages: dict[str, int] = {}
    for s_idx, iid in enumerate(iids):
        code = (chunk[s_idx // 4] >> (2 * (s_idx % 4))) & 0b11
        if code in code_to_dos:
            dosages[iid] = code_to_dos[code]
    return dosages


def plot_genotype_phenotype(
    matched_path: Path,
    phenotype_column: str,
    out_dir: Path,
    gwas_path: Path | None = None,
    bfile_prefix: Path | None = None,
) -> None:
    """Figure 6: phenotype distribution stratified by top-hit genotype dosage."""
    matched = pd.read_csv(matched_path, sep="\t", dtype=str)
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    if phenotype_column not in matched.columns:
        ax.text(0.5, 0.5, "Phenotype column missing", ha="center", va="center")
        _save(fig, out_dir / "fig6_genotipo_fenotipo.png")
        return

    matched[phenotype_column] = pd.to_numeric(matched[phenotype_column], errors="coerce")
    matched = matched.dropna(subset=[phenotype_column]).copy()

    top_id: str | None = None
    dosages: dict[str, int] | None = None
    if gwas_path is not None and bfile_prefix is not None and gwas_path.is_file():
        gwas_df = _load_valid_gwas_add(gwas_path)
        if not gwas_df.empty and "ID" in gwas_df.columns:
            top_row = gwas_df.loc[gwas_df["P"].idxmin()]
            top_id = str(top_row["ID"])
            dosages = _extract_bed_variant_dosage(bfile_prefix, top_id)

    id_col = "published_id" if "published_id" in matched.columns else "IID"
    if dosages is not None and id_col in matched.columns:
        matched["dosage"] = matched[id_col].map(dosages)
        sub = matched.dropna(subset=["dosage"]).copy()
        groups = []
        tick_labels = []
        for dos, label in [(0, "0/0"), (1, "0/1"), (2, "1/1")]:
            vals = sub.loc[sub["dosage"] == dos, phenotype_column].to_numpy(dtype=float)
            if len(vals) > 0:
                groups.append(vals)
                tick_labels.append(f"{label}\n(n={len(vals)})")
        if groups:
            ax.boxplot(groups, tick_labels=tick_labels, patch_artist=True,
                       boxprops=dict(facecolor="#64a0c8"))
            ax.set_xlabel(f"Genotype dosage at top hit ({top_id})")
            ax.set_ylabel(phenotype_column)
            ax.set_title(f"{phenotype_column} by genotype at {top_id}")
            ax.grid(True, alpha=0.3)
            _save(fig, out_dir / "fig6_genotipo_fenotipo.png")
            return

    ax.boxplot([matched[phenotype_column].to_numpy(dtype=float)],
               tick_labels=[f"Cohort (n={len(matched)})"],
               patch_artist=True, boxprops=dict(facecolor="#64a0c8"))
    ax.set_ylabel(phenotype_column)
    ax.set_title(f"Phenotype distribution: {phenotype_column}")
    ax.grid(True, alpha=0.3)
    _save(fig, out_dir / "fig6_genotipo_fenotipo.png")


def evaluate_branch_a_recovery(filtered_vcf: Path, truth_a: Path) -> dict[str, float | int]:
    """Compute Branch A SNP site precision/recall against polymorphic simulated truth sites."""
    truth_df = pd.read_csv(truth_a, sep="\t", dtype=str)
    sample_cols = [c for c in truth_df.columns if c not in {"chrom", "pos", "ref", "alt"}]
    poly_sites: set[tuple[str, str]] = set()
    for row in truth_df.itertuples(index=False):
        gts = [getattr(row, col) for col in sample_cols]
        if any(gt in {"0/1", "1/1"} for gt in gts):
            poly_sites.add((str(row.chrom), str(row.pos)))

    called_sites: set[tuple[str, str]] = set()
    opener = gzip.open if filtered_vcf.suffix == ".gz" else open
    with opener(filtered_vcf, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split("\t", 3)
            if len(parts) >= 2:
                called_sites.add((parts[0], parts[1]))

    tp = len(poly_sites & called_sites)
    precision = tp / len(called_sites) if called_sites else 0.0
    recall = tp / len(poly_sites) if poly_sites else 0.0
    return {
        "truth_polymorphic_sites": len(poly_sites),
        "called_sites": len(called_sites),
        "true_positives": tp,
        "precision": precision,
        "recall": recall,
    }


def evaluate_branch_b_recovery(
    gwas_path: Path,
    truth_causal: Path,
    threshold: float,
) -> pd.DataFrame:
    """Rank simulated causal SNPs inside the PLINK 2 GWAS results."""
    gwas_df = _load_valid_gwas_add(gwas_path).sort_values("P").reset_index(drop=True)
    gwas_df["rank"] = np.arange(1, len(gwas_df) + 1)
    causal = pd.read_csv(truth_causal, sep="\t", dtype=str)
    merged = causal.merge(
        gwas_df[["ID", "BETA", "P", "rank"]],
        left_on="variant_id",
        right_on="ID",
        how="left",
    )
    merged["significant"] = merged["P"].apply(
        lambda val: bool(pd.notna(val) and float(val) <= threshold)
    )
    return merged[["variant_id", "chrom", "pos", "beta", "BETA", "P", "rank", "significant"]]


def generate_report(
    out_dir: Path,
    out_report: Path,
    phenotype_column: str,
    mode: str = "simulation",
    gwas_summary_path: Path | None = None,
    filtering_stats_path: Path | None = None,
    branch_a_recovery: dict[str, float | int] | None = None,
    branch_b_recovery: pd.DataFrame | None = None,
) -> None:
    """Write the final Markdown report with mode banner, GWAS metrics, and truth recovery."""
    figures = [
        "fig1_variantes_filtrado.png",
        "fig2_consecuencias_funcionales.png",
        "fig3_pca.png",
        "fig4_manhattan.png",
        "fig5_qq.png",
        "fig6_genotipo_fenotipo.png",
    ]
    banner = (
        "> **MODE: SIMULATION — Synthetic data generated offline; NOT biological evidence.**"
        if mode == "simulation"
        else "> **MODE: REAL — Public 1002 Yeast Genomes dataset (exploratory Branch A / population Branch B).**"
    )
    lines = ["# Final Report — From FASTQ to GWAS", "", banner, ""]
    lines.extend([f"## Trait Analyzed: `{phenotype_column}`", ""])
    lines.append("Model: `PLINK 2 --glm hide-covar` with principal components as covariates.")
    lines.append("")

    if filtering_stats_path is not None and filtering_stats_path.is_file():
        fdf = pd.read_csv(filtering_stats_path, sep="\t", dtype=str)
        lines.extend(["## Branch A Filtering Retention", ""])
        for row in fdf.itertuples(index=False):
            lines.append(f"- `{row.metric}`: `{row.value}`")
        lines.append("")

    if gwas_summary_path is not None and gwas_summary_path.is_file():
        gdf = pd.read_csv(gwas_summary_path, sep="\t", dtype=str)
        if not gdf.empty:
            r = gdf.iloc[0]
            lines.extend(
                [
                    "## Branch B GWAS Summary (Bonferroni Multiple-Testing Correction)",
                    "",
                    f"- Valid ADD tests (`M`): `{r['n_valid_tests']}`",
                    f"- Effective sample size (`max OBS_CT`): `{r['max_obs_ct']}`",
                    f"- Alpha: `{r['alpha']}`",
                    f"- Bonferroni threshold (`alpha / M`): `{r['bonferroni_threshold']}`",
                    f"- Minimum P-value: `{r['min_p']}`",
                    f"- Significant variants (`P <= threshold`): `{r['n_significant']}`",
                    f"- Covariates: `{r['covariates']}`",
                    "",
                ]
            )

    if mode == "simulation" and branch_a_recovery is not None:
        lines.extend(
            [
                "## Simulation Truth Recovery — Branch A",
                "",
                f"- Polymorphic truth sites: `{branch_a_recovery['truth_polymorphic_sites']}`",
                f"- Called & filtered sites: `{branch_a_recovery['called_sites']}`",
                f"- True positives recovered: `{branch_a_recovery['true_positives']}`",
                f"- Precision: `{branch_a_recovery['precision']:.3f}`",
                f"- Recall: `{branch_a_recovery['recall']:.3f}`",
                "",
            ]
        )

    if mode == "simulation" and branch_b_recovery is not None and not branch_b_recovery.empty:
        lines.extend(
            [
                "## Simulation Truth Recovery — Branch B Causal Variants",
                "",
                "| variant_id | chrom | pos | true_beta | est_BETA | P | rank | significant |",
                "|---|---|---:|---:|---:|---:|---:|---|",
            ]
        )
        for row in branch_b_recovery.itertuples(index=False):
            p_str = f"{float(row.P):.3e}" if pd.notna(row.P) else "NA"
            rank_str = str(int(row.rank)) if pd.notna(row.rank) else "NA"
            est_str = str(row.BETA) if pd.notna(row.BETA) else "NA"
            lines.append(
                f"| {row.variant_id} | {row.chrom} | {row.pos} | {row.beta} | "
                f"{est_str} | {p_str} | {rank_str} | {row.significant} |"
            )
        lines.append("")

    lines.extend(["## Figures", ""])
    for fig_name in figures:
        if (out_dir / fig_name).is_file():
            lines.append(f"![{fig_name}]({fig_name})")
            lines.append("")

    out_report.parent.mkdir(parents=True, exist_ok=True)
    out_report.write_text("\n".join(lines), encoding="utf-8")


def main() -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    gwas_path = Path(args.gwas_table)

    plot_filtering(Path(args.filtering_stats), out_dir)
    plot_annotation(Path(args.annotations), out_dir)
    plot_pca(Path(args.pca_eigenvec), out_dir, eigenval_path=args.pca_eigenval)
    plot_manhattan(gwas_path, out_dir, alpha=args.alpha)
    plot_qq(gwas_path, out_dir)
    plot_genotype_phenotype(
        Path(args.matched_samples),
        args.phenotype_column,
        out_dir,
        gwas_path=gwas_path,
        bfile_prefix=args.bfile_prefix,
    )

    branch_a_rec = None
    if args.mode == "simulation" and args.filtered_vcf and args.truth_branch_a:
        branch_a_rec = evaluate_branch_a_recovery(args.filtered_vcf, args.truth_branch_a)

    branch_b_rec = None
    if args.mode == "simulation" and args.truth_causal:
        threshold = args.alpha
        if args.gwas_summary and args.gwas_summary.is_file():
            sdf = pd.read_csv(args.gwas_summary, sep="\t", dtype=str)
            if not sdf.empty and sdf.loc[0, "bonferroni_threshold"] != "NA":
                threshold = float(sdf.loc[0, "bonferroni_threshold"])
        branch_b_rec = evaluate_branch_b_recovery(gwas_path, args.truth_causal, threshold)

    generate_report(
        out_dir=out_dir,
        out_report=Path(args.out_report),
        phenotype_column=args.phenotype_column,
        mode=args.mode,
        gwas_summary_path=args.gwas_summary,
        filtering_stats_path=Path(args.filtering_stats),
        branch_a_recovery=branch_a_rec,
        branch_b_recovery=branch_b_rec,
    )
    print(f"OK: figures and report generated in {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
