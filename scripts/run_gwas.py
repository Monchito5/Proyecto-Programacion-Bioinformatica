#!/usr/bin/env python3
"""Run PLINK 2 --glm GWAS with PCs as covariates and compute Bonferroni summary."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd


def build_parser() -> argparse.ArgumentParser:
    """Build CLI argument parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bfile_prefix", help="Input QC BED/BIM/FAM prefix")
    parser.add_argument("pheno_file", help="PLINK phenotype TSV (#FID IID <pheno>)")
    parser.add_argument("covar_file", help="PLINK covariates TSV (#FID IID PC1..PCK)")
    parser.add_argument("out_prefix", help="Output prefix for PLINK 2 --glm")
    parser.add_argument("--phenotype-column", default="stress_growth")
    parser.add_argument("--pca-covariates", type=int, default=3)
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--chr-set", type=int, default=16)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory", type=int, default=512)
    parser.add_argument("--out-summary", type=Path, default=None)
    parser.add_argument("--out-hits", type=Path, default=None)
    return parser


def run_plink2(cmd: list[str], step: str, run_fn=None) -> int:
    """Execute a plink2 command and return its exit code."""
    if run_fn is None:
        run_fn = subprocess.run
    try:
        result = run_fn(cmd, capture_output=True, text=True)
    except FileNotFoundError as exc:
        print(f"ERROR: plink2 not found in PATH ({step}): {exc}", file=sys.stderr)
        return 127
    if result.returncode != 0:
        print(f"ERROR: plink2 {step} failed", file=sys.stderr)
        print(result.stderr, file=sys.stderr)
        return result.returncode
    return 0


def summarize_gwas_bonferroni(
    glm_path: Path,
    phenotype_column: str,
    covar_cols: str,
    alpha: float,
    out_summary: Path,
    out_hits: Path,
) -> None:
    """Compute Bonferroni threshold over valid ADD tests and save summary + hits TSVs."""
    df = pd.read_csv(glm_path, sep=r"\s+", dtype=str)
    df.columns = [c.lstrip("#") for c in df.columns]
    if "TEST" in df.columns:
        df = df[df["TEST"] == "ADD"].copy()
    df["P_num"] = pd.to_numeric(df["P"], errors="coerce")
    valid = df[(df["P_num"] > 0.0) & (df["P_num"] <= 1.0)].copy()

    n_valid = len(valid)
    threshold = alpha / n_valid if n_valid > 0 else float("nan")
    min_p = float(valid["P_num"].min()) if n_valid > 0 else float("nan")
    max_obs = (
        int(pd.to_numeric(valid["OBS_CT"], errors="coerce").max())
        if n_valid > 0 and "OBS_CT" in valid.columns
        else 0
    )

    hits = (
        valid[valid["P_num"] <= threshold].sort_values("P_num").drop(columns=["P_num"])
        if n_valid > 0
        else df.iloc[0:0].drop(columns=["P_num"], errors="ignore")
    )
    out_summary.parent.mkdir(parents=True, exist_ok=True)
    out_hits.parent.mkdir(parents=True, exist_ok=True)
    hits.to_csv(out_hits, sep="\t", index=False)

    summary = pd.DataFrame(
        [
            {
                "phenotype": phenotype_column,
                "n_valid_tests": n_valid,
                "alpha": alpha,
                "bonferroni_threshold": f"{threshold:.6e}" if n_valid > 0 else "NA",
                "min_p": f"{min_p:.6e}" if n_valid > 0 else "NA",
                "n_significant": len(hits),
                "max_obs_ct": max_obs,
                "covariates": covar_cols,
            }
        ]
    )
    summary.to_csv(out_summary, sep="\t", index=False)


def gwas(
    bfile_prefix: Path,
    pheno_file: Path,
    covar_file: Path,
    out_prefix: Path,
    phenotype_column: str = "stress_growth",
    pca_covariates: int = 3,
    alpha: float = 0.05,
    chr_set: int = 16,
    threads: int = 4,
    memory_mb: int = 512,
    out_summary: Path | None = None,
    out_hits: Path | None = None,
    run_fn=None,
) -> int:
    """Run plink2 --glm hide-covar with PCs and compute Bonferroni summary."""
    if run_fn is None:
        run_fn = subprocess.run

    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    covar_cols = ",".join(f"PC{i}" for i in range(1, pca_covariates + 1))

    cmd = [
        "plink2",
        "--bfile", str(bfile_prefix),
        "--chr-set", str(chr_set), "no-xy",
        "--pheno", str(pheno_file),
        "--pheno-name", phenotype_column,
        "--covar", str(covar_file),
        "--covar-name", covar_cols,
        "--covar-variance-standardize",
        "--glm", "hide-covar",
        "--threads", str(threads),
        "--memory", str(memory_mb),
        "--out", str(out_prefix),
    ]
    code = run_plink2(cmd, "glm", run_fn)
    if code != 0:
        return code

    glm_path = Path(f"{out_prefix}.{phenotype_column}.glm.linear")
    if not glm_path.is_file():
        print(f"ERROR: expected GWAS output not found: {glm_path}", file=sys.stderr)
        return 1

    summary_path = out_summary or out_prefix.with_name("gwas_summary.tsv")
    hits_path = out_hits or out_prefix.with_name("significant_hits.tsv")
    summarize_gwas_bonferroni(glm_path, phenotype_column, covar_cols, alpha, summary_path, hits_path)
    print(f"OK: GWAS completed: {glm_path}")
    return 0


def main() -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args()
    return gwas(
        Path(args.bfile_prefix),
        Path(args.pheno_file),
        Path(args.covar_file),
        Path(args.out_prefix),
        phenotype_column=args.phenotype_column,
        pca_covariates=args.pca_covariates,
        alpha=args.alpha,
        chr_set=args.chr_set,
        threads=args.threads,
        memory_mb=args.memory,
        out_summary=args.out_summary,
        out_hits=args.out_hits,
    )


if __name__ == "__main__":
    raise SystemExit(main())
