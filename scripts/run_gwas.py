#!/usr/bin/env python3
"""Ejecuta GWAS de regresión lineal con PLINK 2 --glm ajustado por PCs."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bfile_prefix", help="Prefijo BED/BIM/FAM de entrada (post-QC)")
    parser.add_argument("pheno_file", help="TSV PLINK fenotipo: FID IID Phenotype")
    parser.add_argument("covar_file", help="TSV PLINK covariables: FID IID PC1..PCK")
    parser.add_argument("out_prefix", help="Prefijo de salida para la tabla GWAS")
    parser.add_argument("--pca-covariates", type=int, default=3)
    return parser


def run_plink2(cmd: list[str], step: str, run_fn=None) -> int:
    """Ejecuta un comando de plink2 y retorna su código de salida."""
    if run_fn is None:
        run_fn = subprocess.run
    try:
        result = run_fn(cmd, capture_output=True, text=True)
    except FileNotFoundError as exc:
        print(f"ERROR: plink2 no encontrado en PATH ({step}): {exc}", file=sys.stderr)
        return 127
    if result.returncode != 0:
        print(f"ERROR: plink2 {step} falló", file=sys.stderr)
        print(result.stderr, file=sys.stderr)
        return result.returncode
    return 0


def gwas(
    bfile_prefix: Path,
    pheno_file: Path,
    covar_file: Path,
    out_prefix: Path,
    pca_covariates: int = 3,
    run_fn=None,
) -> int:
    """Ejecuta plink2 --glm con PCs como covariables y retorna el código de salida."""
    if run_fn is None:
        run_fn = subprocess.run

    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    covar_cols = ",".join(f"PC{i}" for i in range(1, pca_covariates + 1))

    cmd = [
        "plink2",
        "--bfile", str(bfile_prefix),
        "--pheno", str(pheno_file),
        "--covar", str(covar_file),
        "--covar-col", covar_cols,
        "--glm", "hide-codar",
        "--out", str(out_prefix),
    ]
    code = run_plink2(cmd, "glm", run_fn)
    if code != 0:
        return code

    print(f"OK: GWAS completado: {out_prefix}.glm.linear")
    return 0


def main() -> int:
    args = build_parser().parse_args()
    return gwas(
        Path(args.bfile_prefix),
        Path(args.pheno_file),
        Path(args.covar_file),
        Path(args.out_prefix),
        args.pca_covariates,
    )


if __name__ == "__main__":
    raise SystemExit(main())
