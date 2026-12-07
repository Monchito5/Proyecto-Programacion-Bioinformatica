#!/usr/bin/env python3
"""Control de calidad poblacional con PLINK 2: MAF, missingness, SNPs bialélicos."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bfile_prefix", help="Prefijo BED/BIM/FAM de entrada")
    parser.add_argument("out_prefix", help="Prefijo de salida para el dataset QC")
    parser.add_argument("--min-maf", type=float, default=0.05)
    parser.add_argument("--max-sample-missing", type=float, default=0.10)
    parser.add_argument("--max-variant-missing", type=float, default=0.10)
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


def population_qc(
    bfile_prefix: Path,
    out_prefix: Path,
    min_maf: float = 0.05,
    max_sample_missing: float = 0.10,
    max_variant_missing: float = 0.10,
    run_fn=None,
) -> int:
    """Ejecuta QC poblacional y retorna el código de salida."""
    if run_fn is None:
        run_fn = subprocess.run

    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    steps = [
        (
            [
                "plink2",
                "--bfile", str(bfile_prefix),
                "--maf", str(min_maf),
                "--mind", str(max_sample_missing),
                "--geno", str(max_variant_missing),
                "--make-bed",
                "--out", str(out_prefix),
            ],
            "qc",
        ),
    ]

    for cmd, step in steps:
        code = run_plink2(cmd, step, run_fn)
        if code != 0:
            return code

    print(f"OK: QC poblacional completado: {out_prefix}")
    return 0


def main() -> int:
    args = build_parser().parse_args()
    return population_qc(
        Path(args.bfile_prefix),
        Path(args.out_prefix),
        args.min_maf,
        args.max_sample_missing,
        args.max_variant_missing,
    )


if __name__ == "__main__":
    raise SystemExit(main())
