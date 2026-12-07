#!/usr/bin/env python3
"""Ejecuta LD pruning y PCA con PLINK 2 sobre el dataset QC."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bfile_prefix", help="Prefijo BED/BIM/FAM de entrada (post-QC)")
    parser.add_argument("out_prefix", help="Prefijo de salida para eigenvec/eigenval")
    parser.add_argument("--pca-components", type=int, default=10)
    parser.add_argument("--ld-window", type=int, default=50)
    parser.add_argument("--ld-step", type=int, default=5)
    parser.add_argument("--ld-r2", type=float, default=0.2)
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


def pca(
    bfile_prefix: Path,
    out_prefix: Path,
    pca_components: int = 10,
    ld_window: int = 50,
    ld_step: int = 5,
    ld_r2: float = 0.2,
    run_fn=None,
) -> int:
    """Ejecuta LD pruning + PCA y retorna el código de salida."""
    if run_fn is None:
        run_fn = subprocess.run

    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    prune_prefix = out_prefix.with_name(out_prefix.name + ".prune")

    ld_prune_cmd = [
        "plink2",
        "--bfile", str(bfile_prefix),
        "--indep-pairwise", str(ld_window), str(ld_step), str(ld_r2),
        "--out", str(prune_prefix),
    ]
    code = run_plink2(ld_prune_cmd, "ld_prune", run_fn)
    if code != 0:
        return code

    pca_cmd = [
        "plink2",
        "--bfile", str(bfile_prefix),
        "--extract", str(prune_prefix.with_suffix(".prune.in")),
        "--pca", str(pca_components),
        "vars",
        "--out", str(out_prefix),
    ]
    code = run_plink2(pca_cmd, "pca", run_fn)
    if code != 0:
        return code

    print(f"OK: PCA completado: {out_prefix}.eigenvec / {out_prefix}.eigenval")
    return 0


def main() -> int:
    args = build_parser().parse_args()
    return pca(
        Path(args.bfile_prefix),
        Path(args.out_prefix),
        args.pca_components,
        args.ld_window,
        args.ld_step,
        args.ld_r2,
    )


if __name__ == "__main__":
    raise SystemExit(main())
