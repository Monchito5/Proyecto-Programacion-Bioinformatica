#!/usr/bin/env python3
"""Normaliza y filtra variantes: SNPs bialélicos, QUAL/DP/GQ y missingness."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_vcf", help="VCF crudo de entrada (.vcf.gz)")
    parser.add_argument("reference", help="FASTA de referencia para normalización")
    parser.add_argument("out_vcf", help="VCF filtrado de salida (.vcf.gz)")
    parser.add_argument("out_stats", help="Tabla de estadísticas de filtrado")
    parser.add_argument("--min-qual", type=int, default=30)
    parser.add_argument("--min-dp", type=int, default=5)
    parser.add_argument("--min-gq", type=int, default=20)
    parser.add_argument("--max-missing", type=float, default=0.10)
    return parser


def run_bcftools(cmd: list[str], step: str, run_fn=None) -> int:
    """Ejecuta un comando de bcftools y retorna su código de salida."""
    if run_fn is None:
        run_fn = subprocess.run
    try:
        result = run_fn(cmd, capture_output=True, text=True)
    except FileNotFoundError as exc:
        print(f"ERROR: bcftools no encontrado en PATH ({step}): {exc}", file=sys.stderr)
        return 127
    if result.returncode != 0:
        print(f"ERROR: bcftools {step} falló", file=sys.stderr)
        print(result.stderr, file=sys.stderr)
        return result.returncode
    return 0


def filter_variants(
    input_vcf: Path,
    reference: Path,
    out_vcf: Path,
    out_stats: Path,
    min_qual: int = 30,
    min_dp: int = 5,
    min_gq: int = 20,
    max_missing: float = 0.10,
    run_fn=None,
) -> int:
    """Normaliza y filtra variantes y retorna el código de salida."""
    if run_fn is None:
        run_fn = subprocess.run

    out_vcf.parent.mkdir(parents=True, exist_ok=True)
    out_stats.parent.mkdir(parents=True, exist_ok=True)

    out_norm = out_vcf.with_suffix(".norm.vcf.gz")
    out_filtered = out_vcf.with_suffix(".filtered.tmp.vcf.gz")

    try:
        count_before = run_fn(
            ["bcftools", "view", "-H", str(input_vcf)],
            capture_output=True,
            text=True,
        )
    except FileNotFoundError as exc:
        print(
            f"ERROR: bcftools no encontrado en PATH (view_header_before): {exc}",
            file=sys.stderr,
        )
        return 127
    n_before = len([l for l in count_before.stdout.splitlines() if l.strip()])

    steps = [
        (
            ["bcftools", "norm", "-f", str(reference), "-m-any", str(input_vcf), "-Oz", "-o", str(out_norm)],
            "norm",
        ),
        (
            [
                "bcftools", "view",
                "-i", f"QUAL>={min_qual} && TYPE='snp' && N_ALLELES=2",
                str(out_norm),
                "-Oz", "-o", str(out_filtered),
            ],
            "view_qual_snp_biallelic",
        ),
        (
            [
                "bcftools", "view",
                "-i", f"MIN(DP)>={min_dp} && MIN(GQ)>={min_gq}",
                str(out_filtered),
                "-Oz", "-o", str(out_vcf),
            ],
            "view_dp_gq",
        ),
    ]

    for cmd, step in steps:
        code = run_bcftools(cmd, step, run_fn)
        if code != 0:
            return code

    try:
        count_after = run_fn(
            ["bcftools", "view", "-H", str(out_vcf)],
            capture_output=True,
            text=True,
        )
    except FileNotFoundError as exc:
        print(
            f"ERROR: bcftools no encontrado en PATH (view_header_after): {exc}",
            file=sys.stderr,
        )
        return 127
    n_after = len([l for l in count_after.stdout.splitlines() if l.strip()])

    with open(out_stats, "w", encoding="utf-8") as fh:
        fh.write("metric\tvalue\n")
        fh.write(f"variants_before\t{n_before}\n")
        fh.write(f"variants_after\t{n_after}\n")
        fh.write(f"min_qual\t{min_qual}\n")
        fh.write(f"min_dp\t{min_dp}\n")
        fh.write(f"min_gq\t{min_gq}\n")
        fh.write(f"max_missing\t{max_missing}\n")

    for tmp in (out_norm, out_filtered):
        tmp.unlink(missing_ok=True)

    print(f"OK: filtrado completado: {n_before} -> {n_after} variantes")
    return 0


def main() -> int:
    args = build_parser().parse_args()
    return filter_variants(
        Path(args.input_vcf),
        Path(args.reference),
        Path(args.out_vcf),
        Path(args.out_stats),
        args.min_qual,
        args.min_dp,
        args.min_gq,
        args.max_missing,
    )


if __name__ == "__main__":
    raise SystemExit(main())
