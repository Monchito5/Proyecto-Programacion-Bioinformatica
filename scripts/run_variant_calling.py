#!/usr/bin/env python3
"""Llamado conjunto de variantes con BCFtools mpileup/call sobre BAMs de una cohorte."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", help="FASTA de referencia indexado")
    parser.add_argument("bam_list", help="Archivo de texto con una ruta BAM por línea")
    parser.add_argument("out_vcf", help="VCF crudo de salida (.vcf.gz)")
    parser.add_argument("--ploidy", default="2", help="Ploidía para el llamado de variantes")
    parser.add_argument("--min-mapq", type=int, default=20)
    parser.add_argument("--min-baseq", type=int, default=20)
    parser.add_argument("--min-qual", type=int, default=30)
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


def joint_variant_calling(
    reference: Path,
    bam_list: Path,
    out_vcf: Path,
    ploidy: str = "2",
    min_mapq: int = 20,
    min_baseq: int = 20,
    min_qual: int = 30,
    run_fn=None,
) -> int:
    """Ejecuta mpileup + call y retorna el código de salida."""
    if run_fn is None:
        run_fn = subprocess.run

    out_vcf.parent.mkdir(parents=True, exist_ok=True)
    out_bcf = out_vcf.with_suffix(".bcf")

    if not bam_list.is_file():
        print(f"ERROR: lista de BAMs no existe: {bam_list}", file=sys.stderr)
        return 2
    if bam_list.stat().st_size == 0:
        print(f"ERROR: lista de BAMs está vacía: {bam_list}", file=sys.stderr)
        return 2

    mpileup_cmd = [
        "bcftools", "mpileup",
        "-f", str(reference),
        "-b", str(bam_list),
        "-Q", str(min_baseq),
        "-q", str(min_mapq),
        "-Ou",
    ]
    code = run_bcftools(mpileup_cmd, "mpileup", run_fn)
    if code != 0:
        return code

    mpileup_result = run_fn(mpileup_cmd, capture_output=True)
    with open(out_bcf, "wb") as fh:
        fh.write(mpileup_result.stdout)

    call_cmd = [
        "bcftools", "call",
        "-mv", "-Oz", "-o", str(out_vcf),
        "--ploidy", str(ploidy),
        str(out_bcf),
    ]
    code = run_bcftools(call_cmd, "call", run_fn)
    if code != 0:
        return code

    out_bcf.unlink(missing_ok=True)
    print(f"OK: llamado conjunto completado: {out_vcf}")
    return 0


def main() -> int:
    args = build_parser().parse_args()
    return joint_variant_calling(
        Path(args.reference),
        Path(args.bam_list),
        Path(args.out_vcf),
        args.ploidy,
        args.min_mapq,
        args.min_baseq,
        args.min_qual,
    )


if __name__ == "__main__":
    raise SystemExit(main())
