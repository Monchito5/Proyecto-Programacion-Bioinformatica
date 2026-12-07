#!/usr/bin/env python3
"""Procesamiento de BAM: sort, fixmate, markdup, index y métricas con SAMtools."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_bam", help="BAM de entrada (alineado, sin ordenar)")
    parser.add_argument("sample_id", help="Identificador canónico de la muestra")
    parser.add_argument("out_bam", help="BAM ordenado y procesado de salida")
    parser.add_argument("out_bai", help="Índice BAM de salida (.bai)")
    parser.add_argument("out_flagstat", help="Archivo de métricas flagstat")
    parser.add_argument("out_coverage", help="Archivo de cobertura por cromosoma")
    return parser


def run_samtools(cmd: list[str], step: str, run_fn=None) -> int:
    """Ejecuta un comando de samtools y retorna su código de salida."""
    if run_fn is None:
        run_fn = subprocess.run
    try:
        result = run_fn(cmd, capture_output=True, text=True)
    except FileNotFoundError as exc:
        print(f"ERROR: samtools no encontrado en PATH ({step}): {exc}", file=sys.stderr)
        return 127
    if result.returncode != 0:
        print(f"ERROR: samtools {step} falló", file=sys.stderr)
        print(result.stderr, file=sys.stderr)
        return result.returncode
    return 0


def process_bam(
    input_bam: Path,
    sample_id: str,
    out_bam: Path,
    out_bai: Path,
    out_flagstat: Path,
    out_coverage: Path,
    run_fn=None,
) -> int:
    """Ejecuta la cadena de procesamiento BAM y retorna el código de salida."""
    if run_fn is None:
        run_fn = subprocess.run

    out_bam.parent.mkdir(parents=True, exist_ok=True)

    out_sorted = out_bam.with_suffix(".sorted.bam")
    out_fixmate = out_bam.with_suffix(".fixmate.bam")
    out_markdup = out_bam.with_suffix(".markdup.bam")

    steps = [
        (["samtools", "sort", "-o", str(out_sorted), str(input_bam)], "sort"),
        (
            ["samtools", "fixmate", "-m", str(out_sorted), str(out_fixmate)],
            "fixmate",
        ),
        (
            ["samtools", "markdup", "-r", str(out_fixmate), str(out_markdup)],
            "markdup",
        ),
    ]

    for cmd, step in steps:
        code = run_samtools(cmd, step, run_fn)
        if code != 0:
            return code

    out_markdup.replace(out_bam)

    code = run_samtools(
        ["samtools", "index", str(out_bam), str(out_bai)], "index", run_fn
    )
    if code != 0:
        return code

    flagstat_cmd = ["samtools", "flagstat", str(out_bam)]
    code = run_samtools(flagstat_cmd, "flagstat", run_fn)
    if code != 0:
        return code
    Path(out_flagstat).write_text(
        run_fn(flagstat_cmd, capture_output=True, text=True).stdout,
        encoding="utf-8",
    )

    coverage_cmd = ["samtools", "coverage", str(out_bam)]
    code = run_samtools(coverage_cmd, "coverage", run_fn)
    if code != 0:
        return code
    Path(out_coverage).write_text(
        run_fn(coverage_cmd, capture_output=True, text=True).stdout,
        encoding="utf-8",
    )

    for tmp in (out_sorted, out_fixmate, out_markdup):
        tmp.unlink(missing_ok=True)

    print(f"OK: BAM procesado para {sample_id}")
    return 0


def main() -> int:
    args = build_parser().parse_args()
    return process_bam(
        Path(args.input_bam),
        args.sample_id,
        Path(args.out_bam),
        Path(args.out_bai),
        Path(args.out_flagstat),
        Path(args.out_coverage),
    )


if __name__ == "__main__":
    raise SystemExit(main())
