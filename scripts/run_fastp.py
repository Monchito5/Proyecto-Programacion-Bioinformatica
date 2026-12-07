#!/usr/bin/env python3
"""Ejecuta fastp para control de calidad y trimming de FASTQ pareados."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("r1", help="FASTQ R1 de entrada")
    parser.add_argument("r2", help="FASTQ R2 de entrada")
    parser.add_argument("out_r1", help="FASTQ R1 limpio de salida")
    parser.add_argument("out_r2", help="FASTQ R2 limpio de salida")
    parser.add_argument("out_html", help="Reporte HTML de fastp")
    parser.add_argument("out_json", help="Reporte JSON de fastp")
    parser.add_argument("--qualified-quality-phred", type=int, default=20)
    parser.add_argument("--length-required", type=int, default=50)
    parser.add_argument("--detect-adapter-for-pe", action="store_true")
    return parser


def run_fastp(
    r1: Path,
    r2: Path,
    out_r1: Path,
    out_r2: Path,
    out_html: Path,
    out_json: Path,
    qualified_quality_phred: int = 20,
    length_required: int = 50,
    detect_adapter_for_pe: bool = False,
) -> int:
    """Ejecuta fastp y retorna el código de salida del comando."""
    out_r1.parent.mkdir(parents=True, exist_ok=True)
    out_html.parent.mkdir(parents=True, exist_ok=True)

    cmd = [
        "fastp",
        "--thread", "1",
        "--in1", str(r1),
        "--in2", str(r2),
        "--out1", str(out_r1),
        "--out2", str(out_r2),
        "--html", str(out_html),
        "--json", str(out_json),
        "--qualified-quality-phred", str(qualified_quality_phred),
        "--length-required", str(length_required),
    ]
    if detect_adapter_for_pe:
        cmd.append("--detect-adapter-for-pe")

    try:
        result = subprocess.run(cmd, capture_output=True, text=True)
    except FileNotFoundError as exc:
        print(f"ERROR: fastp no está instalado o no se encuentra en PATH: {exc}", file=sys.stderr)
        return 127
    if result.returncode != 0:
        print(f"ERROR: fastp falló para {r1.name}/{r2.name}", file=sys.stderr)
        print(result.stderr, file=sys.stderr)
        return result.returncode

    if not out_json.is_file():
        print(f"ERROR: reporte JSON no generado: {out_json}", file=sys.stderr)
        return 1
    try:
        with open(out_json, encoding="utf-8") as fh:
            json.load(fh)
    except (json.JSONDecodeError, OSError) as exc:
        print(f"ERROR: JSON de fastp no válido en {out_json}: {exc}", file=sys.stderr)
        return 1

    print(f"OK: fastp completado para {r1.name}/{r2.name}")
    return 0


def main() -> int:
    args = build_parser().parse_args()
    return run_fastp(
        Path(args.r1),
        Path(args.r2),
        Path(args.out_r1),
        Path(args.out_r2),
        Path(args.out_html),
        Path(args.out_json),
        args.qualified_quality_phred,
        args.length_required,
        args.detect_adapter_for_pe,
    )


if __name__ == "__main__":
    raise SystemExit(main())
