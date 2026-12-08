#!/usr/bin/env python3
"""Alinea FASTQ pareados contra el genoma de referencia con BWA-MEM y produce BAM ordenado."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", help="FASTA de referencia indexado con BWA")
    parser.add_argument("r1", help="FASTQ R1 limpio")
    parser.add_argument("r2", help="FASTQ R2 limpio")
    parser.add_argument("sample_id", help="Identificador canónico de la muestra (campo SM)")
    parser.add_argument("run_accession", help="Accesión de corrida ENA (campo ID del read group)")
    parser.add_argument("platform", help="Plataforma de secuenciación (campo PL)")
    parser.add_argument("out_bam", help="BAM ordenado de salida")
    parser.add_argument("--threads", type=int, default=4)
    return parser


def run_bwa_mem(
    reference: Path,
    r1: Path,
    r2: Path,
    sample_id: str,
    run_accession: str,
    platform: str,
    out_bam: Path,
    threads: int = 4,
    run_fn=None,
) -> int:
    """Ejecuta BWA-MEM + samtools sort y retorna el código de salida."""
    if run_fn is None:
        run_fn = subprocess.run

    out_bam.parent.mkdir(parents=True, exist_ok=True)
    out_sam = out_bam.with_suffix(".sam")

    read_group = (
        r"@RG\tID:" + run_accession +
        r"\tSM:" + sample_id +
        r"\tPL:" + platform
    )

    try:
        bwa = run_fn(
            [
                "bwa", "mem", "-t", str(threads),
                "-R", read_group,
                str(reference),
                str(r1),
                str(r2),
            ],
            capture_output=True,
            text=True,
        )
        if bwa.returncode != 0:
            print(f"ERROR: bwa mem falló para {sample_id}", file=sys.stderr)
            print(bwa.stderr, file=sys.stderr)
            return bwa.returncode

        with open(out_sam, "w", encoding="utf-8") as fh:
            fh.write(bwa.stdout)

        sort = run_fn(
            [
                "samtools", "sort",
                "-m", "64M",
                "-o", str(out_bam),
                "-O", "BAM",
                "-@", str(threads),
                str(out_sam),
            ],
            capture_output=True,
            text=True,
        )
        if sort.returncode != 0:
            print(f"ERROR: samtools sort falló para {sample_id}", file=sys.stderr)
            print(sort.stderr, file=sys.stderr)
            return sort.returncode

        index = run_fn(
            ["samtools", "index", str(out_bam)],
            capture_output=True,
            text=True,
        )
        if index.returncode != 0:
            print(f"ERROR: samtools index falló para {sample_id}", file=sys.stderr)
            print(index.stderr, file=sys.stderr)
            return index.returncode

        out_sam.unlink(missing_ok=True)
        print(f"OK: alineamiento completado para {sample_id}")
        return 0

    except FileNotFoundError as exc:
        print(f"ERROR: bwa o samtools no encontrado en PATH: {exc}", file=sys.stderr)
        return 127


def main() -> int:
    args = build_parser().parse_args()
    return run_bwa_mem(
        Path(args.reference),
        Path(args.r1),
        Path(args.r2),
        args.sample_id,
        args.run_accession,
        args.platform,
        Path(args.out_bam),
        args.threads,
    )


if __name__ == "__main__":
    raise SystemExit(main())
