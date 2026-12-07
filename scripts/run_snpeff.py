#!/usr/bin/env python3
"""Anota variantes con SnpEff y genera tabla de consecuencias funcionales."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_vcf", help="VCF filtrado de entrada (.vcf.gz)")
    parser.add_argument("genome_name", help="Nombre del genoma de SnpEff (ej: s288c)")
    parser.add_argument("out_vcf", help="VCF anotado de salida (.vcf.gz)")
    parser.add_argument("out_ann", help="Tabla de consecuencias ANN de salida")
    return parser


def run_snpeff(cmd: list[str], step: str, run_fn=None) -> int:
    """Ejecuta un comando de snpEff y retorna su código de salida."""
    if run_fn is None:
        run_fn = subprocess.run
    try:
        result = run_fn(cmd, capture_output=True, text=True)
    except FileNotFoundError as exc:
        print(f"ERROR: snpEff no encontrado en PATH ({step}): {exc}", file=sys.stderr)
        return 127
    if result.returncode != 0:
        print(f"ERROR: snpEff {step} falló", file=sys.stderr)
        print(result.stderr, file=sys.stderr)
        return result.returncode
    return 0


def annotate_variants(
    input_vcf: Path,
    genome_name: str,
    out_vcf: Path,
    out_ann: Path,
    run_fn=None,
) -> int:
    """Anota variantes con SnpEff y extrae la tabla ANN."""
    if run_fn is None:
        run_fn = subprocess.run

    out_vcf.parent.mkdir(parents=True, exist_ok=True)
    out_ann.parent.mkdir(parents=True, exist_ok=True)

    ann_cmd = [
        "snpEff", "ann",
        "-v", genome_name,
        str(input_vcf),
    ]
    code = run_snpeff(ann_cmd, "ann", run_fn)
    if code != 0:
        return code

    ann_result = run_fn(ann_cmd, capture_output=True)
    with open(out_vcf, "w", encoding="utf-8") as fh:
        fh.write(ann_result.stdout)

    extraer_ann(out_vcf, out_ann)
    print(f"OK: anotación SnpEff completada: {out_vcf}")
    return 0


def extraer_ann(annotated_vcf: Path, out_ann: Path) -> None:
    """Extrae las líneas de consecuencia ANN del VCF anotado a TSV."""
    header = "CHROM\tPOS\tREF\tALT\tANN_Effect\tANN_Impact\tANN_Gene\n"
    lines = [header]
    with open(annotated_vcf, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            chrom, pos, ref, alt = parts[0], parts[1], parts[3], parts[4]
            info = parts[7]
            ann_fields = [f for f in info.split(";") if f.startswith("ANN=")]
            for ann in ann_fields:
                ann_values = ann.split("ANN=")[-1].split("|")
                effect = ann_values[1] if len(ann_values) > 1 else ""
                impact = ann_values[2] if len(ann_values) > 2 else ""
                gene = ann_values[3] if len(ann_values) > 3 else ""
                lines.append(f"{chrom}\t{pos}\t{ref}\t{alt}\t{effect}\t{impact}\t{gene}\n")

    with open(out_ann, "w", encoding="utf-8") as fh:
        fh.writelines(lines)


def main() -> int:
    args = build_parser().parse_args()
    return annotate_variants(
        Path(args.input_vcf),
        args.genome_name,
        Path(args.out_vcf),
        Path(args.out_ann),
    )


if __name__ == "__main__":
    raise SystemExit(main())
