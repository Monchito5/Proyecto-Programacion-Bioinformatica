#!/usr/bin/env python3
"""Validación mínima del manifest TSV antes de iniciar el workflow."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

REQUIRED = {
    "sample_id",
    "run_accession",
    "fastq_1",
    "fastq_2",
    "library_layout",
    "platform",
    "ploidy",
    "is_euploid",
}

ALLOWED_PLOIDY = {"1", "2", "3", "4", "5"}


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "manifest", nargs="?", default="config/samples.tsv"
    )
    parser.add_argument(
        "--check-files", action="store_true",
        help="Verifica que los archivos FASTQ declarados existen",
    )
    return parser


def validate_manifest(path: Path, check_files: bool = False) -> int:
    """Valida el manifest y retorna 0 si es válido, distinto de cero si falla."""
    if not path.is_file():
        print(f"ERROR: no existe {path}", file=sys.stderr)
        return 2

    try:
        df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    except Exception as exc:  # noqa: BLE001
        print(f"ERROR: no se puede leer {path}: {exc}", file=sys.stderr)
        return 2

    missing = REQUIRED - set(df.columns)
    if missing:
        print(
            f"ERROR: faltan columnas en {path}: {sorted(missing)}",
            file=sys.stderr,
        )
        return 2

    if df.empty:
        print(f"ERROR: el manifest {path} no contiene muestras", file=sys.stderr)
        return 2

    for col in ("sample_id", "run_accession", "fastq_1", "fastq_2"):
        if df[col].str.strip().eq("").any():
            print(
                f"ERROR: valores vacíos en columna '{col}' de {path}",
                file=sys.stderr,
            )
            return 2

    if df["sample_id"].duplicated().any():
        dups = sorted(df.loc[df["sample_id"].duplicated(), "sample_id"].tolist())
        print(
            f"ERROR: sample_id duplicado en {path}: {dups[:10]}",
            file=sys.stderr,
        )
        return 2

    if not df["library_layout"].eq("PAIRED").all():
        print(
            f"ERROR: este pipeline mínimo requiere layout PAIRED en {path}",
            file=sys.stderr,
        )
        return 2

    if not df["ploidy"].isin(ALLOWED_PLOIDY).all():
        print(
            f"ERROR: ploidy debe ser uno de {sorted(ALLOWED_PLOIDY)} en {path}",
            file=sys.stderr,
        )
        return 2

    if check_files:
        for col in ("fastq_1", "fastq_2"):
            for value in df[col]:
                if not Path(value).is_file():
                    print(
                        f"ERROR: no existe archivo {value} ({col})",
                        file=sys.stderr,
                    )
                    return 2

    print(f"OK: {len(df)} muestras validadas en {path}")
    return 0


def main() -> int:
    args = build_parser().parse_args()
    return validate_manifest(Path(args.manifest), args.check_files)


if __name__ == "__main__":
    raise SystemExit(main())
