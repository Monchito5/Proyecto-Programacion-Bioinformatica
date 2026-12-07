#!/usr/bin/env python3
"""Valida y localiza la matriz de genotipos publicada (BED/BIM/FAM o PGEN/PSAM)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", help="Prefijo de la matriz publicada (sin extensión)")
    parser.add_argument(
        "--format",
        choices=["bed", "pgen"],
        default="bed",
        help="Formato de entrada: bed (BED/BIM/FAM) o pgen (PGEN/PSAM)",
    )
    return parser


def _check_bed_files(prefix: Path) -> list[Path]:
    """Devuelve las rutas de BED, BIM y FAM si existen."""
    return [prefix.with_suffix(suf) for suf in (".bed", ".bim", ".fam")]


def _check_pgen_files(prefix: Path) -> list[Path]:
    """Devuelve las rutas de PGEN, PSAM y PVAR si existen."""
    return [prefix.with_suffix(suf) for suf in (".pgen", ".psam", ".pvar")]


def validate_published_genotypes(prefix: Path, fmt: str = "bed") -> int:
    """Valida que los archivos de la matriz publicada existan y no estén vacíos."""
    if fmt == "bed":
        files = _check_bed_files(prefix)
    else:
        files = _check_pgen_files(prefix)

    missing = [str(f) for f in files if not f.is_file()]
    if missing:
        print(
            f"ERROR: faltan archivos de la matriz publicada ({fmt}): {', '.join(missing)}",
            file=sys.stderr,
        )
        return 2

    empty = [str(f) for f in files if f.stat().st_size == 0]
    if empty:
        print(
            f"ERROR: archivos vacíos en la matriz publicada: {', '.join(empty)}",
            file=sys.stderr,
        )
        return 2

    # Verificar unicidad de IDs en BIM/PSAM (segunda columna)
    id_file = prefix.with_suffix(".bim") if fmt == "bed" else prefix.with_suffix(".psam")
    seen_ids: set[str] = set()
    dup_ids: set[str] = set()
    try:
        with open(id_file, encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                parts = line.split("\t")
                if len(parts) < 2:
                    continue
                sid = parts[1].strip()
                if sid:
                    if sid in seen_ids:
                        dup_ids.add(sid)
                    seen_ids.add(sid)
    except OSError as exc:
        print(f"ERROR: no se puede leer {id_file}: {exc}", file=sys.stderr)
        return 2

    if dup_ids:
        print(
            f"ERROR: IDs duplicados en {id_file}: {sorted(dup_ids)[:10]}",
            file=sys.stderr,
        )
        return 2

    print(f"OK: matriz publicada válida ({fmt}): {prefix} ({len(files)} archivos)")
    return 0


def main() -> int:
    args = build_parser().parse_args()
    return validate_published_genotypes(Path(args.prefix), args.format)


if __name__ == "__main__":
    raise SystemExit(main())
