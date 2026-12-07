#!/usr/bin/env python3
"""Descarga el genoma de referencia S288C (FASTA y GFF3) y genera índices."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import shutil
import subprocess
import sys
import urllib.error
import urllib.request
from pathlib import Path

CHUNK = 1024 * 1024


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fasta_url", help="URL del FASTA de referencia")
    parser.add_argument("gff3_url", help="URL del GFF3 de referencia")
    parser.add_argument("outdir", help="Directorio de salida (data/reference/)")
    parser.add_argument(
        "--expected-md5-fasta", default=None, help="MD5 esperado del FASTA"
    )
    parser.add_argument(
        "--expected-md5-gff3", default=None, help="MD5 esperado del GFF3"
    )
    return parser


def _md5_of_file(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest()


def download_file(url: str, dest: Path, expected_md5: str | None = None) -> None:
    """Descarga url a dest y opcionalmente verifica MD5. Si la URL termina en .gz, descomprime."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    is_gzip = url.endswith(".gz")
    tmp_gz = dest.with_suffix(dest.suffix + ".part.gz")
    tmp = tmp_gz if is_gzip else dest.with_suffix(dest.suffix + ".part")
    try:
        with urllib.request.urlopen(url, timeout=120) as resp, open(tmp, "wb") as fh:
            while True:
                chunk = resp.read(CHUNK)
                if not chunk:
                    break
                fh.write(chunk)
        if expected_md5 and _md5_of_file(tmp).lower() != expected_md5.lower():
            raise ValueError(
                f"MD5 no coincide para {dest}: esperado {expected_md5}, "
                f"obtenido {_md5_of_file(tmp)}"
            )
        if is_gzip:
            with gzip.open(tmp, "rb") as f_in, open(dest, "wb") as f_out:
                shutil.copyfileobj(f_in, f_out)
        else:
            tmp.replace(dest)
    except BaseException:
        if tmp.exists():
            tmp.unlink()
        raise


def index_fasta(fasta: Path) -> None:
    """Genera el índice FAI y los índices BWA-MEM del FASTA."""
    fai = subprocess.run(
        ["samtools", "faidx", str(fasta)],
        capture_output=True,
        text=True,
    )
    if fai.returncode != 0:
        raise RuntimeError(f"samtools faidx falló: {fai.stderr}")
    for prefix in (fasta,):
        bwa = subprocess.run(
            ["bwa", "index", str(prefix)],
            capture_output=True,
            text=True,
        )
        if bwa.returncode != 0:
            raise RuntimeError(f"bwa index falló: {bwa.stderr}")


def main() -> int:
    args = build_parser().parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    fasta_path = outdir / "s288c.fa"
    gff3_path = outdir / "s288c.gff3"

    try:
        download_file(args.fasta_url, fasta_path, args.expected_md5_fasta)
        download_file(args.gff3_url, gff3_path, args.expected_md5_gff3)
    except Exception as exc:  # noqa: BLE001
        print(f"ERROR: descarga de referencia falló: {exc}", file=sys.stderr)
        return 1

    if not fasta_path.is_file() or fasta_path.stat().st_size == 0:
        print(f"ERROR: FASTA vacío o ausente: {fasta_path}", file=sys.stderr)
        return 1
    if not gff3_path.is_file() or gff3_path.stat().st_size == 0:
        print(f"ERROR: GFF3 vacío o ausente: {gff3_path}", file=sys.stderr)
        return 1

    try:
        index_fasta(fasta_path)
    except Exception as exc:  # noqa: BLE001
        print(f"ERROR: indexación de referencia falló: {exc}", file=sys.stderr)
        return 1

    print(f"OK: referencia preparada en {outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
