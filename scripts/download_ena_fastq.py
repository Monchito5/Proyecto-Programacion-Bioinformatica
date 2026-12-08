#!/usr/bin/env python3
"""Descarga FASTQ paired-end desde ENA y verifica integridad (MD5 + gzip)."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import sys
import urllib.error
import urllib.request
from pathlib import Path

import pandas as pd

ENA_FASTQ_API = "https://www.ebi.ac.uk/ena/browser/api/fastq/{accession}"
CHUNK = 1024 * 1024


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", help="TSV con columnas sample_id y run_accession")
    parser.add_argument("outdir", help="Directorio de salida para los FASTQ descargados")
    parser.add_argument(
        "--sample",
        default=None,
        help="Descargar solo esta sample_id (opcional; por defecto todas)",
    )
    return parser


def ena_metadata(accession: str) -> dict:
    """Consulta la API de ENA y devuelve URLs y MD5 de los dos FASTQ."""
    url = ENA_FASTQ_API.format(accession=accession)
    try:
        with urllib.request.urlopen(url, timeout=60) as resp:
            data = json.loads(resp.read().decode("utf-8"))
    except (urllib.error.URLError, json.JSONDecodeError, OSError) as exc:
        raise RuntimeError(f"No se pudo consultar ENA para {accession}: {exc}") from exc
    ftp = data.get("fastq_ftp", "")
    md5 = data.get("fastq_md5", "")
    urls = [u.replace("ftp://", "https://") for u in ftp.split(";") if u]
    sums = [m for m in md5.split(";") if m]
    if len(urls) != 2 or len(sums) != 2:
        raise RuntimeError(
            f"ENA no devolvió exactamente 2 FASTQ para {accession}: urls={len(urls)} md5={len(sums)}"
        )
    return {"urls": urls, "md5": sums}


def _md5_of_file(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest()


def _gzip_ok(path: Path) -> bool:
    try:
        with gzip.open(path, "rb") as fh:
            while fh.read(CHUNK):
                pass
        return True
    except (OSError, gzip.BadGzipFile):
        return False


def download_file(url: str, dest: Path, expected_md5: str) -> None:
    """Descarga url a dest y verifica MD5 e integridad gzip antes de renombrar."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    try:
        with urllib.request.urlopen(url, timeout=120) as resp, open(tmp, "wb") as fh:
            while True:
                chunk = resp.read(CHUNK)
                if not chunk:
                    break
                fh.write(chunk)
        if _md5_of_file(tmp).lower() != expected_md5.lower():
            raise ValueError(
                f"MD5 no coincide para {dest}: esperado {expected_md5}, obtenido {_md5_of_file(tmp)}"
            )
        if not _gzip_ok(tmp):
            raise ValueError(f"Archivo no es un gzip válido: {dest}")
        tmp.replace(dest)
    except BaseException:
        if tmp.exists():
            tmp.unlink()
        raise


def process_sample(sample_id: str, accession: str, outdir: Path) -> dict:
    """Download and verify paired-end FASTQs for one sample; fetch ENA metadata once."""
    files: dict[str, str] = {}
    meta: dict | None = None
    for idx in (1, 2):
        suffix = "_R1.fastq.gz" if idx == 1 else "_R2.fastq.gz"
        dest = outdir / f"{sample_id}{suffix}"
        if dest.is_file() and _gzip_ok(dest):
            print(f"OK: {sample_id} {suffix} already exists and is valid gzip; skipping")
            files[f"fastq_{idx}"] = str(dest)
            continue
        if meta is None:
            meta = ena_metadata(accession)
        url = meta["urls"][idx - 1]
        md5 = meta["md5"][idx - 1]
        download_file(url, dest, md5)
        files[f"fastq_{idx}"] = str(dest)
        files[f"md5_{idx}"] = md5
    return {"sample_id": sample_id, "accession": accession, **files}


def main() -> int:
    args = build_parser().parse_args()
    manifest = Path(args.manifest)
    outdir = Path(args.outdir)
    if not manifest.is_file():
        print(f"ERROR: no existe el manifest {manifest}", file=sys.stderr)
        return 2
    try:
        df = pd.read_csv(manifest, sep="\t", dtype=str).fillna("")
    except Exception as exc:  # noqa: BLE001
        print(f"ERROR: no se puede leer {manifest}: {exc}", file=sys.stderr)
        return 2
    for col in ("sample_id", "run_accession"):
        if df[col].str.strip().eq("").any():
            print(f"ERROR: valores vacíos en {col} de {manifest}", file=sys.stderr)
            return 2
    if args.sample is not None:
        df = df[df["sample_id"].str.strip() == args.sample]
        if df.empty:
            print(f"ERROR: sample_id no encontrado en el manifest: {args.sample}", file=sys.stderr)
            return 2
    outdir.mkdir(parents=True, exist_ok=True)
    for _, row in df.iterrows():
        sample_id = row["sample_id"].strip()
        accession = row["run_accession"].strip()
        try:
            process_sample(sample_id, accession, outdir)
            print(f"OK: {sample_id} ({accession}) descargado y verificado")
        except Exception as exc:  # noqa: BLE001
            print(f"ERROR: falló {sample_id} ({accession}): {exc}", file=sys.stderr)
            return 1
    print(f"OK: {len(df)} muestras descargadas en {outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
