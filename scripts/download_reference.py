#!/usr/bin/env python3
"""Download S288C reference FASTA and GFF3 and optionally build FAI/BWA indexes."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import shutil
import subprocess
import sys
import urllib.request
from pathlib import Path

CHUNK = 1024 * 1024


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fasta_url", help="Reference FASTA URL")
    parser.add_argument("gff3_url", help="Reference GFF3 URL")
    parser.add_argument("outdir", help="Output directory (e.g. data/reference/)")
    parser.add_argument("--expected-md5-fasta", default=None, help="Expected FASTA MD5")
    parser.add_argument("--expected-md5-gff3", default=None, help="Expected GFF3 MD5")
    parser.add_argument(
        "--no-index",
        action="store_true",
        help="Skip FAI/BWA indexing (handled by shared index_reference rule)",
    )
    return parser


def _md5_of_file(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest()


def download_file(url: str, dest: Path, expected_md5: str | None = None) -> None:
    """Download url to dest, verify MD5 if given, and decompress .gz cleanly."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    is_gzip = url.endswith(".gz")
    tmp = dest.with_suffix(dest.suffix + ".part.gz" if is_gzip else dest.suffix + ".part")
    try:
        with urllib.request.urlopen(url, timeout=120) as resp, open(tmp, "wb") as fh:
            while True:
                chunk = resp.read(CHUNK)
                if not chunk:
                    break
                fh.write(chunk)
        if expected_md5 and _md5_of_file(tmp).lower() != expected_md5.lower():
            raise ValueError(
                f"MD5 mismatch for {dest}: expected {expected_md5}, "
                f"got {_md5_of_file(tmp)}"
            )
        if is_gzip:
            tmp_plain = dest.with_suffix(dest.suffix + ".plain.part")
            try:
                with gzip.open(tmp, "rb") as f_in, open(tmp_plain, "wb") as f_out:
                    shutil.copyfileobj(f_in, f_out)
                tmp_plain.replace(dest)
            finally:
                tmp_plain.unlink(missing_ok=True)
        else:
            tmp.replace(dest)
    finally:
        tmp.unlink(missing_ok=True)


def index_fasta(fasta: Path, run_fn=None) -> None:
    """Build samtools FAI and BWA-MEM indexes for a FASTA file."""
    if run_fn is None:
        run_fn = subprocess.run
    fai = run_fn(["samtools", "faidx", str(fasta)], capture_output=True, text=True)
    if fai.returncode != 0:
        raise RuntimeError(f"samtools faidx failed: {fai.stderr}")
    bwa = run_fn(["bwa", "index", str(fasta)], capture_output=True, text=True)
    if bwa.returncode != 0:
        raise RuntimeError(f"bwa index failed: {bwa.stderr}")


def main() -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    fasta_path = outdir / "s288c.fa"
    gff3_path = outdir / "s288c.gff3"

    try:
        download_file(args.fasta_url, fasta_path, args.expected_md5_fasta)
        download_file(args.gff3_url, gff3_path, args.expected_md5_gff3)
    except Exception as exc:  # noqa: BLE001
        print(f"ERROR: reference download failed: {exc}", file=sys.stderr)
        return 1

    if not fasta_path.is_file() or fasta_path.stat().st_size == 0:
        print(f"ERROR: missing or empty FASTA: {fasta_path}", file=sys.stderr)
        return 1
    if not gff3_path.is_file() or gff3_path.stat().st_size == 0:
        print(f"ERROR: missing or empty GFF3: {gff3_path}", file=sys.stderr)
        return 1

    if not args.no_index:
        try:
            index_fasta(fasta_path)
        except Exception as exc:  # noqa: BLE001
            print(f"ERROR: reference indexing failed: {exc}", file=sys.stderr)
            return 1

    print(f"OK: reference prepared in {outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
