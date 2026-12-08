#!/usr/bin/env python3
"""Sample manifest TSV validation before launching the workflow."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from scripts.lib.contracts import require_columns, require_unique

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

ALLOWED_PLOIDY = {"1", "2"}


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", nargs="?", default="config/samples.tsv")
    parser.add_argument(
        "--check-files",
        action="store_true",
        help="Verify that declared FASTQ files exist on disk",
    )
    return parser


def validate_manifest(path: Path, check_files: bool = False) -> int:
    """Validate sample manifest TSV and return 0 if valid, non-zero otherwise."""
    if not path.is_file():
        print(f"ERROR: manifest not found: {path}", file=sys.stderr)
        return 2

    try:
        df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    except Exception as exc:  # noqa: BLE001
        print(f"ERROR: cannot read {path}: {exc}", file=sys.stderr)
        return 2

    try:
        require_columns(df.columns, REQUIRED)
    except ValueError as exc:
        print(f"ERROR: {path}: {exc}", file=sys.stderr)
        return 2

    if df.empty:
        print(f"ERROR: manifest {path} contains no samples", file=sys.stderr)
        return 2

    for col in ("sample_id", "run_accession", "fastq_1", "fastq_2"):
        if df[col].str.strip().eq("").any():
            print(
                f"ERROR: empty values in column '{col}' of {path}",
                file=sys.stderr,
            )
            return 2

    try:
        require_unique(df["sample_id"].tolist(), "sample_id")
    except ValueError as exc:
        print(f"ERROR: {path}: {exc}", file=sys.stderr)
        return 2

    if not df["library_layout"].eq("PAIRED").all():
        print(
            f"ERROR: pipeline requires PAIRED library_layout in {path}",
            file=sys.stderr,
        )
        return 2

    if not df["ploidy"].isin(ALLOWED_PLOIDY).all():
        print(
            f"ERROR: Branch A ploidy must be one of {sorted(ALLOWED_PLOIDY)} in {path}",
            file=sys.stderr,
        )
        return 2

    if check_files:
        for col in ("fastq_1", "fastq_2"):
            for value in df[col]:
                if not Path(value).is_file():
                    print(
                        f"ERROR: missing FASTQ file {value} ({col})",
                        file=sys.stderr,
                    )
                    return 2

    print(f"OK: {len(df)} samples validated in {path}")
    return 0


def main() -> int:
    args = build_parser().parse_args()
    return validate_manifest(Path(args.manifest), args.check_files)


if __name__ == "__main__":
    raise SystemExit(main())
