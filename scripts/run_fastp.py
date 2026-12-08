#!/usr/bin/env python3
"""Run fastp quality control and adapter trimming on paired-end FASTQ reads."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    """Build CLI argument parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("r1", help="Input R1 FASTQ")
    parser.add_argument("r2", help="Input R2 FASTQ")
    parser.add_argument("out_r1", help="Output clean R1 FASTQ")
    parser.add_argument("out_r2", help="Output clean R2 FASTQ")
    parser.add_argument("out_html", help="Output fastp HTML report")
    parser.add_argument("out_json", help="Output fastp JSON report")
    parser.add_argument("--qualified-quality-phred", type=int, default=20)
    parser.add_argument("--length-required", type=int, default=50)
    parser.add_argument("--detect-adapter-for-pe", action="store_true")
    parser.add_argument("--threads", type=int, default=4)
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
    threads: int = 4,
    run_fn=None,
) -> int:
    """Execute fastp and validate that its JSON report is parseable."""
    if run_fn is None:
        run_fn = subprocess.run

    out_r1.parent.mkdir(parents=True, exist_ok=True)
    out_html.parent.mkdir(parents=True, exist_ok=True)

    cmd = [
        "fastp",
        "--thread", str(threads),
        "--in1", str(r1),
        "--in2", str(r2),
        "--out1", str(out_r1),
        "--out2", str(out_r2),
        "--html", str(out_html),
        "--json", str(out_json),
        "--qualified_quality_phred", str(qualified_quality_phred),
        "--length_required", str(length_required),
    ]
    if detect_adapter_for_pe:
        cmd.append("--detect_adapter_for_pe")

    try:
        result = run_fn(cmd, capture_output=True, text=True)
    except FileNotFoundError as exc:
        print(f"ERROR: fastp not found in PATH: {exc}", file=sys.stderr)
        return 127
    if result.returncode != 0:
        print(f"ERROR: fastp failed for {r1.name}/{r2.name}", file=sys.stderr)
        print(result.stderr, file=sys.stderr)
        return result.returncode

    if not out_json.is_file():
        print(f"ERROR: fastp JSON report not generated: {out_json}", file=sys.stderr)
        return 1
    try:
        with open(out_json, encoding="utf-8") as fh:
            json.load(fh)
    except (json.JSONDecodeError, OSError) as exc:
        print(f"ERROR: invalid fastp JSON in {out_json}: {exc}", file=sys.stderr)
        return 1

    print(f"OK: fastp completed for {r1.name}/{r2.name}")
    return 0


def main() -> int:
    """CLI entrypoint."""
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
        args.threads,
    )


if __name__ == "__main__":
    raise SystemExit(main())
