#!/usr/bin/env python3
"""BAM processing: sort -n, fixmate, coordinate sort, markdup, index, quickcheck, metrics."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    """Build CLI argument parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_bam", help="Input aligned BAM")
    parser.add_argument("sample_id", help="Canonical sample identifier")
    parser.add_argument("out_bam", help="Output processed coordinate-sorted BAM")
    parser.add_argument("out_bai", help="Output BAM index (.bai)")
    parser.add_argument("out_flagstat", help="Output samtools flagstat text file")
    parser.add_argument("out_coverage", help="Output samtools coverage TSV file")
    parser.add_argument("--threads", type=int, default=4)
    return parser


def _run_samtools(cmd: list[str], step: str, run_fn):
    """Run a samtools subcommand and return (returncode, result)."""
    try:
        result = run_fn(cmd, capture_output=True, text=True)
    except FileNotFoundError as exc:
        print(f"ERROR: samtools not found in PATH ({step}): {exc}", file=sys.stderr)
        return 127, None
    if result.returncode != 0:
        print(f"ERROR: samtools {step} failed", file=sys.stderr)
        print(result.stderr, file=sys.stderr)
        return result.returncode, result
    return 0, result


def process_bam(
    input_bam: Path,
    sample_id: str,
    out_bam: Path,
    out_bai: Path,
    out_flagstat: Path,
    out_coverage: Path,
    threads: int = 4,
    run_fn=None,
) -> int:
    """Execute sort -n -> fixmate -> sort -> markdup -> index -> quickcheck -> metrics."""
    if run_fn is None:
        run_fn = subprocess.run

    if not input_bam.is_file():
        print(f"ERROR: input BAM not found: {input_bam}", file=sys.stderr)
        return 2

    out_bam.parent.mkdir(parents=True, exist_ok=True)
    out_flagstat.parent.mkdir(parents=True, exist_ok=True)
    out_coverage.parent.mkdir(parents=True, exist_ok=True)

    stem = out_bam.with_suffix("")
    tmp_qname = Path(f"{stem}.qname.tmp.bam")
    tmp_fixmate = Path(f"{stem}.fixmate.tmp.bam")
    tmp_coord = Path(f"{stem}.coord.tmp.bam")

    try:
        steps = [
            (["samtools", "sort", "-n", "-m", "64M", "-@", str(threads), "-o", str(tmp_qname), str(input_bam)], "sort_qname"),
            (["samtools", "fixmate", "-m", str(tmp_qname), str(tmp_fixmate)], "fixmate"),
            (["samtools", "sort", "-m", "64M", "-@", str(threads), "-o", str(tmp_coord), str(tmp_fixmate)], "sort_coord"),
            (["samtools", "markdup", "-@", str(threads), str(tmp_coord), str(out_bam)], "markdup"),
            (["samtools", "index", "-@", str(threads), str(out_bam), str(out_bai)], "index"),
            (["samtools", "quickcheck", str(out_bam)], "quickcheck"),
        ]
        for cmd, step in steps:
            code, _ = _run_samtools(cmd, step, run_fn)
            if code != 0:
                return code

        code, flag_res = _run_samtools(["samtools", "flagstat", str(out_bam)], "flagstat", run_fn)
        if code != 0:
            return code
        out_flagstat.write_text(flag_res.stdout, encoding="utf-8")

        code, cov_res = _run_samtools(["samtools", "coverage", str(out_bam)], "coverage", run_fn)
        if code != 0:
            return code
        out_coverage.write_text(cov_res.stdout, encoding="utf-8")
    finally:
        for tmp in (tmp_qname, tmp_fixmate, tmp_coord):
            tmp.unlink(missing_ok=True)

    print(f"OK: BAM processed for {sample_id}")
    return 0


def main() -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args()
    return process_bam(
        Path(args.input_bam),
        args.sample_id,
        Path(args.out_bam),
        Path(args.out_bai),
        Path(args.out_flagstat),
        Path(args.out_coverage),
        threads=args.threads,
    )


if __name__ == "__main__":
    raise SystemExit(main())
