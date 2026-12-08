#!/usr/bin/env python3
"""Population quality control with PLINK 2: MAF and sample/variant missingness."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    """Build CLI argument parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bfile_prefix", help="Input BED/BIM/FAM prefix")
    parser.add_argument("out_prefix", help="Output QC BED/BIM/FAM prefix")
    parser.add_argument("--min-maf", type=float, default=0.05)
    parser.add_argument("--max-sample-missing", type=float, default=0.10)
    parser.add_argument("--max-variant-missing", type=float, default=0.10)
    parser.add_argument("--chr-set", type=int, default=16)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory", type=int, default=512)
    return parser


def run_plink2(cmd: list[str], step: str, run_fn=None) -> int:
    """Execute a plink2 command and return its exit code."""
    if run_fn is None:
        run_fn = subprocess.run
    try:
        result = run_fn(cmd, capture_output=True, text=True)
    except FileNotFoundError as exc:
        print(f"ERROR: plink2 not found in PATH ({step}): {exc}", file=sys.stderr)
        return 127
    if result.returncode != 0:
        print(f"ERROR: plink2 {step} failed", file=sys.stderr)
        print(result.stderr, file=sys.stderr)
        return result.returncode
    return 0


def population_qc(
    bfile_prefix: Path,
    out_prefix: Path,
    min_maf: float = 0.05,
    max_sample_missing: float = 0.10,
    max_variant_missing: float = 0.10,
    chr_set: int = 16,
    threads: int = 4,
    memory_mb: int = 512,
    run_fn=None,
) -> int:
    """Run PLINK 2 MAF and missingness QC and return exit code."""
    if run_fn is None:
        run_fn = subprocess.run

    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        "plink2",
        "--bfile", str(bfile_prefix),
        "--chr-set", str(chr_set), "no-xy",
        "--maf", str(min_maf),
        "--mind", str(max_sample_missing),
        "--geno", str(max_variant_missing),
        "--make-bed",
        "--threads", str(threads),
        "--memory", str(memory_mb),
        "--out", str(out_prefix),
    ]
    code = run_plink2(cmd, "qc", run_fn)
    if code != 0:
        return code
    print(f"OK: population QC completed: {out_prefix}")
    return 0


def main() -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args()
    return population_qc(
        Path(args.bfile_prefix),
        Path(args.out_prefix),
        args.min_maf,
        args.max_sample_missing,
        args.max_variant_missing,
        chr_set=args.chr_set,
        threads=args.threads,
        memory_mb=args.memory,
    )


if __name__ == "__main__":
    raise SystemExit(main())
