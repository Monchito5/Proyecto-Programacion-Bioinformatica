#!/usr/bin/env python3
"""Normalize variants, mark low-quality GTs as missing, and filter biallelic SNPs."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    """Build CLI argument parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_vcf", help="Input raw VCF (.vcf.gz)")
    parser.add_argument("reference", help="Reference FASTA for normalization")
    parser.add_argument("out_vcf", help="Output filtered VCF (.vcf.gz)")
    parser.add_argument("out_stats", help="Output filtering statistics TSV")
    parser.add_argument("--min-qual", type=int, default=30)
    parser.add_argument("--min-dp", type=int, default=5)
    parser.add_argument("--min-gq", type=int, default=20)
    parser.add_argument("--max-missing", type=float, default=0.10)
    return parser


def _run_bcftools(cmd: list[str], step: str, run_fn) -> tuple[int, object]:
    """Run a bcftools subcommand and return (returncode, result)."""
    try:
        result = run_fn(cmd, capture_output=True, text=True)
    except FileNotFoundError as exc:
        print(f"ERROR: bcftools not found in PATH ({step}): {exc}", file=sys.stderr)
        return 127, None
    if result.returncode != 0:
        print(f"ERROR: bcftools {step} failed", file=sys.stderr)
        print(result.stderr, file=sys.stderr)
        return result.returncode, result
    return 0, result


def _count_variants(vcf_path: Path, step: str, run_fn) -> tuple[int, int]:
    """Count non-header variant records in a VCF file."""
    code, res = _run_bcftools(["bcftools", "view", "-H", str(vcf_path)], step, run_fn)
    if code != 0 or res is None:
        return code, 0
    count = len([ln for ln in res.stdout.splitlines() if ln.strip()])
    return 0, count


def filter_variants(
    input_vcf: Path,
    reference: Path,
    out_vcf: Path,
    out_stats: Path,
    min_qual: int = 30,
    min_dp: int = 5,
    min_gq: int = 20,
    max_missing: float = 0.10,
    run_fn=None,
) -> int:
    """Run norm -> site SNP filter -> set-GT missing -> F_MISSING filter -> index."""
    if run_fn is None:
        run_fn = subprocess.run

    if not input_vcf.is_file():
        print(f"ERROR: input VCF not found: {input_vcf}", file=sys.stderr)
        return 2

    out_vcf.parent.mkdir(parents=True, exist_ok=True)
    out_stats.parent.mkdir(parents=True, exist_ok=True)

    stem = out_vcf.with_suffix("")
    tmp_norm = Path(f"{stem}.norm.tmp.vcf.gz")
    tmp_site = Path(f"{stem}.site.tmp.vcf.gz")
    tmp_gt = Path(f"{stem}.gt.tmp.vcf.gz")

    try:
        code, n_before = _count_variants(input_vcf, "count_before", run_fn)
        if code != 0:
            return code

        code, _ = _run_bcftools(
            ["bcftools", "norm", "-f", str(reference), "-m-any", "-Oz", "-o", str(tmp_norm), str(input_vcf)],
            "norm",
            run_fn,
        )
        if code != 0:
            return code
        code, n_norm = _count_variants(tmp_norm, "count_norm", run_fn)
        if code != 0:
            return code

        code, _ = _run_bcftools(
            [
                "bcftools", "view",
                "-v", "snps",
                "-m2", "-M2",
                "-i", f"QUAL>={min_qual}",
                "-Oz", "-o", str(tmp_site),
                str(tmp_norm),
            ],
            "view_qual_snp_biallelic",
            run_fn,
        )
        if code != 0:
            return code
        code, n_site = _count_variants(tmp_site, "count_site", run_fn)
        if code != 0:
            return code

        code, _ = _run_bcftools(
            [
                "bcftools", "filter",
                "--set-GTs", ".",
                "-e", f"FMT/DP<{min_dp} | FMT/GQ<{min_gq}",
                "-Oz", "-o", str(tmp_gt),
                str(tmp_site),
            ],
            "filter_set_gt_missing",
            run_fn,
        )
        if code != 0:
            return code

        code, _ = _run_bcftools(
            [
                "bcftools", "view",
                "-i", f"F_MISSING<={max_missing}",
                "-Oz", "-o", str(out_vcf),
                str(tmp_gt),
            ],
            "view_missingness",
            run_fn,
        )
        if code != 0:
            return code

        code, _ = _run_bcftools(["bcftools", "index", "-t", "-f", str(out_vcf)], "index", run_fn)
        if code != 0:
            return code

        code, n_after = _count_variants(out_vcf, "count_after", run_fn)
        if code != 0:
            return code
    finally:
        for tmp in (tmp_norm, tmp_site, tmp_gt):
            tmp.unlink(missing_ok=True)

    rows = [
        "metric\tvalue",
        f"variants_before\t{n_before}",
        f"variants_normalized\t{n_norm}",
        f"variants_site_filtered\t{n_site}",
        f"variants_after\t{n_after}",
        f"min_qual\t{min_qual}",
        f"min_dp\t{min_dp}",
        f"min_gq\t{min_gq}",
        f"max_missing\t{max_missing}",
    ]
    out_stats.write_text("\n".join(rows) + "\n", encoding="utf-8")
    print(f"OK: variant filtering completed: {n_before} -> {n_after} variants")
    return 0


def main() -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args()
    return filter_variants(
        Path(args.input_vcf),
        Path(args.reference),
        Path(args.out_vcf),
        Path(args.out_stats),
        args.min_qual,
        args.min_dp,
        args.min_gq,
        args.max_missing,
    )


if __name__ == "__main__":
    raise SystemExit(main())
