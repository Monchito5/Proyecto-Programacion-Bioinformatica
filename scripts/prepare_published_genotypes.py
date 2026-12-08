#!/usr/bin/env python3
"""Validate published genotype matrices and extract biallelic ACGT SNPs with PLINK 2."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

ACGT = {"A", "C", "G", "T"}


def build_parser() -> argparse.ArgumentParser:
    """Build CLI argument parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", help="Input published genotype prefix")
    parser.add_argument("--out-prefix", type=Path, required=True, help="Output SNP-only BED prefix")
    parser.add_argument("--out-report", type=Path, required=True, help="Validation summary TSV")
    parser.add_argument("--format", choices=["bed", "pgen"], default="bed")
    parser.add_argument("--chr-set", type=int, default=16)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--memory", type=int, default=640)
    return parser


def _check_unique_column(path: Path, col_idx: int, label: str, sep: str | None = None) -> int:
    """Check non-empty unique identifiers at col_idx in a text table."""
    seen: set[str] = set()
    dups: set[str] = set()
    try:
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                stripped = line.strip()
                if not stripped or stripped.startswith("#"):
                    continue
                parts = stripped.split(sep)
                if len(parts) <= col_idx:
                    continue
                val = parts[col_idx].strip()
                if val:
                    if val in seen:
                        dups.add(val)
                    seen.add(val)
    except OSError as exc:
        print(f"ERROR: cannot read {path}: {exc}", file=sys.stderr)
        return 2
    if dups:
        print(f"ERROR: duplicate {label} in {path}: {sorted(dups)[:10]}", file=sys.stderr)
        return 2
    return 0


def validate_published_genotypes(prefix: Path, fmt: str = "bed") -> int:
    """Validate existence, non-zero size, and unique IDs for BED or PGEN files."""
    suffixes = (".bed", ".bim", ".fam") if fmt == "bed" else (".pgen", ".psam", ".pvar")
    files = [prefix.with_suffix(s) for s in suffixes]
    missing = [str(f) for f in files if not f.is_file()]
    if missing:
        print(f"ERROR: missing {fmt} files: {', '.join(missing)}", file=sys.stderr)
        return 2
    empty = [str(f) for f in files if f.stat().st_size == 0]
    if empty:
        print(f"ERROR: empty {fmt} files: {', '.join(empty)}", file=sys.stderr)
        return 2

    if fmt == "bed":
        if _check_unique_column(prefix.with_suffix(".bim"), 1, "variant IDs", sep="\t") != 0:
            return 2
        if _check_unique_column(prefix.with_suffix(".fam"), 1, "sample IIDs", sep=None) != 0:
            return 2
    else:
        if _check_unique_column(prefix.with_suffix(".pvar"), 2, "variant IDs", sep="\t") != 0:
            return 2
        if _check_unique_column(prefix.with_suffix(".psam"), 1, "sample IIDs", sep=None) != 0:
            return 2

    print(f"OK: published genotypes validated ({fmt}): {prefix}")
    return 0


def _count_marker_types(prefix: Path, fmt: str) -> tuple[int, int, int]:
    """Count ACGT SNP markers, non-ACGT/CNV markers, and sample rows."""
    snp_count = 0
    non_acgt_count = 0
    if fmt == "bed":
        with open(prefix.with_suffix(".bim"), encoding="utf-8") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 6:
                    continue
                a1, a2 = parts[4].strip().upper(), parts[5].strip().upper()
                if a1 in ACGT and a2 in ACGT and a1 != a2:
                    snp_count += 1
                else:
                    non_acgt_count += 1
        sample_file = prefix.with_suffix(".fam")
    else:
        with open(prefix.with_suffix(".pvar"), encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 5:
                    continue
                ref, alt = parts[3].strip().upper(), parts[4].strip().upper()
                if ref in ACGT and alt in ACGT and ref != alt:
                    snp_count += 1
                else:
                    non_acgt_count += 1
        sample_file = prefix.with_suffix(".psam")

    n_samples = sum(
        1 for ln in sample_file.read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.startswith("#")
    )
    return snp_count, non_acgt_count, n_samples


def prepare_published_genotypes(
    in_prefix: Path,
    out_prefix: Path,
    out_report: Path,
    fmt: str = "bed",
    chr_set: int = 16,
    threads: int = 1,
    memory_mb: int = 640,
    run_fn=None,
) -> int:
    """Validate published matrix, separate CNV/non-ACGT markers, and write SNP BED."""
    if run_fn is None:
        run_fn = subprocess.run

    code = validate_published_genotypes(in_prefix, fmt)
    if code != 0:
        return code

    snp_count, non_acgt_count, n_samples = _count_marker_types(in_prefix, fmt)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    out_report.parent.mkdir(parents=True, exist_ok=True)

    in_flag = "--bfile" if fmt == "bed" else "--pfile"
    cmd = [
        "plink2",
        in_flag, str(in_prefix),
        "--chr-set", str(chr_set), "no-xy",
        "--snps-only", "just-acgt",
        "--make-bed",
        "--threads", str(threads),
        "--memory", str(memory_mb),
        "--out", str(out_prefix),
    ]
    try:
        res = run_fn(cmd, capture_output=True, text=True)
    except FileNotFoundError as exc:
        print(f"ERROR: plink2 not found in PATH: {exc}", file=sys.stderr)
        return 127
    if res.returncode != 0:
        print(f"ERROR: plink2 prepare_published_genotypes failed: {res.stderr}", file=sys.stderr)
        return res.returncode

    rows = [
        "metric\tvalue",
        f"input_format\t{fmt}",
        f"input_samples\t{n_samples}",
        f"snp_acgt_markers\t{snp_count}",
        f"non_acgt_cnv_markers\t{non_acgt_count}",
    ]
    out_report.write_text("\n".join(rows) + "\n", encoding="utf-8")
    print(f"OK: SNP-only matrix written to {out_prefix} ({snp_count} SNPs, {non_acgt_count} excluded)")
    return 0


def main() -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args()
    return prepare_published_genotypes(
        Path(args.prefix),
        args.out_prefix,
        args.out_report,
        fmt=args.format,
        chr_set=args.chr_set,
        threads=args.threads,
        memory_mb=args.memory,
    )


if __name__ == "__main__":
    raise SystemExit(main())
