#!/usr/bin/env python3
"""Joint variant calling with BCFtools mpileup/call and per-sample manifest ploidy."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd

ALLOWED_PLOIDY = {"1", "2"}


def build_parser() -> argparse.ArgumentParser:
    """Build CLI argument parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", help="Indexed reference FASTA")
    parser.add_argument("bam_list", help="Text file with one BAM path per line")
    parser.add_argument("out_vcf", help="Output raw VCF (.vcf.gz)")
    parser.add_argument("--manifest", type=Path, default=None, help="Manifest TSV with sample_id and ploidy")
    parser.add_argument("--ploidy", default="2", help="Fallback ploidy when --manifest is omitted")
    parser.add_argument("--min-mapq", type=int, default=20)
    parser.add_argument("--min-baseq", type=int, default=20)
    parser.add_argument("--min-qual", type=int, default=30)
    return parser


def _run_bcftools(cmd: list[str], step: str, run_fn, text: bool = True) -> int:
    """Execute a bcftools command and return its exit code."""
    try:
        result = run_fn(cmd, capture_output=True, text=text)
    except FileNotFoundError as exc:
        print(f"ERROR: bcftools not found in PATH ({step}): {exc}", file=sys.stderr)
        return 127
    if result.returncode != 0:
        err = result.stderr.decode("utf-8", errors="replace") if isinstance(result.stderr, bytes) else result.stderr
        print(f"ERROR: bcftools {step} failed", file=sys.stderr)
        print(err, file=sys.stderr)
        return result.returncode
    return 0


def _build_ploidy_files(manifest: Path, out_dir: Path) -> tuple[Path, Path]:
    """Create BCFtools --samples-file and --ploidy-file from validated manifest."""
    df = pd.read_csv(manifest, sep="\t", dtype=str).fillna("")
    if not {"sample_id", "ploidy"}.issubset(df.columns):
        raise ValueError(f"Manifest {manifest} missing 'sample_id' or 'ploidy' column")
    invalid = df.loc[~df["ploidy"].isin(ALLOWED_PLOIDY), "ploidy"].unique().tolist()
    if invalid:
        raise ValueError(
            f"Unsupported ploidy values {invalid} in {manifest}; allowed: {sorted(ALLOWED_PLOIDY)}"
        )

    samples_file = out_dir / "bcftools_samples.tmp.tsv"
    ploidy_file = out_dir / "bcftools_ploidy.tmp.tsv"
    sample_lines = [f"{row.sample_id.strip()}\tP{row.ploidy.strip()}" for row in df.itertuples(index=False)]
    samples_file.write_text("\n".join(sample_lines) + "\n", encoding="utf-8")
    ploidy_file.write_text("*\t*\t*\tP1\t1\n*\t*\t*\tP2\t2\n", encoding="utf-8")
    return samples_file, ploidy_file


def joint_variant_calling(
    reference: Path,
    bam_list: Path,
    out_vcf: Path,
    ploidy: str = "2",
    min_mapq: int = 20,
    min_baseq: int = 20,
    min_qual: int = 30,
    manifest: Path | None = None,
    run_fn=None,
) -> int:
    """Run mpileup -Ob -> call -m -v -f GQ -> index -t and return exit code."""
    if run_fn is None:
        run_fn = subprocess.run

    if not bam_list.is_file():
        print(f"ERROR: BAM list not found: {bam_list}", file=sys.stderr)
        return 2
    if bam_list.stat().st_size == 0:
        print(f"ERROR: BAM list is empty: {bam_list}", file=sys.stderr)
        return 2

    out_vcf.parent.mkdir(parents=True, exist_ok=True)
    tmp_bcf = out_vcf.with_suffix(".tmp.bcf")
    samples_file: Path | None = None
    ploidy_file: Path | None = None

    try:
        if manifest is not None:
            try:
                samples_file, ploidy_file = _build_ploidy_files(manifest, out_vcf.parent)
            except (OSError, ValueError) as exc:
                print(f"ERROR: {exc}", file=sys.stderr)
                return 2
        elif str(ploidy) not in ALLOWED_PLOIDY:
            print(f"ERROR: unsupported global ploidy {ploidy}; expected 1 or 2", file=sys.stderr)
            return 2

        mpileup_cmd = [
            "bcftools", "mpileup",
            "-a", "FORMAT/AD,FORMAT/DP",
            "-f", str(reference),
            "-b", str(bam_list),
            "-Q", str(min_baseq),
            "-q", str(min_mapq),
            "-Ob", "-o", str(tmp_bcf),
        ]
        code = _run_bcftools(mpileup_cmd, "mpileup", run_fn, text=False)
        if code != 0:
            return code

        call_cmd = ["bcftools", "call", "-m", "-v", "-f", "GQ"]
        if ploidy_file is not None and samples_file is not None:
            call_cmd.extend(["--ploidy-file", str(ploidy_file), "--samples-file", str(samples_file)])
        else:
            call_cmd.extend(["--ploidy", str(ploidy)])
        call_cmd.extend(["-Oz", "-o", str(out_vcf), str(tmp_bcf)])

        code = _run_bcftools(call_cmd, "call", run_fn)
        if code != 0:
            return code

        code = _run_bcftools(["bcftools", "index", "-t", "-f", str(out_vcf)], "index", run_fn)
        if code != 0:
            return code
    finally:
        tmp_bcf.unlink(missing_ok=True)
        if samples_file is not None:
            samples_file.unlink(missing_ok=True)
        if ploidy_file is not None:
            ploidy_file.unlink(missing_ok=True)

    print(f"OK: joint variant calling completed: {out_vcf}")
    return 0


def main() -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args()
    return joint_variant_calling(
        Path(args.reference),
        Path(args.bam_list),
        Path(args.out_vcf),
        ploidy=args.ploidy,
        min_mapq=args.min_mapq,
        min_baseq=args.min_baseq,
        min_qual=args.min_qual,
        manifest=args.manifest,
    )


if __name__ == "__main__":
    raise SystemExit(main())
