#!/usr/bin/env python3
"""Annotate variants with SnpEff (-Xmx512m), compress/index, and extract ANN table."""

from __future__ import annotations

import argparse
import gzip
import subprocess
import sys
from pathlib import Path

ANN_COLUMNS = [
    "variant_id",
    "chromosome",
    "position",
    "ref",
    "alt",
    "gene",
    "gene_id",
    "consequence",
    "impact",
    "feature_id",
    "transcript_biotype",
    "hgvs_c",
    "hgvs_p",
]

ANN_SUBFIELDS = [
    "allele",
    "consequence",
    "impact",
    "gene_name",
    "gene_id",
    "feature_type",
    "feature_id",
    "transcript_biotype",
    "rank",
    "hgvs_c",
    "hgvs_p",
]


def build_parser() -> argparse.ArgumentParser:
    """Build CLI argument parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_vcf", help="Input filtered VCF (.vcf.gz)")
    parser.add_argument("genome_name", help="SnpEff genome name (e.g. sim_genome)")
    parser.add_argument("out_vcf", help="Output annotated VCF (.vcf.gz)")
    parser.add_argument("out_ann", help="Output ANN consequences TSV")
    parser.add_argument("--config", dest="config_path", type=Path, default=None)
    parser.add_argument("--data-dir", dest="data_dir", type=Path, default=None)
    return parser


def _run_tool(cmd: list[str], step: str, run_fn, text: bool = True):
    """Run an external tool and return (returncode, result)."""
    try:
        result = run_fn(cmd, capture_output=True, text=text)
    except FileNotFoundError as exc:
        print(f"ERROR: {cmd[0]} not found in PATH ({step}): {exc}", file=sys.stderr)
        return 127, None
    if result.returncode != 0:
        err = (
            result.stderr.decode("utf-8", errors="replace")
            if isinstance(result.stderr, bytes)
            else result.stderr
        )
        print(f"ERROR: {cmd[0]} {step} failed", file=sys.stderr)
        print(err, file=sys.stderr)
        return result.returncode, result
    return 0, result


def extraer_ann(annotated_vcf: Path, out_ann: Path) -> None:
    """Extract all comma-separated SnpEff ANN entries into a 13-column TSV."""
    lines = ["\t".join(ANN_COLUMNS) + "\n"]
    opener = gzip.open if annotated_vcf.suffix == ".gz" else open
    with opener(annotated_vcf, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            chrom, pos, ref, alt, info = parts[0], parts[1], parts[3], parts[4], parts[7]
            ann_entries = [f[4:] for f in info.split(";") if f.startswith("ANN=")]
            variant_id = f"{chrom}:{pos}:{ref}:{alt}"
            for raw_ann in ann_entries:
                for item in raw_ann.split(","):
                    fields = item.split("|")
                    fields.extend([""] * max(0, len(ANN_SUBFIELDS) - len(fields)))
                    parsed = dict(zip(ANN_SUBFIELDS, fields[: len(ANN_SUBFIELDS)]))
                    gene = parsed["gene_name"] or parsed["gene_id"]
                    row = [
                        variant_id,
                        chrom,
                        pos,
                        ref,
                        alt,
                        gene,
                        parsed["gene_id"],
                        parsed["consequence"],
                        parsed["impact"],
                        parsed["feature_id"],
                        parsed["transcript_biotype"],
                        parsed["hgvs_c"],
                        parsed["hgvs_p"],
                    ]
                    lines.append("\t".join(row) + "\n")

    out_ann.parent.mkdir(parents=True, exist_ok=True)
    out_ann.write_text("".join(lines), encoding="utf-8")


def annotate_variants(
    input_vcf: Path,
    genome_name: str,
    out_vcf: Path,
    out_ann: Path,
    config_path: Path | None = None,
    data_dir: Path | None = None,
    run_fn=None,
) -> int:
    """Annotate variants once with SnpEff -Xmx512m, bgzip/tabix, and extract ANN TSV."""
    if run_fn is None:
        run_fn = subprocess.run

    if not input_vcf.is_file():
        print(f"ERROR: input VCF not found: {input_vcf}", file=sys.stderr)
        return 2

    out_vcf.parent.mkdir(parents=True, exist_ok=True)
    out_ann.parent.mkdir(parents=True, exist_ok=True)
    tmp_vcf = out_vcf.with_suffix("").with_suffix(".tmp.vcf")

    try:
        ann_cmd = ["snpEff", "-Xmx512m", "ann", "-v", "-noStats"]
        if config_path is not None:
            ann_cmd.extend(["-c", str(config_path)])
        if data_dir is not None:
            ann_cmd.extend(["-dataDir", str(data_dir)])
        ann_cmd.extend([genome_name, str(input_vcf)])

        code, res = _run_tool(ann_cmd, "ann", run_fn, text=True)
        if code != 0 or res is None:
            return code
        tmp_vcf.write_text(res.stdout, encoding="utf-8")

        extraer_ann(tmp_vcf, out_ann)

        code, gz_res = _run_tool(["bgzip", "-c", str(tmp_vcf)], "bgzip", run_fn, text=False)
        if code != 0 or gz_res is None:
            return code
        if gz_res.stdout:
            out_vcf.write_bytes(gz_res.stdout)

        code, _ = _run_tool(["tabix", "-f", "-p", "vcf", str(out_vcf)], "tabix", run_fn, text=True)
        if code != 0:
            return code
    finally:
        tmp_vcf.unlink(missing_ok=True)

    print(f"OK: SnpEff annotation completed: {out_vcf}")
    return 0


def main() -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args()
    return annotate_variants(
        Path(args.input_vcf),
        args.genome_name,
        Path(args.out_vcf),
        Path(args.out_ann),
        config_path=args.config_path,
        data_dir=args.data_dir,
    )


if __name__ == "__main__":
    raise SystemExit(main())
