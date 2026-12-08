#!/usr/bin/env python3
"""Deterministic synthetic yeast reference FASTA and GFF3 generator."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROMAN_NUMERALS = (
    "I", "II", "III", "IV", "V", "VI", "VII", "VIII",
    "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI",
)
BASES = np.array(["A", "C", "G", "T"])
BASE_PROBS = np.array([0.31, 0.19, 0.19, 0.31])
BASE_PROB_MAP = {"A": 0.31, "C": 0.19, "G": 0.19, "T": 0.31}
STOP_CODONS = {"TAA", "TAG", "TGA"}
NON_STOP_CODONS = np.array(
    [
        a + b + c
        for a in "ACGT"
        for b in "ACGT"
        for c in "ACGT"
        if (a + b + c) not in STOP_CODONS
    ]
)
_RAW_CODON_WEIGHTS = np.array(
    [
        BASE_PROB_MAP[c[0]] * BASE_PROB_MAP[c[1]] * BASE_PROB_MAP[c[2]]
        for c in NON_STOP_CODONS
    ]
)
CODON_PROBS = _RAW_CODON_WEIGHTS / _RAW_CODON_WEIGHTS.sum()
COMPLEMENT_TABLE = str.maketrans("ACGT", "TGCA")


def _reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return seq.translate(COMPLEMENT_TABLE)[::-1]


def _build_cds(rng: np.random.Generator, n_codons: int) -> str:
    """Generate a valid coding sequence with ATG start, non-stop body, and TAA stop."""
    body = "".join(rng.choice(NON_STOP_CODONS, size=n_codons - 2, p=CODON_PROBS))
    return f"ATG{body}TAA"


def _format_fasta_record(chrom: str, seq: str, width: int = 60) -> str:
    """Wrap a sequence into fixed-width FASTA lines."""
    lines = [f">{chrom}"]
    lines.extend(seq[i : i + width] for i in range(0, len(seq), width))
    return "\n".join(lines) + "\n"


def _populate_chromosome(
    rng: np.random.Generator,
    chrom: str,
    length: int,
    genes_count: int,
) -> tuple[str, list[str]]:
    """Build one synthetic chromosome sequence and its GFF3 feature lines."""
    seq_chars = rng.choice(BASES, size=length, p=BASE_PROBS)
    gff_lines = [f"##sequence-region {chrom} 1 {length}"]
    if genes_count <= 0:
        return "".join(seq_chars), gff_lines

    window = length // genes_count
    max_codons = max(10, (window - 40) // 3)
    min_codons = min(max_codons, max(10, max_codons // 2))

    for idx in range(genes_count):
        win_start = idx * window
        n_codons = int(rng.integers(min_codons, max_codons + 1))
        cds_len = n_codons * 3
        slack = max(0, window - cds_len - 20)
        offset = int(rng.integers(10, 10 + slack + 1))
        start0 = win_start + offset
        end0 = start0 + cds_len
        strand = "+" if rng.random() < 0.5 else "-"
        cds_seq = _build_cds(rng, n_codons)
        embedded = cds_seq if strand == "+" else _reverse_complement(cds_seq)
        seq_chars[start0:end0] = list(embedded)

        start1, end1 = start0 + 1, end0
        gene_id = f"gene_{chrom}_{idx + 1}"
        mrna_id = f"mrna_{chrom}_{idx + 1}"
        cds_id = f"cds_{chrom}_{idx + 1}"
        gff_lines.extend(
            [
                f"{chrom}\tsim\tgene\t{start1}\t{end1}\t.\t{strand}\t.\t"
                f"ID={gene_id};Name=SIMGENE_{chrom}_{idx + 1}",
                f"{chrom}\tsim\tmRNA\t{start1}\t{end1}\t.\t{strand}\t.\t"
                f"ID={mrna_id};Parent={gene_id}",
                f"{chrom}\tsim\tCDS\t{start1}\t{end1}\t.\t{strand}\t0\t"
                f"ID={cds_id};Parent={mrna_id}",
            ]
        )
    return "".join(seq_chars), gff_lines


def generate_reference(
    out_fasta: Path,
    out_gff3: Path,
    n_chromosomes: int = 4,
    chromosome_length: int = 50000,
    genes_per_chromosome: int = 8,
    seed: int = 20261207,
) -> int:
    """Write deterministic synthetic FASTA and GFF3 files to disk."""
    if not 1 <= n_chromosomes <= len(ROMAN_NUMERALS):
        print(
            f"ERROR: n_chromosomes must be between 1 and {len(ROMAN_NUMERALS)}",
            file=sys.stderr,
        )
        return 2
    if chromosome_length < 300 or genes_per_chromosome < 1:
        print(
            "ERROR: chromosome_length must be >= 300 and genes_per_chromosome >= 1",
            file=sys.stderr,
        )
        return 2
    if chromosome_length // genes_per_chromosome < 80:
        print(
            "ERROR: chromosome_length too short for requested genes_per_chromosome",
            file=sys.stderr,
        )
        return 2

    rng = np.random.default_rng(seed)
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    out_gff3.parent.mkdir(parents=True, exist_ok=True)

    fasta_chunks: list[str] = []
    gff_all: list[str] = ["##gff-version 3"]
    for idx in range(n_chromosomes):
        chrom = f"chr{ROMAN_NUMERALS[idx]}"
        seq, gff_lines = _populate_chromosome(
            rng, chrom, chromosome_length, genes_per_chromosome
        )
        fasta_chunks.append(_format_fasta_record(chrom, seq))
        gff_all.extend(gff_lines)

    out_fasta.write_text("".join(fasta_chunks), encoding="utf-8")
    out_gff3.write_text("\n".join(gff_all) + "\n", encoding="utf-8")
    print(f"OK: synthetic reference written to {out_fasta} and {out_gff3}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-fasta", required=True, type=Path)
    parser.add_argument("--out-gff3", required=True, type=Path)
    parser.add_argument("--n-chromosomes", type=int, default=4)
    parser.add_argument("--chromosome-length", type=int, default=50000)
    parser.add_argument("--genes-per-chromosome", type=int, default=8)
    parser.add_argument("--seed", type=int, default=20261207)
    return parser


def main() -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args()
    return generate_reference(
        out_fasta=args.out_fasta,
        out_gff3=args.out_gff3,
        n_chromosomes=args.n_chromosomes,
        chromosome_length=args.chromosome_length,
        genes_per_chromosome=args.genes_per_chromosome,
        seed=args.seed,
    )


if __name__ == "__main__":
    raise SystemExit(main())
