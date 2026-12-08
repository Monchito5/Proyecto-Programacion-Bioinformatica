#!/usr/bin/env python3
"""Deterministic synthetic paired-end FASTQ and truth variant generator."""

from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BASES = ("A", "C", "G", "T")
ALT_CHOICES = {b: [x for x in BASES if x != b] for b in BASES}
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _revcomp(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return seq.translate(COMPLEMENT)[::-1]


def _load_fasta(path: Path) -> dict[str, str]:
    """Load a FASTA file into an ordered dictionary of chromosome sequences."""
    seqs: dict[str, list[str]] = {}
    current: str | None = None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith(">"):
                current = stripped[1:].split()[0]
                seqs[current] = []
            elif current is not None:
                seqs[current].append(stripped.upper())
    return {chrom: "".join(parts) for chrom, parts in seqs.items()}


def _derive_cohort_variants(
    seqs: dict[str, str],
    samples: list[str],
    n_variant_sites: int,
    seed: int,
) -> pd.DataFrame:
    """Deterministically select cohort SNP sites and diploid sample genotypes."""
    rng = np.random.default_rng(seed + 1)
    chroms = list(seqs.keys())
    lengths = np.array([len(seqs[c]) for c in chroms], dtype=float)
    probs = lengths / lengths.sum()

    chosen: set[tuple[str, int]] = set()
    records: list[dict[str, object]] = []
    max_attempts = max(1000, n_variant_sites * 20)
    attempts = 0
    while len(records) < n_variant_sites and attempts < max_attempts:
        attempts += 1
        chrom = chroms[int(rng.choice(len(chroms), p=probs))]
        chrom_len = len(seqs[chrom])
        margin = 5 if chrom_len > 20 else 0
        pos1 = int(rng.integers(1 + margin, chrom_len - margin + 1))
        if (chrom, pos1) in chosen:
            continue
        ref = seqs[chrom][pos1 - 1]
        if ref not in ALT_CHOICES:
            continue
        chosen.add((chrom, pos1))
        alt = ALT_CHOICES[ref][int(rng.integers(0, 3))]
        af = float(rng.uniform(0.20, 0.75))
        dosages = rng.binomial(2, af, size=len(samples))
        if dosages.sum() == 0:
            dosages[int(rng.integers(0, len(samples)))] = 1
        gt_map = {0: "0/0", 1: "0/1", 2: "1/1"}
        rec: dict[str, object] = {
            "chrom": chrom,
            "pos": pos1,
            "ref": ref,
            "alt": alt,
        }
        for sid, dos in zip(samples, dosages):
            rec[sid] = gt_map[int(dos)]
        records.append(rec)

    df = pd.DataFrame(records)
    if not df.empty:
        chrom_rank = {c: i for i, c in enumerate(chroms)}
        df["_rank"] = df["chrom"].map(chrom_rank)
        df = df.sort_values(["_rank", "pos"]).drop(columns="_rank").reset_index(drop=True)
    return df


def _build_haplotypes(
    seqs: dict[str, str],
    truth_df: pd.DataFrame,
    sample: str,
    rng: np.random.Generator,
) -> dict[str, tuple[str, str]]:
    """Create two mutated haplotype strings per chromosome for one sample."""
    haps: dict[str, tuple[list[str], list[str]]] = {
        c: (list(s), list(s)) for c, s in seqs.items()
    }
    if not truth_df.empty and sample in truth_df.columns:
        for row in truth_df.itertuples(index=False):
            gt = getattr(row, sample)
            idx0 = int(row.pos) - 1
            h0, h1 = haps[row.chrom]
            if gt == "1/1":
                h0[idx0] = row.alt
                h1[idx0] = row.alt
            elif gt == "0/1":
                if rng.random() < 0.5:
                    h0[idx0] = row.alt
                else:
                    h1[idx0] = row.alt
    return {c: ("".join(h0), "".join(h1)) for c, (h0, h1) in haps.items()}


def _apply_errors(
    seq: str,
    error_rate: float,
    rng: np.random.Generator,
) -> tuple[str, str]:
    """Inject sequencing substitution errors and build matching Phred+33 string."""
    n = len(seq)
    if error_rate <= 0.0:
        return seq, "I" * n
    err_mask = rng.random(n) < error_rate
    if not err_mask.any():
        return seq, "I" * n
    chars = list(seq)
    quals = ["I"] * n
    for i in np.flatnonzero(err_mask):
        orig = chars[i]
        choices = ALT_CHOICES.get(orig, ["A", "C", "G"])
        chars[i] = choices[int(rng.integers(0, len(choices)))]
        quals[i] = "#"
    return "".join(chars), "".join(quals)


def _pad_with_adapter(fragment: str, read_length: int, adapter: str) -> str:
    """Trim or adapter-pad a fragment sequence to exact read_length."""
    if len(fragment) >= read_length:
        return fragment[:read_length]
    padded = fragment + adapter
    if len(padded) < read_length:
        padded += "A" * (read_length - len(padded))
    return padded[:read_length]


def _write_deterministic_gz(path: Path, lines: list[str]) -> None:
    """Write lines to a gzip file with mtime=0 for byte-level determinism."""
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = ("\n".join(lines) + "\n").encode("utf-8") if lines else b""
    with open(path, "wb") as raw_fh:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw_fh, mtime=0) as gz:
            gz.write(payload)


def _simulate_sample_reads(
    sample: str,
    sample_idx: int,
    haps: dict[str, tuple[str, str]],
    out_dir: Path,
    read_length: int,
    coverage: float,
    fragment_mean: float,
    fragment_sd: float,
    error_rate: float,
    adapter: str,
    seed: int,
) -> None:
    """Simulate paired-end FASTQ files for one sample."""
    rng = np.random.default_rng(seed + 100 + sample_idx)
    chroms = list(haps.keys())
    lengths = np.array([len(haps[c][0]) for c in chroms], dtype=int)
    total_bp = int(lengths.sum())
    n_pairs = max(1, int(round((coverage * total_bp) / (2 * read_length))))
    probs = lengths / total_bp

    frag_lens = np.rint(rng.normal(fragment_mean, fragment_sd, size=n_pairs)).astype(int)
    chrom_indices = rng.choice(len(chroms), size=n_pairs, p=probs)
    hap_choices = rng.integers(0, 2, size=n_pairs)

    r1_lines: list[str] = []
    r2_lines: list[str] = []
    for pair_idx in range(n_pairs):
        chrom = chroms[int(chrom_indices[pair_idx])]
        hap_seq = haps[chrom][int(hap_choices[pair_idx])]
        clen = len(hap_seq)
        flen = min(clen, max(100, int(frag_lens[pair_idx])))
        start = int(rng.integers(0, clen - flen + 1))
        frag = hap_seq[start : start + flen]

        raw_r1 = _pad_with_adapter(frag, read_length, adapter)
        raw_r2 = _pad_with_adapter(_revcomp(frag), read_length, adapter)
        seq1, qual1 = _apply_errors(raw_r1, error_rate, rng)
        seq2, qual2 = _apply_errors(raw_r2, error_rate, rng)

        r1_lines.extend([f"@{sample}:{pair_idx + 1}/1", seq1, "+", qual1])
        r2_lines.extend([f"@{sample}:{pair_idx + 1}/2", seq2, "+", qual2])

    _write_deterministic_gz(out_dir / f"{sample}_R1.fastq.gz", r1_lines)
    _write_deterministic_gz(out_dir / f"{sample}_R2.fastq.gz", r2_lines)


def simulate_fastq(
    manifest: Path,
    reference: Path,
    out_dir: Path | None = None,
    sample: str | None = None,
    truth_out: Path | None = None,
    truth_only: bool = False,
    read_length: int = 150,
    coverage: float = 15.0,
    fragment_mean: float = 350.0,
    fragment_sd: float = 40.0,
    error_rate: float = 0.002,
    adapter: str = "AGATCGGAAGAGC",
    n_variant_sites: int = 300,
    seed: int = 20261207,
) -> int:
    """Generate cohort variant truth table and/or deterministic paired-end FASTQs."""
    if not manifest.is_file():
        print(f"ERROR: manifest not found: {manifest}", file=sys.stderr)
        return 2
    if not reference.is_file():
        print(f"ERROR: reference FASTA not found: {reference}", file=sys.stderr)
        return 2

    df = pd.read_csv(manifest, sep="\t", dtype=str).fillna("")
    if "sample_id" not in df.columns or df.empty:
        print(f"ERROR: invalid manifest {manifest}", file=sys.stderr)
        return 2
    samples = df["sample_id"].str.strip().tolist()

    seqs = _load_fasta(reference)
    if not seqs:
        print(f"ERROR: empty reference FASTA: {reference}", file=sys.stderr)
        return 2

    truth_df = _derive_cohort_variants(seqs, samples, n_variant_sites, seed)
    if truth_out is not None:
        truth_out.parent.mkdir(parents=True, exist_ok=True)
        truth_df.to_csv(truth_out, sep="\t", index=False)

    if truth_only:
        print(f"OK: Branch A truth written to {truth_out} ({len(truth_df)} sites)")
        return 0

    if out_dir is None:
        print("ERROR: --out-dir is required unless --truth-only is set", file=sys.stderr)
        return 2

    targets = [sample] if sample is not None else samples
    for sid in targets:
        if sid not in samples:
            print(f"ERROR: sample_id '{sid}' not found in {manifest}", file=sys.stderr)
            return 2
        s_idx = samples.index(sid)
        hap_rng = np.random.default_rng(seed + 50 + s_idx)
        haps = _build_haplotypes(seqs, truth_df, sid, hap_rng)
        _simulate_sample_reads(
            sid,
            s_idx,
            haps,
            out_dir,
            read_length,
            coverage,
            fragment_mean,
            fragment_sd,
            error_rate,
            adapter,
            seed,
        )
    print(f"OK: simulated paired-end FASTQ for {len(targets)} sample(s) in {out_dir}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    """Build CLI argument parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--out-dir", default=None, type=Path)
    parser.add_argument("--sample", default=None)
    parser.add_argument("--truth-out", default=None, type=Path)
    parser.add_argument("--truth-only", action="store_true")
    parser.add_argument("--read-length", type=int, default=150)
    parser.add_argument("--coverage", type=float, default=15.0)
    parser.add_argument("--fragment-mean", type=float, default=350.0)
    parser.add_argument("--fragment-sd", type=float, default=40.0)
    parser.add_argument("--error-rate", type=float, default=0.002)
    parser.add_argument("--adapter", default="AGATCGGAAGAGC")
    parser.add_argument("--n-variant-sites", type=int, default=300)
    parser.add_argument("--seed", type=int, default=20261207)
    return parser


def main() -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args()
    return simulate_fastq(
        manifest=args.manifest,
        reference=args.reference,
        out_dir=args.out_dir,
        sample=args.sample,
        truth_out=args.truth_out,
        truth_only=args.truth_only,
        read_length=args.read_length,
        coverage=args.coverage,
        fragment_mean=args.fragment_mean,
        fragment_sd=args.fragment_sd,
        error_rate=args.error_rate,
        adapter=args.adapter,
        n_variant_sites=args.n_variant_sites,
        seed=args.seed,
    )


if __name__ == "__main__":
    raise SystemExit(main())
