"""Unit tests for synthetic paired-end FASTQ simulator."""

from __future__ import annotations

import gzip
from pathlib import Path

import pandas as pd

from scripts.simulate_fastq import simulate_fastq
from scripts.simulate_reference import generate_reference


def _write_manifest(path: Path, samples: list[str]) -> None:
    rows = [
        [
            sid,
            f"SIMRUN{i + 1:03d}",
            f"out/{sid}_R1.fastq.gz",
            f"out/{sid}_R2.fastq.gz",
            "PAIRED",
            "ILLUMINA",
            "2",
            "true",
        ]
        for i, sid in enumerate(samples)
    ]
    cols = [
        "sample_id",
        "run_accession",
        "fastq_1",
        "fastq_2",
        "library_layout",
        "platform",
        "ploidy",
        "is_euploid",
    ]
    pd.DataFrame(rows, columns=cols).to_csv(path, sep="\t", index=False)


def _parse_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    cur: str | None = None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            cur = line[1:].strip().split()[0]
            seqs[cur] = []
        elif cur and line.strip():
            seqs[cur].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def test_simulate_fastq_valid_gzip_and_records(tmp_path: Path) -> None:
    fa, gff = tmp_path / "ref.fa", tmp_path / "ref.gff3"
    assert generate_reference(fa, gff, n_chromosomes=2, chromosome_length=2000, genes_per_chromosome=2, seed=10) == 0
    manifest = tmp_path / "samples.tsv"
    _write_manifest(manifest, ["SIM_001", "SIM_002"])
    outdir = tmp_path / "fastq"
    truth = tmp_path / "truth.tsv"

    rc = simulate_fastq(
        manifest=manifest,
        reference=fa,
        out_dir=outdir,
        sample="SIM_001",
        truth_out=truth,
        truth_only=False,
        read_length=150,
        coverage=5.0,
        fragment_mean=250.0,
        fragment_sd=20.0,
        error_rate=0.002,
        adapter="AGATCGGAAGAGC",
        n_variant_sites=20,
        seed=123,
    )
    assert rc == 0
    r1 = outdir / "SIM_001_R1.fastq.gz"
    r2 = outdir / "SIM_001_R2.fastq.gz"
    assert r1.is_file() and r2.is_file() and truth.is_file()

    with gzip.open(r1, "rt", encoding="utf-8") as fh1, gzip.open(r2, "rt", encoding="utf-8") as fh2:
        lines1 = fh1.read().splitlines()
        lines2 = fh2.read().splitlines()
    assert len(lines1) == len(lines2)
    assert len(lines1) >= 4 and len(lines1) % 4 == 0
    for idx in range(0, len(lines1), 4):
        assert lines1[idx].startswith("@SIM_001:") and lines1[idx].endswith("/1")
        assert lines2[idx].startswith("@SIM_001:") and lines2[idx].endswith("/2")
        assert len(lines1[idx + 1]) == 150
        assert len(lines1[idx + 3]) == 150
        assert len(lines2[idx + 1]) == 150
        assert len(lines2[idx + 3]) == 150
        assert lines1[idx + 2] == "+"
        assert lines2[idx + 2] == "+"


def test_simulate_fastq_determinism_and_truth_ref_match(tmp_path: Path) -> None:
    fa, gff = tmp_path / "ref.fa", tmp_path / "ref.gff3"
    generate_reference(fa, gff, n_chromosomes=2, chromosome_length=2000, genes_per_chromosome=2, seed=10)
    manifest = tmp_path / "samples.tsv"
    _write_manifest(manifest, ["SIM_001", "SIM_002"])

    out_a, out_b = tmp_path / "a", tmp_path / "b"
    truth_a, truth_b = tmp_path / "truth_a.tsv", tmp_path / "truth_b.tsv"
    assert simulate_fastq(manifest, fa, out_a, sample="SIM_001", truth_out=truth_a, coverage=3.0, n_variant_sites=15, seed=77) == 0
    assert simulate_fastq(manifest, fa, out_b, sample="SIM_001", truth_out=truth_b, coverage=3.0, n_variant_sites=15, seed=77) == 0
    assert (out_a / "SIM_001_R1.fastq.gz").read_bytes() == (out_b / "SIM_001_R1.fastq.gz").read_bytes()
    assert (out_a / "SIM_001_R2.fastq.gz").read_bytes() == (out_b / "SIM_001_R2.fastq.gz").read_bytes()

    assert simulate_fastq(manifest, fa, out_b, sample="SIM_002", coverage=3.0, n_variant_sites=15, seed=77) == 0
    assert (out_a / "SIM_001_R1.fastq.gz").read_bytes() != (out_b / "SIM_002_R1.fastq.gz").read_bytes()

    seqs = _parse_fasta(fa)
    tdf = pd.read_csv(truth_a, sep="\t", dtype=str)
    assert list(tdf.columns) == ["chrom", "pos", "ref", "alt", "SIM_001", "SIM_002"]
    assert len(tdf) == 15
    for row in tdf.itertuples(index=False):
        assert seqs[row.chrom][int(row.pos) - 1] == row.ref
        assert row.alt != row.ref
        assert row.SIM_001 in {"0/0", "0/1", "1/1"}
        assert row.SIM_002 in {"0/0", "0/1", "1/1"}


def test_simulate_fastq_short_fragment_uses_adapter(tmp_path: Path) -> None:
    fa, gff = tmp_path / "ref.fa", tmp_path / "ref.gff3"
    generate_reference(fa, gff, n_chromosomes=1, chromosome_length=1500, genes_per_chromosome=2, seed=5)
    manifest = tmp_path / "samples.tsv"
    _write_manifest(manifest, ["SIM_001"])
    outdir = tmp_path / "short"
    rc = simulate_fastq(
        manifest=manifest,
        reference=fa,
        out_dir=outdir,
        sample="SIM_001",
        read_length=150,
        coverage=4.0,
        fragment_mean=80.0,
        fragment_sd=1.0,
        error_rate=0.0,
        adapter="AGATCGGAAGAGC",
        n_variant_sites=5,
        seed=5,
    )
    assert rc == 0
    with gzip.open(outdir / "SIM_001_R1.fastq.gz", "rt", encoding="utf-8") as fh:
        content = fh.read()
    assert "AGATCGGAAGAGC" in content
