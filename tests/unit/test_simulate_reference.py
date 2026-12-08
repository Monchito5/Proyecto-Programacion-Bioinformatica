"""Unit tests for synthetic reference FASTA and GFF3 generator."""

from __future__ import annotations

from pathlib import Path

from scripts.simulate_reference import generate_reference

STOP_CODONS = {"TAA", "TAG", "TGA"}
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def _parse_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    current: str | None = None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            current = line[1:].strip().split()[0]
            seqs[current] = []
        elif current is not None and line.strip():
            seqs[current].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def test_simulate_reference_is_deterministic(tmp_path: Path) -> None:
    fa1, gff1 = tmp_path / "a.fa", tmp_path / "a.gff3"
    fa2, gff2 = tmp_path / "b.fa", tmp_path / "b.gff3"
    rc1 = generate_reference(fa1, gff1, n_chromosomes=2, chromosome_length=3000, genes_per_chromosome=4, seed=42)
    rc2 = generate_reference(fa2, gff2, n_chromosomes=2, chromosome_length=3000, genes_per_chromosome=4, seed=42)
    assert rc1 == 0 and rc2 == 0
    assert fa1.read_bytes() == fa2.read_bytes()
    assert gff1.read_bytes() == gff2.read_bytes()


def test_simulate_reference_fasta_format_and_gc(tmp_path: Path) -> None:
    fa, gff = tmp_path / "sim.fa", tmp_path / "sim.gff3"
    rc = generate_reference(fa, gff, n_chromosomes=4, chromosome_length=6000, genes_per_chromosome=6, seed=7)
    assert rc == 0
    lines = fa.read_text(encoding="utf-8").splitlines()
    seq_lines = [ln for ln in lines if ln and not ln.startswith(">")]
    assert all(len(ln) <= 60 for ln in seq_lines)
    seqs = _parse_fasta(fa)
    assert list(seqs.keys()) == ["chrI", "chrII", "chrIII", "chrIV"]
    for seq in seqs.values():
        assert len(seq) == 6000
        assert set(seq) <= {"A", "C", "G", "T"}
        gc = (seq.count("G") + seq.count("C")) / len(seq)
        assert 0.30 <= gc <= 0.48


def test_simulate_reference_cds_orfs_and_gff3_bounds(tmp_path: Path) -> None:
    fa, gff = tmp_path / "sim.fa", tmp_path / "sim.gff3"
    rc = generate_reference(fa, gff, n_chromosomes=2, chromosome_length=4000, genes_per_chromosome=5, seed=99)
    assert rc == 0
    seqs = _parse_fasta(fa)
    gff_lines = gff.read_text(encoding="utf-8").splitlines()
    assert gff_lines[0] == "##gff-version 3"
    assert "##sequence-region chrI 1 4000" in gff_lines
    assert "##sequence-region chrII 1 4000" in gff_lines

    cds_count = 0
    gene_intervals: dict[str, list[tuple[int, int]]] = {}
    for line in gff_lines:
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        assert len(parts) == 9
        chrom, _, ftype, start_s, end_s, _, strand, _, attrs = parts
        start, end = int(start_s), int(end_s)
        assert 1 <= start <= end <= len(seqs[chrom])
        assert "ID=" in attrs
        if ftype == "gene":
            gene_intervals.setdefault(chrom, []).append((start, end))
        if ftype == "CDS":
            cds_count += 1
            sub = seqs[chrom][start - 1 : end]
            orf = sub if strand == "+" else _revcomp(sub)
            assert len(orf) % 3 == 0
            assert orf[:3] == "ATG"
            assert orf[-3:] in STOP_CODONS
            internal_codons = [orf[i : i + 3] for i in range(3, len(orf) - 3, 3)]
            assert all(c not in STOP_CODONS for c in internal_codons)

    assert cds_count == 10
    for intervals in gene_intervals.values():
        intervals.sort()
        for prev, curr in zip(intervals, intervals[1:]):
            assert prev[1] < curr[0]
