"""Unit tests for prepare_published_genotypes."""

from __future__ import annotations

from pathlib import Path

from scripts.prepare_published_genotypes import (
    prepare_published_genotypes,
    validate_published_genotypes,
)


def test_validate_rejects_missing_files(tmp_path: Path) -> None:
    assert validate_published_genotypes(tmp_path / "matrix", "bed") == 2


def test_validate_rejects_empty_files(tmp_path: Path) -> None:
    prefix = tmp_path / "matrix"
    for suf in (".bed", ".bim", ".fam"):
        prefix.with_suffix(suf).write_bytes(b"")
    assert validate_published_genotypes(prefix, "bed") == 2


def test_validate_accepts_valid_bed(tmp_path: Path) -> None:
    prefix = tmp_path / "matrix"
    prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01\x04")
    prefix.with_suffix(".bim").write_text("1\tsnp1\t0\t100\tA\tG\n", encoding="utf-8")
    prefix.with_suffix(".fam").write_text("0 sample1 0 0 0 -9\n", encoding="utf-8")
    assert validate_published_genotypes(prefix, "bed") == 0


def test_validate_rejects_duplicate_bim_and_fam_ids(tmp_path: Path) -> None:
    prefix = tmp_path / "matrix"
    prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01\x04")
    prefix.with_suffix(".bim").write_text(
        "1\tsnp1\t0\t100\tA\tG\n1\tsnp1\t0\t200\tC\tT\n", encoding="utf-8"
    )
    prefix.with_suffix(".fam").write_text("0 sample1 0 0 0 -9\n", encoding="utf-8")
    assert validate_published_genotypes(prefix, "bed") == 2

    prefix.with_suffix(".bim").write_text("1\tsnp1\t0\t100\tA\tG\n", encoding="utf-8")
    prefix.with_suffix(".fam").write_text(
        "0 sample1 0 0 0 -9\n0 sample1 0 0 0 -9\n", encoding="utf-8"
    )
    assert validate_published_genotypes(prefix, "bed") == 2


def test_validate_pgen_format(tmp_path: Path) -> None:
    prefix = tmp_path / "matrix"
    prefix.with_suffix(".pgen").write_bytes(b"data")
    prefix.with_suffix(".pvar").write_text("#CHROM\tPOS\tID\n1\t10\tsnp1\n", encoding="utf-8")
    prefix.with_suffix(".psam").write_text("#FID\tIID\n0\ts1\n", encoding="utf-8")
    assert validate_published_genotypes(prefix, "pgen") == 0


def test_prepare_published_genotypes_separates_cnv_and_writes_report(tmp_path: Path) -> None:
    in_prefix = tmp_path / "raw_pop"
    in_prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01\x04")
    in_prefix.with_suffix(".bim").write_text(
        "1\tsnp1\t0\t100\tA\tG\n"
        "1\tsnp2\t0\t200\tC\tT\n"
        "1\tCNV_1\t0\t300\tCNVDUP\tCNVREF\n",
        encoding="utf-8",
    )
    in_prefix.with_suffix(".fam").write_text(
        "F1 S1 0 0 0 -9\nF2 S2 0 0 0 -9\n", encoding="utf-8"
    )
    out_prefix = tmp_path / "out" / "genotypes.snps"
    report = tmp_path / "out" / "validation.tsv"
    cmds: list[list[str]] = []

    def fake_run(cmd, capture_output=True, text=True):
        cmds.append(cmd)
        for suf in (".bed", ".bim", ".fam"):
            Path(str(out_prefix) + suf).write_bytes(b"ok")
        return type("Res", (), {"returncode": 0, "stdout": "", "stderr": ""})()

    code = prepare_published_genotypes(
        in_prefix, out_prefix, report, fmt="bed", chr_set=16, threads=2, memory_mb=512, run_fn=fake_run
    )
    assert code == 0
    assert len(cmds) == 1
    assert "--snps-only" in cmds[0] and "just-acgt" in cmds[0]
    assert "--chr-set" in cmds[0] and "16" in cmds[0]
    assert "--memory" in cmds[0] and "512" in cmds[0]
    rep = report.read_text(encoding="utf-8")
    assert "snp_acgt_markers\t2" in rep
    assert "non_acgt_cnv_markers\t1" in rep
