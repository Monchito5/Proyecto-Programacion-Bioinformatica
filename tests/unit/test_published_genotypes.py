"""Pruebas unitarias para prepare_published_genotypes."""

from __future__ import annotations

from pathlib import Path

import pytest

from scripts.prepare_published_genotypes import validate_published_genotypes


def test_validate_rejects_missing_files(tmp_path):
    prefix = tmp_path / "matrix"
    code = validate_published_genotypes(prefix, "bed")
    assert code == 2


def test_validate_rejects_empty_files(tmp_path):
    prefix = tmp_path / "matrix"
    for suf in (".bed", ".bim", ".fam"):
        prefix.with_suffix(suf).write_bytes(b"")
    code = validate_published_genotypes(prefix, "bed")
    assert code == 2


def test_validate_accepts_valid_bed(tmp_path):
    prefix = tmp_path / "matrix"
    prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01\x04")
    prefix.with_suffix(".bim").write_text("1\tsnp1\t0\t100\tA\tG\n")
    prefix.with_suffix(".fam").write_text("0\tsample1\t0\t0\t0\t-9\n")
    code = validate_published_genotypes(prefix, "bed")
    assert code == 0


def test_validate_rejects_duplicate_ids(tmp_path):
    prefix = tmp_path / "matrix"
    prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01\x04")
    prefix.with_suffix(".bim").write_text(
        "1\tsnp1\t0\t100\tA\tG\n1\tsnp1\t0\t200\tC\tT\n"
    )
    prefix.with_suffix(".fam").write_text("0\tsample1\t0\t0\t0\t-9\n")
    code = validate_published_genotypes(prefix, "bed")
    assert code == 2


def test_validate_pgen_format(tmp_path):
    prefix = tmp_path / "matrix"
    for suf in (".pgen", ".psam", ".pvar"):
        prefix.with_suffix(suf).write_bytes(b"data")
    code = validate_published_genotypes(prefix, "pgen")
    assert code == 0
