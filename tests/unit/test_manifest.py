"""Unit tests for sample manifest validation."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from scripts.validate_manifest import REQUIRED, validate_manifest

COLUMNS = [
    "sample_id",
    "run_accession",
    "fastq_1",
    "fastq_2",
    "library_layout",
    "platform",
    "ploidy",
    "is_euploid",
]


def _write_manifest(tmp_path: Path, rows: list[list[str]]) -> Path:
    path = tmp_path / "samples.tsv"
    pd.DataFrame(rows, columns=COLUMNS).to_csv(path, sep="\t", index=False)
    return path


def test_manifest_accepts_valid_rows(tmp_path: Path) -> None:
    r1 = tmp_path / "a_R1.fq.gz"
    r2 = tmp_path / "a_R2.fq.gz"
    r1.write_bytes(b"r1")
    r2.write_bytes(b"r2")
    path = _write_manifest(
        tmp_path,
        [["YEAST_001", "ERR1", str(r1), str(r2), "PAIRED", "ILLUMINA", "2", "true"]],
    )
    assert set(REQUIRED) == set(COLUMNS)
    assert validate_manifest(path, check_files=True) == 0


def test_manifest_rejects_missing_columns(tmp_path: Path) -> None:
    path = tmp_path / "samples.tsv"
    pd.DataFrame(
        [["A", "ERR1", "a_R1.fq.gz", "a_R2.fq.gz"]],
        columns=["sample_id", "run_accession", "fastq_1", "fastq_2"],
    ).to_csv(path, sep="\t", index=False)
    assert validate_manifest(path) != 0


def test_manifest_rejects_duplicate_sample_ids(tmp_path: Path) -> None:
    path = _write_manifest(
        tmp_path,
        [
            ["A", "ERR1", "a_R1.fq.gz", "a_R2.fq.gz", "PAIRED", "ILLUMINA", "2", "true"],
            ["A", "ERR2", "b_R1.fq.gz", "b_R2.fq.gz", "PAIRED", "ILLUMINA", "2", "true"],
        ],
    )
    assert validate_manifest(path) != 0


def test_manifest_rejects_empty_mate_path(tmp_path: Path) -> None:
    path = _write_manifest(
        tmp_path,
        [["A", "ERR1", "a_R1.fq.gz", "", "PAIRED", "ILLUMINA", "2", "true"]],
    )
    assert validate_manifest(path) != 0


def test_manifest_rejects_non_paired_layout(tmp_path: Path) -> None:
    path = _write_manifest(
        tmp_path,
        [["A", "ERR1", "a_R1.fq.gz", "a_R2.fq.gz", "SINGLE", "ILLUMINA", "2", "true"]],
    )
    assert validate_manifest(path) != 0


def test_manifest_rejects_unsupported_branch_a_ploidy(tmp_path: Path) -> None:
    path = _write_manifest(
        tmp_path,
        [["A", "ERR1", "a_R1.fq.gz", "a_R2.fq.gz", "PAIRED", "ILLUMINA", "3", "true"]],
    )
    assert validate_manifest(path) != 0
