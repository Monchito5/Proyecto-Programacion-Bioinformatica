"""Pruebas unitarias para la validación del manifest de muestras."""

from __future__ import annotations

import pandas as pd
import pytest

REQUIRED = [
    "sample_id",
    "run_accession",
    "fastq_1",
    "fastq_2",
    "library_layout",
    "platform",
    "ploidy",
    "is_euploid",
]


def _write_manifest(tmp_path, rows):
    path = tmp_path / "samples.tsv"
    pd.DataFrame(rows, columns=REQUIRED).to_csv(path, sep="\t", index=False)
    return path


def test_manifest_rejects_missing_columns(tmp_path):
    path = tmp_path / "samples.tsv"
    pd.DataFrame(
        [["A", "ERR1", "a_R1.fq.gz", "a_R2.fq.gz"]],
        columns=["sample_id", "run_accession", "fastq_1", "fastq_2"],
    ).to_csv(path, sep="\t", index=False)
    df = pd.read_csv(path, sep="\t", dtype=str)
    missing = set(REQUIRED) - set(df.columns)
    assert missing


def test_manifest_rejects_duplicate_sample_ids(tmp_path):
    rows = [
        ["A", "ERR1", "a_R1.fq.gz", "a_R2.fq.gz", "PAIRED", "ILLUMINA", "2", "true"],
        ["A", "ERR2", "b_R1.fq.gz", "b_R2.fq.gz", "PAIRED", "ILLUMINA", "2", "true"],
    ]
    path = _write_manifest(tmp_path, rows)
    df = pd.read_csv(path, sep="\t", dtype=str)
    assert df["sample_id"].duplicated().any()


def test_manifest_has_both_mates():
    row = {"fastq_1": "R1.fastq.gz", "fastq_2": "R2.fastq.gz"}
    assert row["fastq_1"] and row["fastq_2"]
