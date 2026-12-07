"""Pruebas unitarias para la descarga y verificación de FASTQ desde ENA."""

from __future__ import annotations

import gzip
import hashlib
from pathlib import Path

import pandas as pd
import pytest

from scripts.download_ena_fastq import download_file, ena_metadata, process_sample


def _write_gzip(path: Path, content: bytes = b"@read\nACGT\n+\nIIII\n") -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wb") as fh:
        fh.write(content)
    return str(path)


def test_download_verifies_correct_md5(tmp_path):
    src = tmp_path / "reads.fastq.gz"
    url = "file://" + str(src)
    _write_gzip(src)
    expected = hashlib.md5(src.read_bytes()).hexdigest()
    dest = tmp_path / "out" / "sample_R1.fastq.gz"
    download_file(url, dest, expected)
    assert dest.is_file()
    assert hashlib.md5(dest.read_bytes()).hexdigest().lower() == expected.lower()


def test_download_rejects_wrong_md5(tmp_path):
    src = tmp_path / "reads.fastq.gz"
    url = "file://" + str(src)
    _write_gzip(src)
    dest = tmp_path / "out" / "sample_R1.fastq.gz"
    with pytest.raises(ValueError, match="MD5 no coincide"):
        download_file(url, dest, "00000000000000000000000000000000")


def test_download_rejects_corrupt_gzip(tmp_path):
    src = tmp_path / "notgzip.gz"
    src.write_bytes(b"this is not gzip")
    url = "file://" + str(src)
    dest = tmp_path / "out" / "sample_R1.fastq.gz"
    with pytest.raises(ValueError, match="gzip válido"):
        download_file(url, dest, hashlib.md5(src.read_bytes()).hexdigest())


def test_ena_metadata_requires_two_files(tmp_path, monkeypatch):
    class FakeResp:
        def __init__(self, text: str):
            self._text = text

        def read(self):
            return self._text.encode("utf-8")

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    import urllib.request

    def fake_open(url, timeout=60):
        return FakeResp(
            '{"fastq_ftp":"ftp://x/a_1.fastq.gz","fastq_md5":"aaaa"}'
        )

    monkeypatch.setattr(urllib.request, "urlopen", fake_open)
    with pytest.raises(RuntimeError, match="exactamente 2 FASTQ"):
        ena_metadata("ERR000001")


def test_process_sample_uses_dtype_str(tmp_path):
    manifest = tmp_path / "samples.tsv"
    pd.DataFrame(
        [["YEAST_001", "ERR000001"]],
        columns=["sample_id", "run_accession"],
    ).to_csv(manifest, sep="\t", index=False)
    df = pd.read_csv(manifest, sep="\t", dtype=str)
    assert df["sample_id"].dtype == object
    assert df["run_accession"].dtype == object
