"""Pruebas unitarias para la descarga y indexación de la referencia S288C."""

from __future__ import annotations

import gzip
import hashlib
from pathlib import Path

import pytest

from scripts.download_reference import _md5_of_file, download_file, index_fasta


def _write_gzip(path: Path, content: bytes = b">chr1\nACGT\n") -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wb") as fh:
        fh.write(content)
    return str(path)


def test_download_verifies_correct_md5(tmp_path, monkeypatch):
    src = tmp_path / "ref.fa.gz"
    _write_gzip(src)
    expected = hashlib.md5(src.read_bytes()).hexdigest()
    dest = tmp_path / "out" / "s288c.fa"

    class FakeResp:
        def __init__(self, data: bytes):
            self._data = data
            self._pos = 0

        def read(self, n=-1):
            if self._pos >= len(self._data):
                return b""
            chunk = self._data[self._pos : self._pos + n]
            self._pos += len(chunk)
            return chunk

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    import urllib.request

    monkeypatch.setattr(urllib.request, "urlopen", lambda u, timeout=120: FakeResp(src.read_bytes()))
    download_file("file://fake", dest, expected)
    assert dest.is_file()
    assert _md5_of_file(dest).lower() == expected.lower()


def test_download_rejects_wrong_md5(tmp_path, monkeypatch):
    src = tmp_path / "ref.fa.gz"
    _write_gzip(src)
    dest = tmp_path / "out" / "s288c.fa"

    class FakeResp:
        def __init__(self, data: bytes):
            self._data = data
            self._pos = 0

        def read(self, n=-1):
            if self._pos >= len(self._data):
                return b""
            chunk = self._data[self._pos : self._pos + n]
            self._pos += len(chunk)
            return chunk

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    import urllib.request

    monkeypatch.setattr(urllib.request, "urlopen", lambda u, timeout=120: FakeResp(src.read_bytes()))
    with pytest.raises(ValueError, match="MD5 mismatch"):
        download_file("file://fake", dest, "00000000000000000000000000000000")


def test_md5_matches_known_content(tmp_path):
    content = b">chr1\nACGT\n"
    path = tmp_path / "test_md5_ref.fa"
    path.write_bytes(content)
    assert _md5_of_file(path) == hashlib.md5(content).hexdigest()


def test_download_gzip_cleans_part_file_and_index_accepts_run_fn(tmp_path, monkeypatch):
    src = tmp_path / "ref.fa.gz"
    _write_gzip(src, b">chrI\nACGT\n")
    dest = tmp_path / "out" / "s288c.fa"
    import urllib.request

    class FakeResp:
        def __init__(self, data: bytes):
            self._data = data
            self._pos = 0

        def read(self, n=-1):
            chunk = self._data[self._pos :] if n < 0 else self._data[self._pos : self._pos + n]
            self._pos += len(chunk)
            return chunk

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    monkeypatch.setattr(urllib.request, "urlopen", lambda u, timeout=120: FakeResp(src.read_bytes()))
    download_file("https://example.org/ref.fa.gz", dest)
    assert dest.is_file()
    assert not dest.with_suffix(".fa.part.gz").exists()

    cmds = []

    def fake_run(cmd, capture_output=True, text=True):
        cmds.append(cmd)
        return type("Res", (), {"returncode": 0, "stderr": ""})()

    index_fasta(dest, run_fn=fake_run)
    assert cmds[0][:2] == ["samtools", "faidx"]
    assert cmds[1][:2] == ["bwa", "index"]
