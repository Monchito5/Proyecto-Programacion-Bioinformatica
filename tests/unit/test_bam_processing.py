"""Pruebas unitarias para run_bam_processing."""

from __future__ import annotations

from pathlib import Path

import pytest

from scripts.run_bam_processing import process_bam


class FakeResult:
    returncode = 0
    stdout = ""
    stderr = ""


def test_process_bam_rejects_missing_input(tmp_path):
    missing = tmp_path / "nope.bam"
    out_bam = tmp_path / "out" / "sample.sorted.bam"

    def fake_run(cmd, capture_output=True, text=True):
        class Result:
            returncode = 1
            stderr = "samtools error"
        return Result()

    code = process_bam(
        missing, "YEAST_001", out_bam,
        tmp_path / "out" / "sample.bam.bai",
        tmp_path / "out" / "sample.flagstat.txt",
        tmp_path / "out" / "sample.coverage.tsv",
        run_fn=fake_run,
    )
    assert code != 0


def test_process_bam_missing_tool(tmp_path):
    input_bam = tmp_path / "input.bam"
    input_bam.write_bytes(b"BAM\x01\x02\x03\x04")
    out_bam = tmp_path / "out" / "sample.sorted.bam"

    def fake_run(cmd, capture_output=True, text=True):
        raise FileNotFoundError("samtools")

    code = process_bam(
        input_bam, "YEAST_001", out_bam,
        tmp_path / "out" / "sample.bam.bai",
        tmp_path / "out" / "sample.flagstat.txt",
        tmp_path / "out" / "sample.coverage.tsv",
        run_fn=fake_run,
    )
    assert code == 127


def test_process_bam_success(tmp_path):
    input_bam = tmp_path / "input.bam"
    input_bam.write_bytes(b"BAM\x01\x02\x03\x04")
    out_dir = tmp_path / "out"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_bam = out_dir / "sample.sorted.bam"
    out_bai = out_dir / "sample.bam.bai"
    out_flagstat = out_dir / "sample.flagstat.txt"
    out_coverage = out_dir / "sample.coverage.tsv"

    # Crear archivos intermedios que samtools habría generado
    out_sorted = out_dir / "sample.sorted.sorted.bam"
    out_fixmate = out_dir / "sample.sorted.fixmate.bam"
    out_markdup = out_dir / "sample.sorted.markdup.bam"
    for p in (out_sorted, out_fixmate, out_markdup):
        p.write_bytes(b"tmp")

    def fake_run(cmd, capture_output=True, text=True):
        if cmd[1] == "index":
            Path(cmd[3]).touch()
        return FakeResult()

    import scripts.run_bam_processing as rb_module

    monkeypatch = pytest.MonkeyPatch()
    monkeypatch.setattr(rb_module.subprocess, "run", fake_run)

    code = process_bam(
        input_bam, "YEAST_001", out_bam, out_bai, out_flagstat, out_coverage,
        run_fn=fake_run,
    )
    assert code == 0
    assert out_bam.is_file()
    assert out_bai.is_file()
