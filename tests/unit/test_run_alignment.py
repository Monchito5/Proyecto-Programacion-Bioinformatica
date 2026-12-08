"""Pruebas unitarias para run_alignment."""

from __future__ import annotations

from pathlib import Path

import pytest

from scripts.run_alignment import run_bwa_mem


class FakeResult:
    returncode = 0
    stdout = ""
    stderr = ""


def test_run_bwa_mem_rejects_missing_input(tmp_path):
    missing = tmp_path / "nope_R1.clean.fastq.gz"
    r2 = tmp_path / "nope_R2.clean.fastq.gz"
    r2.write_bytes(b"@read\nACGT\n+\nIIII\n")
    out_bam = tmp_path / "out" / "sample.bam"

    def fake_run(cmd, capture_output=True, text=True):
        class Result:
            returncode = 1
            stdout = ""
            stderr = "bwa error"
        return Result()

    code = run_bwa_mem(
        tmp_path / "ref.fa", missing, r2, "YEAST_001", "ERR001", "ILLUMINA", out_bam,
        run_fn=fake_run,
    )
    assert code != 0


def test_run_bwa_mem_missing_tool(tmp_path):
    r1 = tmp_path / "R1.fastq.gz"
    r2 = tmp_path / "R2.fastq.gz"
    r1.write_bytes(b"@read\nACGT\n+\nIIII\n")
    r2.write_bytes(b"@read\nACGT\n+\nIIII\n")
    out_bam = tmp_path / "out" / "sample.bam"

    def fake_run(cmd, capture_output=True, text=True):
        raise FileNotFoundError("bwa")

    code = run_bwa_mem(
        tmp_path / "ref.fa", r1, r2, "YEAST_001", "ERR001", "ILLUMINA", out_bam,
        run_fn=fake_run,
    )
    assert code == 127


def test_read_group_contains_sm_id(tmp_path):
    cmd_capture = []

    def fake_run(cmd, capture_output=True, text=True):
        cmd_capture.append(cmd)
        return FakeResult()

    (tmp_path / "ref.fa").write_bytes(b">chr1\nACGT\n")
    (tmp_path / "R1.fastq.gz").write_bytes(b"@read\nACGT\n+\nIIII\n")
    (tmp_path / "R2.fastq.gz").write_bytes(b"@read\nACGT\n+\nIIII\n")

    out_bam = tmp_path / "out" / "sample.bam"
    run_bwa_mem(
        tmp_path / "ref.fa",
        tmp_path / "R1.fastq.gz",
        tmp_path / "R2.fastq.gz",
        "YEAST_001",
        "ERR001",
        "ILLUMINA",
        out_bam,
        run_fn=fake_run,
    )
    assert len(cmd_capture) == 3
    bwa_cmd = cmd_capture[0]
    rg_parts = [c for c in bwa_cmd if "SM:YEAST_001" in c]
    assert len(rg_parts) == 1
    assert "ID:ERR001" in rg_parts[0]
    assert "PL:ILLUMINA" in rg_parts[0]
    assert "-m" in cmd_capture[1] and "64M" in cmd_capture[1]
