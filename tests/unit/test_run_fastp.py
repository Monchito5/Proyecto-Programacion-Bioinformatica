"""Pruebas unitarias para run_fastp."""

from __future__ import annotations

from pathlib import Path

import pytest

from scripts.run_fastp import run_fastp


def test_run_fastp_rejects_missing_input(tmp_path, monkeypatch):
    missing = tmp_path / "nope_R1.fastq.gz"
    r2 = tmp_path / "nope_R2.fastq.gz"
    r2.write_bytes(b"@read\nACGT\n+\nIIII\n")
    out_r1 = tmp_path / "out" / "nope_R1.clean.fastq.gz"
    out_r2 = tmp_path / "out" / "nope_R2.clean.fastq.gz"
    out_html = tmp_path / "out" / "nope.fastp.html"
    out_json = tmp_path / "out" / "nope.fastp.json"

    class Result:
        returncode = 1
        stdout = ""
        stderr = "error"

    def fake_run(cmd, capture_output=True, text=True):
        return Result()

    import scripts.run_fastp as rf_module

    monkeypatch.setattr(rf_module.subprocess, "run", fake_run)

    code = run_fastp(missing, r2, out_r1, out_r2, out_html, out_json)
    assert code != 0


def test_run_fastp_validates_json_output(tmp_path, monkeypatch):
    from scripts import run_fastp as rf_module

    captured = {}

    def fake_run(cmd, capture_output=True, text=True):
        class Result:
            returncode = 0
            stdout = ""
            stderr = ""
        out_json = Path(cmd[cmd.index("--json") + 1])
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text('{"fastp_version": "0.23.4"}')
        captured["cmd"] = cmd
        return Result()

    monkeypatch.setattr(rf_module.subprocess, "run", fake_run)

    r1 = tmp_path / "in_R1.fastq.gz"
    r2 = tmp_path / "in_R2.fastq.gz"
    r1.write_bytes(b"@read\nACGT\n+\nIIII\n")
    r2.write_bytes(b"@read\nACGT\n+\nIIII\n")

    code = run_fastp(
        r1,
        r2,
        tmp_path / "out_R1.fastq.gz",
        tmp_path / "out_R2.fastq.gz",
        tmp_path / "out.html",
        tmp_path / "out.json",
        detect_adapter_for_pe=True,
        threads=4,
        run_fn=fake_run,
    )
    assert code == 0
    in1_index = captured["cmd"].index("--in1")
    assert captured["cmd"][in1_index + 1] == str(r1)
    assert captured["cmd"][captured["cmd"].index("--thread") + 1] == "4"
    assert "--qualified_quality_phred" in captured["cmd"]
    assert "--length_required" in captured["cmd"]
    assert "--detect_adapter_for_pe" in captured["cmd"]

