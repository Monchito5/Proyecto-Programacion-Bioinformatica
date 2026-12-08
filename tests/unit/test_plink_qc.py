"""Pruebas unitarias para run_plink_qc."""

from __future__ import annotations

from pathlib import Path

import pytest

from scripts.run_plink_qc import population_qc


class FakeResult:
    returncode = 0
    stdout = ""
    stderr = ""


def test_population_qc_rejects_missing_input(tmp_path):
    missing = tmp_path / "nope.bed"
    out_prefix = tmp_path / "out" / "qc"

    def fake_run(cmd, capture_output=True, text=True):
        class Result:
            returncode = 1
            stderr = "plink2 error"
        return Result()

    code = population_qc(
        missing, out_prefix, run_fn=fake_run,
    )
    assert code != 0


def test_population_qc_missing_tool(tmp_path):
    prefix = tmp_path / "matrix"
    for suf in (".bed", ".bim", ".fam"):
        prefix.with_suffix(suf).write_bytes(b"data")
    out_prefix = tmp_path / "out" / "qc"

    def fake_run(cmd, capture_output=True, text=True):
        raise FileNotFoundError("plink2")

    code = population_qc(
        prefix, out_prefix, run_fn=fake_run,
    )
    assert code == 127


def test_population_qc_success(tmp_path):
    prefix = tmp_path / "matrix"
    prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01\x04")
    prefix.with_suffix(".bim").write_text("1\tsnp1\t0\t100\tA\tG\n")
    prefix.with_suffix(".fam").write_text("0\tsample1\t0\t0\t0\t-9\n")
    out_prefix = tmp_path / "out" / "qc"
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    cmds: list[list[str]] = []

    def fake_run(cmd, capture_output=True, text=True):
        cmds.append(cmd)
        out_prefix_parent = Path(cmd[cmd.index("--out") + 1]).parent
        out_prefix_parent.mkdir(parents=True, exist_ok=True)
        for suf in (".bed", ".bim", ".fam"):
            Path(str(out_prefix) + suf).write_bytes(b"qc")
        class Result:
            returncode = 0
            stdout = ""
            stderr = ""
        return Result()

    code = population_qc(prefix, out_prefix, chr_set=16, threads=2, memory_mb=512, run_fn=fake_run)
    assert code == 0
    assert "--chr-set" in cmds[0] and "16" in cmds[0]
    assert "--threads" in cmds[0] and "2" in cmds[0]
    assert "--memory" in cmds[0] and "512" in cmds[0]
