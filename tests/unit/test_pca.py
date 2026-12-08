"""Pruebas unitarias para run_pca."""

from __future__ import annotations

from pathlib import Path

import pytest

from scripts.run_pca import pca


class FakeResult:
    returncode = 0
    stdout = ""
    stderr = ""


def test_pca_rejects_missing_input(tmp_path):
    missing = tmp_path / "nope.bed"
    out_prefix = tmp_path / "out" / "pca"

    def fake_run(cmd, capture_output=True, text=True):
        class Result:
            returncode = 1
            stderr = "plink2 error"
        return Result()

    code = pca(
        missing, out_prefix, run_fn=fake_run,
    )
    assert code != 0


def test_pca_missing_tool(tmp_path):
    prefix = tmp_path / "matrix"
    for suf in (".bed", ".bim", ".fam"):
        prefix.with_suffix(suf).write_bytes(b"data")
    out_prefix = tmp_path / "out" / "pca"

    def fake_run(cmd, capture_output=True, text=True):
        raise FileNotFoundError("plink2")

    code = pca(
        prefix, out_prefix, run_fn=fake_run,
    )
    assert code == 127


def test_pca_success(tmp_path):
    prefix = tmp_path / "matrix"
    for suf in (".bed", ".bim", ".fam"):
        prefix.with_suffix(suf).write_bytes(b"data")
    out_prefix = tmp_path / "out" / "genotypes.qc.pca"

    cmds: list[list[str]] = []

    def fake_run(cmd, capture_output=True, text=True):
        cmds.append(cmd)
        if "--indep-pairwise" in cmd:
            out_prefix_parent = Path(cmd[cmd.index("--out") + 1]).parent
            out_prefix_parent.mkdir(parents=True, exist_ok=True)
            prune_in = Path(str(cmd[cmd.index("--out") + 1]) + ".prune.in")
            prune_in.write_text("1\tsnp1\n")
        if "--pca" in cmd:
            assert "vars" not in cmd
            extract_path = Path(cmd[cmd.index("--extract") + 1])
            assert extract_path.is_file(), f"missing prune.in: {extract_path}"
            out_eigenvec = Path(cmd[cmd.index("--out") + 1] + ".eigenvec")
            out_eigenval = Path(cmd[cmd.index("--out") + 1] + ".eigenval")
            out_eigenvec.parent.mkdir(parents=True, exist_ok=True)
            out_eigenvec.write_text("#FID\tIID\tPC1\n0\tsample1\t0.1\n")
            out_eigenval.write_text("5.0\n")
        class Result:
            returncode = 0
            stdout = ""
            stderr = ""
        return Result()

    code = pca(prefix, out_prefix, chr_set=16, threads=2, run_fn=fake_run)
    assert code == 0
    assert "--chr-set" in cmds[1] and "16" in cmds[1]
    assert "--memory" in cmds[1] and "640" in cmds[1]
