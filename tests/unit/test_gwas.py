"""Pruebas unitarias para run_gwas."""

from __future__ import annotations

from pathlib import Path

import pytest

from scripts.run_gwas import gwas


class FakeResult:
    returncode = 0
    stdout = ""
    stderr = ""


def test_gwas_rejects_missing_input(tmp_path):
    missing = tmp_path / "nope.bed"
    pheno = tmp_path / "pheno.tsv"
    covar = tmp_path / "covar.tsv"
    out_prefix = tmp_path / "out" / "gwas"

    def fake_run(cmd, capture_output=True, text=True):
        class Result:
            returncode = 1
            stderr = "plink2 error"
        return Result()

    code = gwas(missing, pheno, covar, out_prefix, run_fn=fake_run)
    assert code != 0


def test_gwas_missing_tool(tmp_path):
    prefix = tmp_path / "matrix"
    for suf in (".bed", ".bim", ".fam"):
        prefix.with_suffix(suf).write_bytes(b"data")
    pheno = tmp_path / "pheno.tsv"
    pheno.write_text("FID\tIID\tPhenotype\n0\ts1\t0.5\n")
    covar = tmp_path / "covar.tsv"
    covar.write_text("FID\tIID\tPC1\n0\ts1\t0.1\n")
    out_prefix = tmp_path / "out" / "gwas"

    def fake_run(cmd, capture_output=True, text=True):
        raise FileNotFoundError("plink2")

    code = gwas(prefix, pheno, covar, out_prefix, run_fn=fake_run)
    assert code == 127


def test_gwas_success(tmp_path):
    prefix = tmp_path / "matrix"
    for suf in (".bed", ".bim", ".fam"):
        prefix.with_suffix(suf).write_bytes(b"data")
    pheno = tmp_path / "pheno.tsv"
    pheno.write_text("FID\tIID\tPhenotype\n0\ts1\t0.5\n")
    covar = tmp_path / "covar.tsv"
    covar.write_text("FID\tIID\tPC1\n0\ts1\t0.1\n")
    out_prefix = tmp_path / "out" / "gwas"
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    def fake_run(cmd, capture_output=True, text=True):
        if "--glm" in cmd:
            out_glm = Path(str(out_prefix) + ".glm.linear")
            out_glm.parent.mkdir(parents=True, exist_ok=True)
            out_glm.write_text("CHROM\tPOS\tID\tREF\tALT\tA1\tOBS_CT\tBETA\tSE\tP\n")
        class Result:
            returncode = 0
            stdout = ""
            stderr = ""
        return Result()

    import scripts.run_gwas as gwas_module

    monkeypatch = pytest.MonkeyPatch()
    monkeypatch.setattr(gwas_module.subprocess, "run", fake_run)

    code = gwas(prefix, pheno, covar, out_prefix)
    assert code == 0
