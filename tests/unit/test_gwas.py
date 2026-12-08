"""Unit tests for run_gwas."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from scripts.run_gwas import gwas


def test_gwas_rejects_missing_input(tmp_path: Path) -> None:
    missing = tmp_path / "nope.bed"
    pheno = tmp_path / "pheno.tsv"
    covar = tmp_path / "covar.tsv"
    out_prefix = tmp_path / "out" / "gwas"

    def fake_run(cmd, capture_output=True, text=True):
        return type("Res", (), {"returncode": 1, "stdout": "", "stderr": "plink2 error"})()

    code = gwas(missing, pheno, covar, out_prefix, run_fn=fake_run)
    assert code != 0


def test_gwas_missing_tool(tmp_path: Path) -> None:
    prefix = tmp_path / "matrix"
    for suf in (".bed", ".bim", ".fam"):
        prefix.with_suffix(suf).write_bytes(b"data")
    pheno = tmp_path / "pheno.tsv"
    pheno.write_text("#FID\tIID\tstress_growth\n0\ts1\t0.5\n", encoding="utf-8")
    covar = tmp_path / "covar.tsv"
    covar.write_text("#FID\tIID\tPC1\n0\ts1\t0.1\n", encoding="utf-8")

    def fake_run(cmd, capture_output=True, text=True):
        raise FileNotFoundError("plink2")

    code = gwas(prefix, pheno, covar, tmp_path / "out" / "gwas", run_fn=fake_run)
    assert code == 127


def test_gwas_flags_bonferroni_summary_and_hits(tmp_path: Path) -> None:
    prefix = tmp_path / "matrix"
    for suf in (".bed", ".bim", ".fam"):
        prefix.with_suffix(suf).write_bytes(b"data")
    pheno = tmp_path / "pheno.tsv"
    pheno.write_text("#FID\tIID\tstress_growth\n0\ts1\t0.5\n", encoding="utf-8")
    covar = tmp_path / "covar.tsv"
    covar.write_text("#FID\tIID\tPC1\tPC2\tPC3\n0\ts1\t0.1\t0.2\t0.3\n", encoding="utf-8")
    out_prefix = tmp_path / "out" / "gwas"
    summary_out = tmp_path / "out" / "gwas_summary.tsv"
    hits_out = tmp_path / "out" / "significant_hits.tsv"
    cmds: list[list[str]] = []

    def fake_run(cmd, capture_output=True, text=True):
        cmds.append(cmd)
        out_glm = Path(f"{out_prefix}.stress_growth.glm.linear")
        out_glm.parent.mkdir(parents=True, exist_ok=True)
        out_glm.write_text(
            "#CHROM\tPOS\tID\tREF\tALT\tA1\tTEST\tOBS_CT\tBETA\tSE\tT_STAT\tP\n"
            "1\t100\tSNP1\tA\tG\tG\tADD\t100\t0.9\t0.1\t9.0\t1e-8\n"
            "1\t200\tSNP2\tC\tT\tT\tADD\t100\t0.1\t0.2\t0.5\t0.6\n"
            "1\t300\tSNP3\tG\tA\tA\tADD\t100\tNA\tNA\tNA\tNA\n"
            "1\t100\tSNP1\tA\tG\tG\tPC1\t100\t0.1\t0.1\t1.0\t0.3\n",
            encoding="utf-8",
        )
        return type("Res", (), {"returncode": 0, "stdout": "", "stderr": ""})()

    code = gwas(
        prefix,
        pheno,
        covar,
        out_prefix,
        phenotype_column="stress_growth",
        pca_covariates=3,
        alpha=0.05,
        chr_set=16,
        threads=2,
        memory_mb=512,
        out_summary=summary_out,
        out_hits=hits_out,
        run_fn=fake_run,
    )
    assert code == 0
    assert len(cmds) == 1
    cmd = cmds[0]
    assert "hide-covar" in cmd and "hide-codar" not in cmd
    assert "--covar-name" in cmd and "--covar-col" not in cmd
    assert "--pheno-name" in cmd and "stress_growth" in cmd
    assert "--covar-variance-standardize" in cmd
    assert "--chr-set" in cmd and "16" in cmd
    assert "--memory" in cmd and "512" in cmd

    summary = pd.read_csv(summary_out, sep="\t", dtype=str)
    assert int(summary.loc[0, "n_valid_tests"]) == 2
    assert float(summary.loc[0, "bonferroni_threshold"]) == 0.025
    assert int(summary.loc[0, "n_significant"]) == 1

    hits = pd.read_csv(hits_out, sep="\t", dtype=str)
    assert list(hits["ID"]) == ["SNP1"]
