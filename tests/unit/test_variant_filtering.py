"""Pruebas unitarias para run_variant_filtering."""

from __future__ import annotations

from pathlib import Path

import pytest

from scripts.run_variant_filtering import filter_variants


class FakeResult:
    returncode = 0
    stdout = ""
    stderr = ""


def test_filter_variants_rejects_missing_input(tmp_path):
    missing = tmp_path / "nope.vcf.gz"
    out_vcf = tmp_path / "out" / "variants.filtered.vcf.gz"

    def fake_run(cmd, capture_output=True, text=True):
        class Result:
            returncode = 1
            stdout = ""
            stderr = "bcftools error"
        return Result()

    code = filter_variants(
        missing, tmp_path / "ref.fa", out_vcf, tmp_path / "out" / "stats.tsv",
        run_fn=fake_run,
    )
    assert code != 0


def test_filter_variants_missing_tool(tmp_path):
    input_vcf = tmp_path / "input.vcf.gz"
    input_vcf.write_bytes(b"not a vcf")
    out_vcf = tmp_path / "out" / "variants.filtered.vcf.gz"

    def fake_run(cmd, capture_output=True, text=True):
        raise FileNotFoundError("bcftools")

    code = filter_variants(
        input_vcf, tmp_path / "ref.fa", out_vcf, tmp_path / "out" / "stats.tsv",
        run_fn=fake_run,
    )
    assert code == 127


def test_filter_variants_success(tmp_path):
    input_vcf = tmp_path / "input.vcf.gz"
    input_vcf.write_bytes(b"##fileformat=VCFv4.2\n#CHROM\tPOS\n1\t100\n")
    ref = tmp_path / "ref.fa"
    ref.write_bytes(b">chr1\nACGT\n")
    out_dir = tmp_path / "out"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_vcf = out_dir / "variants.filtered.vcf.gz"
    out_stats = out_dir / "stats.tsv"

    out_norm = out_vcf.with_suffix(".norm.vcf.gz")
    out_filtered = out_vcf.with_suffix(".filtered.tmp.vcf.gz")
    for p in (out_norm, out_filtered):
        p.write_bytes(b"tmp")

    def fake_run(cmd, capture_output=True, text=True):
        if cmd[1] == "view" and "-H" in cmd:
            class Result:
                returncode = 0
                stdout = "1\t100\n1\t200\n"
                stderr = ""
            return Result()
        if cmd[1] == "norm":
            out_norm.write_bytes(b"norm")
        if cmd[1] == "view" and "-o" in cmd:
            out_idx = cmd.index("-o")
            Path(cmd[out_idx + 1]).touch()
        class Result:
            returncode = 0
            stdout = ""
            stderr = ""
        return Result()

    import scripts.run_variant_filtering as vf_module

    monkeypatch = pytest.MonkeyPatch()
    monkeypatch.setattr(vf_module.subprocess, "run", fake_run)

    code = filter_variants(
        input_vcf, ref, out_vcf, out_stats,
    )
    assert code == 0
    assert out_vcf.is_file()
    assert out_stats.is_file()
    stats = out_stats.read_text(encoding="utf-8")
    assert "variants_before" in stats
    assert "variants_after" in stats
