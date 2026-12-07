"""Pruebas unitarias para run_variant_calling."""

from __future__ import annotations

from pathlib import Path

import pytest

from scripts.run_variant_calling import joint_variant_calling


class FakeResult:
    returncode = 0
    stdout = b""
    stderr = ""


def test_joint_variant_calling_rejects_missing_bam_list(tmp_path):
    out_vcf = tmp_path / "out" / "variants.raw.vcf.gz"

    code = joint_variant_calling(
        tmp_path / "ref.fa", tmp_path / "missing.txt", out_vcf
    )
    assert code == 2


def test_joint_variant_calling_rejects_empty_bam_list(tmp_path):
    bam_list = tmp_path / "empty.txt"
    bam_list.write_text("")
    out_vcf = tmp_path / "out" / "variants.raw.vcf.gz"

    code = joint_variant_calling(
        tmp_path / "ref.fa", bam_list, out_vcf
    )
    assert code == 2


def test_joint_variant_calling_missing_tool(tmp_path):
    bam_list = tmp_path / "bams.txt"
    bam_list.write_text("sample1.bam\n")
    out_vcf = tmp_path / "out" / "variants.raw.vcf.gz"

    def fake_run(cmd, capture_output=True, text=True):
        raise FileNotFoundError("bcftools")

    code = joint_variant_calling(
        tmp_path / "ref.fa", bam_list, out_vcf, run_fn=fake_run,
    )
    assert code == 127


def test_joint_variant_calling_success(tmp_path):
    bam_list = tmp_path / "bams.txt"
    bam_list.write_text("sample1.bam\nsample2.bam\n")
    out_dir = tmp_path / "out"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_vcf = out_dir / "variants.raw.vcf.gz"
    out_bcf = out_vcf.with_suffix(".bcf")
    out_bcf.write_bytes(b"BCF")

    def fake_run(cmd, capture_output=True, text=True):
        if cmd[1] == "call":
            Path(cmd[cmd.index("-o") + 1]).touch()
        if cmd[1] == "mpileup":
            class Result:
                returncode = 0
                stdout = b"BCF_DATA"
                stderr = ""
            return Result()
        class Result:
            returncode = 0
            stdout = b""
            stderr = ""
        return Result()

    code = joint_variant_calling(
        tmp_path / "ref.fa", bam_list, out_vcf, run_fn=fake_run,
    )
    assert code == 0
    assert out_vcf.is_file()
