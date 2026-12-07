"""Pruebas unitarias para run_snpeff."""

from __future__ import annotations

from pathlib import Path

import pytest

from scripts.run_snpeff import annotate_variants, extraer_ann


class FakeResult:
    returncode = 0
    stdout = ""
    stderr = ""


def test_annotate_variants_rejects_missing_input(tmp_path):
    missing = tmp_path / "nope.vcf.gz"
    out_vcf = tmp_path / "out" / "variants.annotated.vcf.gz"

    def fake_run(cmd, capture_output=True, text=True):
        class Result:
            returncode = 1
            stderr = "snpEff error"
        return Result()

    code = annotate_variants(
        missing, "s288c", out_vcf, tmp_path / "out" / "ann.tsv",
        run_fn=fake_run,
    )
    assert code != 0


def test_annotate_variants_missing_tool(tmp_path):
    input_vcf = tmp_path / "input.vcf.gz"
    input_vcf.write_bytes(b"not a vcf")
    out_vcf = tmp_path / "out" / "variants.annotated.vcf.gz"

    def fake_run(cmd, capture_output=True, text=True):
        raise FileNotFoundError("snpEff")

    code = annotate_variants(
        input_vcf, "s288c", out_vcf, tmp_path / "out" / "ann.tsv",
        run_fn=fake_run,
    )
    assert code == 127


def test_annotate_variants_success(tmp_path):
    input_vcf = tmp_path / "input.vcf.gz"
    input_vcf.write_bytes(b"##fileformat=VCFv4.2\n#CHROM\tPOS\n1\t100\n")
    out_dir = tmp_path / "out"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_vcf = out_dir / "variants.annotated.vcf.gz"
    out_ann = out_dir / "variant_annotations.tsv"

    ann_vcf_content = (
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t100\t.\tA\tG\t.\t.\tANN=G|missense_variant|MODERATE|GENE1\n"
        "1\t200\t.\tC\tT\t.\t.\tANN=T|synonymous_variant|LOW|GENE2\n"
    )

    def fake_run(cmd, capture_output=True, text=True):
        if cmd[1] == "ann":
            Path(cmd[-1]).parent.mkdir(parents=True, exist_ok=True)
            class Result:
                returncode = 0
                stdout = ann_vcf_content
                stderr = ""
            return Result()
        class Result:
            returncode = 0
            stdout = ""
            stderr = ""
        return Result()

    import scripts.run_snpeff as sp_module

    monkeypatch = pytest.MonkeyPatch()
    monkeypatch.setattr(sp_module.subprocess, "run", fake_run)

    code = annotate_variants(input_vcf, "s288c", out_vcf, out_ann)
    assert code == 0
    assert out_vcf.is_file()
    assert out_ann.is_file()
    ann = out_ann.read_text(encoding="utf-8")
    assert "missense_variant" in ann
    assert "synonymous_variant" in ann


def test_extraer_ann_formato_correcto(tmp_path):
    vcf = tmp_path / "ann.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t100\t.\tA\tG\t.\t.\tANN=G|missense_variant|MODERATE|GENE1\n"
    )
    out_ann = tmp_path / "ann.tsv"
    extraer_ann(vcf, out_ann)
    content = out_ann.read_text(encoding="utf-8")
    assert content.startswith("CHROM\tPOS\tREF\tALT\tANN_Effect\tANN_Impact\tANN_Gene\n")
    assert "1\t100\tA\tG\tmissense_variant\tMODERATE\tGENE1\n" in content
