"""Unit tests for run_variant_calling."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from scripts.run_variant_calling import joint_variant_calling


def _write_manifest(path: Path, rows: list[list[str]]) -> None:
    cols = [
        "sample_id",
        "run_accession",
        "fastq_1",
        "fastq_2",
        "library_layout",
        "platform",
        "ploidy",
        "is_euploid",
    ]
    pd.DataFrame(rows, columns=cols).to_csv(path, sep="\t", index=False)


def test_joint_variant_calling_rejects_missing_bam_list(tmp_path: Path) -> None:
    out_vcf = tmp_path / "out" / "variants.raw.vcf.gz"
    code = joint_variant_calling(tmp_path / "ref.fa", tmp_path / "missing.txt", out_vcf)
    assert code == 2


def test_joint_variant_calling_rejects_empty_bam_list(tmp_path: Path) -> None:
    bam_list = tmp_path / "empty.txt"
    bam_list.write_text("", encoding="utf-8")
    out_vcf = tmp_path / "out" / "variants.raw.vcf.gz"
    code = joint_variant_calling(tmp_path / "ref.fa", bam_list, out_vcf)
    assert code == 2


def test_joint_variant_calling_rejects_invalid_manifest_ploidy(tmp_path: Path) -> None:
    bam_list = tmp_path / "bams.txt"
    bam_list.write_text("s1.bam\n", encoding="utf-8")
    manifest = tmp_path / "samples.tsv"
    _write_manifest(manifest, [["SIM_001", "R1", "a", "b", "PAIRED", "ILLUMINA", "3", "false"]])
    code = joint_variant_calling(
        tmp_path / "ref.fa",
        bam_list,
        tmp_path / "out" / "variants.raw.vcf.gz",
        manifest=manifest,
    )
    assert code == 2


def test_joint_variant_calling_missing_tool(tmp_path: Path) -> None:
    bam_list = tmp_path / "bams.txt"
    bam_list.write_text("sample1.bam\n", encoding="utf-8")
    out_vcf = tmp_path / "out" / "variants.raw.vcf.gz"

    def fake_run(cmd, capture_output=True, text=True):
        raise FileNotFoundError("bcftools")

    code = joint_variant_calling(tmp_path / "ref.fa", bam_list, out_vcf, run_fn=fake_run)
    assert code == 127


def test_joint_variant_calling_single_mpileup_ploidy_and_index(tmp_path: Path) -> None:
    bam_list = tmp_path / "bams.txt"
    bam_list.write_text("sample1.bam\nsample2.bam\n", encoding="utf-8")
    manifest = tmp_path / "samples.tsv"
    _write_manifest(
        manifest,
        [
            ["SIM_001", "R1", "a", "b", "PAIRED", "ILLUMINA", "1", "true"],
            ["SIM_002", "R2", "c", "d", "PAIRED", "ILLUMINA", "2", "true"],
        ],
    )
    out_vcf = tmp_path / "out" / "variants.raw.vcf.gz"
    cmds: list[list[str]] = []
    captured_files: dict[str, str] = {}

    def fake_run(cmd, capture_output=True, text=True):
        cmds.append(cmd)
        if cmd[1] == "mpileup":
            assert text is False
            Path(cmd[cmd.index("-o") + 1]).write_bytes(b"BCF")
        elif cmd[1] == "call":
            pf = Path(cmd[cmd.index("--ploidy-file") + 1])
            sf = Path(cmd[cmd.index("--samples-file") + 1])
            captured_files["ploidy"] = pf.read_text(encoding="utf-8")
            captured_files["samples"] = sf.read_text(encoding="utf-8")
            Path(cmd[cmd.index("-o") + 1]).write_bytes(b"VCFGZ")
        elif cmd[1] == "index":
            Path(str(out_vcf) + ".tbi").write_bytes(b"TBI")
        return type("Res", (), {"returncode": 0, "stdout": b"", "stderr": b""})()

    code = joint_variant_calling(
        tmp_path / "ref.fa",
        bam_list,
        out_vcf,
        manifest=manifest,
        run_fn=fake_run,
    )
    assert code == 0
    assert [c[1] for c in cmds] == ["mpileup", "call", "index"]
    assert "FORMAT/AD,FORMAT/DP" in cmds[0]
    assert "-f" in cmds[1] and "GQ" in cmds[1]
    assert "SIM_001\tP1\n" in captured_files["samples"]
    assert "SIM_002\tP2\n" in captured_files["samples"]
    assert "*\t*\t*\tP1\t1" in captured_files["ploidy"]
    assert "*\t*\t*\tP2\t2" in captured_files["ploidy"]
    assert out_vcf.is_file()
    assert Path(str(out_vcf) + ".tbi").is_file()
