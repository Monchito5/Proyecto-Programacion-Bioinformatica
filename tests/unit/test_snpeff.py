"""Unit tests for run_snpeff."""

from __future__ import annotations

import gzip
from pathlib import Path

from scripts.run_snpeff import ANN_COLUMNS, annotate_variants, extraer_ann


def test_annotate_variants_rejects_missing_input(tmp_path: Path) -> None:
    missing = tmp_path / "nope.vcf.gz"
    out_vcf = tmp_path / "out" / "variants.annotated.vcf.gz"

    def fake_run(cmd, capture_output=True, text=True):
        return type("Res", (), {"returncode": 1, "stdout": "", "stderr": "snpEff error"})()

    code = annotate_variants(
        missing, "s288c", out_vcf, tmp_path / "out" / "ann.tsv", run_fn=fake_run
    )
    assert code != 0


def test_annotate_variants_missing_tool(tmp_path: Path) -> None:
    input_vcf = tmp_path / "input.vcf.gz"
    input_vcf.write_bytes(b"vcf")
    out_vcf = tmp_path / "out" / "variants.annotated.vcf.gz"

    def fake_run(cmd, capture_output=True, text=True):
        raise FileNotFoundError("snpEff")

    code = annotate_variants(
        input_vcf, "s288c", out_vcf, tmp_path / "out" / "ann.tsv", run_fn=fake_run
    )
    assert code == 127


def test_annotate_variants_single_run_bgzip_tabix_and_multi_ann(tmp_path: Path) -> None:
    input_vcf = tmp_path / "input.vcf.gz"
    input_vcf.write_bytes(b"##fileformat=VCFv4.2\n")
    out_dir = tmp_path / "out"
    out_vcf = out_dir / "variants.annotated.vcf.gz"
    out_ann = out_dir / "variant_annotations.tsv"
    cfg = tmp_path / "snpEff.config"
    cfg.write_text("sim_genome.genome : Synthetic\n", encoding="utf-8")

    ann_vcf_content = (
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chrI\t100\t.\tA\tG\t.\t.\t"
        "ANN=G|missense_variant|MODERATE|G1|gene1|transcript|mrna1|protein_coding|1/1|c.10A>G|p.Lys4Glu|10/90|10/90|4/30||\n"
        "chrI\t200\t.\tC\tT\t.\t.\t"
        "ANN=T|synonymous_variant|LOW|G1|gene1|transcript|mrna1|protein_coding|1/1|c.20C>T|p.Ala7Ala|20/90|20/90|7/30||,"
        "T|upstream_gene_variant|MODIFIER|G2|gene2|transcript|mrna2|protein_coding||c.-50C>T|||||50|\n"
    )
    cmds: list[list[str]] = []

    def fake_run(cmd, capture_output=True, text=True):
        cmds.append(cmd)
        if cmd[0] == "snpEff":
            return type("Res", (), {"returncode": 0, "stdout": ann_vcf_content, "stderr": ""})()
        if cmd[0] == "bgzip":
            src_vcf = Path(cmd[-1])
            with gzip.open(out_vcf, "wt", encoding="utf-8") as gz:
                gz.write(src_vcf.read_text(encoding="utf-8"))
            return type("Res", (), {"returncode": 0, "stdout": b"", "stderr": b""})()
        if cmd[0] == "tabix":
            Path(str(out_vcf) + ".tbi").write_bytes(b"TBI")
            return type("Res", (), {"returncode": 0, "stdout": "", "stderr": ""})()
        return type("Res", (), {"returncode": 0, "stdout": "", "stderr": ""})()

    code = annotate_variants(
        input_vcf,
        "sim_genome",
        out_vcf,
        out_ann,
        config_path=cfg,
        data_dir=tmp_path / "data",
        run_fn=fake_run,
    )
    assert code == 0
    assert [c[0] for c in cmds] == ["snpEff", "bgzip", "tabix"]
    assert "-Xmx512m" in cmds[0]
    assert "-c" in cmds[0] and str(cfg) in cmds[0]
    assert out_vcf.is_file()
    assert Path(str(out_vcf) + ".tbi").is_file()

    lines = out_ann.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "\t".join(ANN_COLUMNS)
    assert len(lines) == 4
    assert "missense_variant\tMODERATE" in lines[1]
    assert "synonymous_variant\tLOW" in lines[2]
    assert "upstream_gene_variant\tMODIFIER" in lines[3]


def test_extraer_ann_handles_plain_and_multi_entries(tmp_path: Path) -> None:
    vcf = tmp_path / "ann.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chrI\t100\t.\tA\tG\t.\t.\tANN=G|missense_variant|MODERATE|GENE1|gene1|transcript|mrna1|protein_coding|1/1|c.1A>G|p.Met1Val|||||\n",
        encoding="utf-8",
    )
    out_ann = tmp_path / "ann.tsv"
    extraer_ann(vcf, out_ann)
    lines = out_ann.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "\t".join(ANN_COLUMNS)
    assert lines[1].startswith("chrI:100:A:G\tchrI\t100\tA\tG\tGENE1\tgene1\tmissense_variant\tMODERATE")
