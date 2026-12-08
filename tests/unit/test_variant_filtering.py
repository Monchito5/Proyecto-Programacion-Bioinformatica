"""Unit tests for run_variant_filtering."""

from __future__ import annotations

from pathlib import Path

from scripts.run_variant_filtering import filter_variants


def test_filter_variants_rejects_missing_input(tmp_path: Path) -> None:
    missing = tmp_path / "nope.vcf.gz"
    out_vcf = tmp_path / "out" / "variants.filtered.vcf.gz"

    def fake_run(cmd, capture_output=True, text=True):
        return type("Res", (), {"returncode": 1, "stdout": "", "stderr": "bcftools error"})()

    code = filter_variants(
        missing, tmp_path / "ref.fa", out_vcf, tmp_path / "out" / "stats.tsv", run_fn=fake_run
    )
    assert code != 0


def test_filter_variants_missing_tool(tmp_path: Path) -> None:
    input_vcf = tmp_path / "input.vcf.gz"
    input_vcf.write_bytes(b"vcf")
    out_vcf = tmp_path / "out" / "variants.filtered.vcf.gz"

    def fake_run(cmd, capture_output=True, text=True):
        raise FileNotFoundError("bcftools")

    code = filter_variants(
        input_vcf, tmp_path / "ref.fa", out_vcf, tmp_path / "out" / "stats.tsv", run_fn=fake_run
    )
    assert code == 127


def test_filter_variants_set_gt_missingness_order_and_index(tmp_path: Path) -> None:
    input_vcf = tmp_path / "input.vcf.gz"
    input_vcf.write_bytes(b"raw")
    ref = tmp_path / "ref.fa"
    ref.write_bytes(b">chrI\nACGT\n")
    out_dir = tmp_path / "out"
    out_vcf = out_dir / "variants.filtered.vcf.gz"
    out_stats = out_dir / "stats.tsv"

    cmds: list[list[str]] = []

    def fake_run(cmd, capture_output=True, text=True):
        cmds.append(cmd)
        sub = cmd[1]
        if sub == "view" and "-H" in cmd:
            target = cmd[-1]
            if "raw" in target or "input" in target:
                out_txt = "1\t10\n1\t20\n1\t30\n1\t40\n"
            elif ".norm." in target:
                out_txt = "1\t10\n1\t20\n1\t30\n"
            elif ".site." in target:
                out_txt = "1\t10\n1\t20\n"
            else:
                out_txt = "1\t10\n"
            return type("Res", (), {"returncode": 0, "stdout": out_txt, "stderr": ""})()
        if "-o" in cmd:
            Path(cmd[cmd.index("-o") + 1]).write_bytes(b"vcf")
        if sub == "index":
            Path(str(out_vcf) + ".tbi").write_bytes(b"tbi")
        return type("Res", (), {"returncode": 0, "stdout": "", "stderr": ""})()

    code = filter_variants(
        input_vcf, ref, out_vcf, out_stats, min_qual=30, min_dp=5, min_gq=20, max_missing=0.10, run_fn=fake_run
    )
    assert code == 0
    assert out_vcf.is_file()
    assert Path(str(out_vcf) + ".tbi").is_file()

    subcmds = [c[1] for c in cmds]
    assert "norm" in subcmds
    assert "filter" in subcmds
    assert "index" in subcmds
    filter_cmd = next(c for c in cmds if c[1] == "filter")
    assert "--set-GTs" in filter_cmd and "." in filter_cmd
    assert "FMT/DP<5 | FMT/GQ<20" in " ".join(filter_cmd)
    site_cmd = next(c for c in cmds if c[1] == "view" and "-i" in c and "QUAL>=30" in " ".join(c))
    assert "-v" in site_cmd and "snps" in site_cmd
    assert "-m2" in site_cmd and "-M2" in site_cmd
    assert "N_ALLELES" not in " ".join(site_cmd)
    missing_cmd = [c for c in cmds if c[1] == "view" and "-i" in c and "F_MISSING<=0.1" in " ".join(c)]
    assert len(missing_cmd) == 1

    stats_txt = out_stats.read_text(encoding="utf-8")
    assert "variants_before\t4" in stats_txt
    assert "variants_normalized\t3" in stats_txt
    assert "variants_site_filtered\t2" in stats_txt
    assert "variants_after\t1" in stats_txt
