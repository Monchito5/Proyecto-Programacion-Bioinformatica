"""Unit tests for plot_results and Module 15 reporting."""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd

from scripts.plot_results import (
    _extract_bed_variant_dosage,
    evaluate_branch_a_recovery,
    evaluate_branch_b_recovery,
    generate_report,
    plot_annotation,
    plot_filtering,
    plot_genotype_phenotype,
    plot_manhattan,
    plot_pca,
    plot_qq,
)
from scripts.simulate_population import encode_plink_bed


def test_plot_filtering_multi_stage(tmp_path: Path) -> None:
    stats = tmp_path / "stats.tsv"
    pd.DataFrame(
        [
            ["variants_before", 300],
            ["variants_normalized", 295],
            ["variants_site_filtered", 280],
            ["variants_after", 260],
        ],
        columns=["metric", "value"],
    ).to_csv(stats, sep="\t", index=False)
    out_dir = tmp_path / "figs"
    plot_filtering(stats, out_dir)
    out = out_dir / "fig1_variantes_filtrado.png"
    assert out.is_file() and out.stat().st_size > 0


def test_plot_annotation_13col(tmp_path: Path) -> None:
    ann = tmp_path / "ann.tsv"
    pd.DataFrame(
        [
            ["chrI:100:A:G", "chrI", "100", "A", "G", "G1", "g1", "missense_variant", "MODERATE", "m1", "protein_coding", "c.1A>G", "p.Met1Val"],
            ["chrI:200:C:T", "chrI", "200", "C", "T", "G2", "g2", "synonymous_variant", "LOW", "m2", "protein_coding", "c.2C>T", "p.Ala1Ala"],
        ],
        columns=[
            "variant_id", "chromosome", "position", "ref", "alt", "gene",
            "gene_id", "consequence", "impact", "feature_id",
            "transcript_biotype", "hgvs_c", "hgvs_p",
        ],
    ).to_csv(ann, sep="\t", index=False)
    out_dir = tmp_path / "figs"
    plot_annotation(ann, out_dir)
    out = out_dir / "fig2_consecuencias_funcionales.png"
    assert out.is_file() and out.stat().st_size > 0


def test_plot_pca_with_eigenval(tmp_path: Path) -> None:
    eig = tmp_path / "eigenvec"
    eig.write_text("#FID\tIID\tPC1\tPC2\nF1\tS1\t0.1\t0.2\nF2\tS2\t-0.1\t0.3\n", encoding="utf-8")
    eval_path = tmp_path / "eigenval"
    eval_path.write_text("5.0\n3.0\n2.0\n", encoding="utf-8")
    out_dir = tmp_path / "figs"
    plot_pca(eig, out_dir, eigenval_path=eval_path)
    out = out_dir / "fig3_pca.png"
    assert out.is_file() and out.stat().st_size > 0


def test_plot_manhattan_and_qq(tmp_path: Path) -> None:
    gwas = tmp_path / "gwas.stress_growth.glm.linear"
    rows = []
    for i, chrom in enumerate(["1", "2", "3", "4"]):
        rows.append([chrom, 1000 + i * 500, f"SNP{i+1}", "A", "G", "G", "ADD", "100", "0.5", "0.1", str(10 ** (-6 - i))])
    rows.append(["1", 500, "COV1", "A", "G", "G", "PC1", "100", "0.1", "0.1", "0.4"])
    pd.DataFrame(
        rows,
        columns=["#CHROM", "POS", "ID", "REF", "ALT", "A1", "TEST", "OBS_CT", "BETA", "SE", "P"],
    ).to_csv(gwas, sep="\t", index=False)
    out_dir = tmp_path / "figs"
    plot_manhattan(gwas, out_dir, alpha=0.05)
    plot_qq(gwas, out_dir)
    assert (out_dir / "fig4_manhattan.png").is_file()
    assert (out_dir / "fig5_qq.png").is_file()


def test_plot_genotype_phenotype_from_bed(tmp_path: Path) -> None:
    prefix = tmp_path / "genotypes.qc"
    geno = np.array([[2, 1, 0, 2], [0, 1, 2, 0]], dtype=np.int8)
    Path(f"{prefix}.bed").write_bytes(encode_plink_bed(geno))
    Path(f"{prefix}.bim").write_text(
        "1\tSNP_TOP\t0\t100\tA\tG\n1\tSNP_2\t0\t200\tC\tT\n", encoding="utf-8"
    )
    Path(f"{prefix}.fam").write_text(
        "F1 S1 0 0 0 -9\nF2 S2 0 0 0 -9\nF3 S3 0 0 0 -9\nF4 S4 0 0 0 -9\n", encoding="utf-8"
    )
    assert _extract_bed_variant_dosage(prefix, "SNP_TOP") == {"S1": 2, "S2": 1, "S3": 0, "S4": 2}
    gwas = tmp_path / "gwas.stress_growth.glm.linear"
    pd.DataFrame(
        [
            ["1", "100", "SNP_TOP", "A", "G", "A", "ADD", "4", "0.8", "0.1", "1e-7"],
            ["1", "200", "SNP_2", "C", "T", "C", "ADD", "4", "0.1", "0.2", "0.5"],
        ],
        columns=["#CHROM", "POS", "ID", "REF", "ALT", "A1", "TEST", "OBS_CT", "BETA", "SE", "P"],
    ).to_csv(gwas, sep="\t", index=False)
    matched = tmp_path / "matched.tsv"
    pd.DataFrame(
        [
            ["F1", "S1", "CAN1", "PH1", "1.9"],
            ["F2", "S2", "CAN2", "PH2", "1.1"],
            ["F3", "S3", "CAN3", "PH3", "0.2"],
            ["F4", "S4", "CAN4", "PH4", "2.0"],
        ],
        columns=["FID", "published_id", "canonical_id", "phenotype_id", "stress_growth"],
    ).to_csv(matched, sep="\t", index=False)
    out_dir = tmp_path / "figs"
    plot_genotype_phenotype(matched, "stress_growth", out_dir, gwas_path=gwas, bfile_prefix=prefix)
    assert (out_dir / "fig6_genotipo_fenotipo.png").is_file()


def test_truth_recovery_and_simulation_report(tmp_path: Path) -> None:
    vcf = tmp_path / "variants.filtered.vcf.gz"
    with gzip.open(vcf, "wt", encoding="utf-8") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        fh.write("chrI\t100\t.\tA\tG\t60\tPASS\t.\n")
        fh.write("chrI\t300\t.\tC\tT\t60\tPASS\t.\n")
    truth_a = tmp_path / "branch_a_variants.tsv"
    pd.DataFrame(
        [
            ["chrI", "100", "A", "G", "0/1", "0/0"],
            ["chrI", "200", "G", "A", "0/0", "1/1"],
            ["chrI", "400", "T", "C", "0/0", "0/0"],
        ],
        columns=["chrom", "pos", "ref", "alt", "SIM_001", "SIM_002"],
    ).to_csv(truth_a, sep="\t", index=False)
    rec_a = evaluate_branch_a_recovery(vcf, truth_a)
    assert rec_a["truth_polymorphic_sites"] == 2
    assert rec_a["called_sites"] == 2
    assert rec_a["true_positives"] == 1
    assert rec_a["precision"] == 0.5
    assert rec_a["recall"] == 0.5

    gwas = tmp_path / "gwas.stress_growth.glm.linear"
    pd.DataFrame(
        [
            ["1", "100", "SNP_CAUSAL", "A", "G", "A", "ADD", "100", "0.9", "0.1", "1e-10"],
            ["1", "200", "SNP_NULL", "C", "T", "C", "ADD", "100", "0.1", "0.2", "0.5"],
        ],
        columns=["#CHROM", "POS", "ID", "REF", "ALT", "A1", "TEST", "OBS_CT", "BETA", "SE", "P"],
    ).to_csv(gwas, sep="\t", index=False)
    truth_b = tmp_path / "causal.tsv"
    pd.DataFrame(
        [["SNP_CAUSAL", "1", "100", "A", "G", "1.0"]],
        columns=["variant_id", "chrom", "pos", "a1", "a2", "beta"],
    ).to_csv(truth_b, sep="\t", index=False)
    rec_b = evaluate_branch_b_recovery(gwas, truth_b, threshold=0.025)
    assert len(rec_b) == 1
    assert int(rec_b.iloc[0]["rank"]) == 1
    assert bool(rec_b.iloc[0]["significant"]) is True

    stats = tmp_path / "stats.tsv"
    pd.DataFrame([["variants_before", 2], ["variants_after", 2]], columns=["metric", "value"]).to_csv(
        stats, sep="\t", index=False
    )
    summary = tmp_path / "gwas_summary.tsv"
    pd.DataFrame(
        [["stress_growth", 2, 0.05, "2.500000e-02", "1.000000e-10", 1, 100, "PC1,PC2,PC3"]],
        columns=["phenotype", "n_valid_tests", "alpha", "bonferroni_threshold", "min_p", "n_significant", "max_obs_ct", "covariates"],
    ).to_csv(summary, sep="\t", index=False)
    report = tmp_path / "final_summary.md"
    generate_report(
        out_dir=tmp_path,
        out_report=report,
        phenotype_column="stress_growth",
        mode="simulation",
        gwas_summary_path=summary,
        filtering_stats_path=stats,
        branch_a_recovery=rec_a,
        branch_b_recovery=rec_b,
    )
    txt = report.read_text(encoding="utf-8")
    assert "SIMULATION" in txt and "NOT biological evidence" in txt
    assert "2.500000e-02" in txt
    assert "SNP_CAUSAL" in txt
