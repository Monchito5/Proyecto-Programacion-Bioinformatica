"""Unit tests for match_samples."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from scripts.match_samples import match_samples


def _write_tsv(path: Path, header: list[str], rows: list[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=header).to_csv(path, sep="\t", index=False)


def test_match_samples_fam_eigenvec_fid_iid_and_exclusions(tmp_path: Path) -> None:
    mapping = tmp_path / "mapping.tsv"
    fam = tmp_path / "genotypes.qc.fam"
    phenotypes = tmp_path / "phenotypes.tsv"
    pcs = tmp_path / "genotypes.qc.pca.eigenvec"
    out_matched = tmp_path / "out" / "matched.tsv"
    out_excluded = tmp_path / "out" / "excluded.tsv"
    out_pheno = tmp_path / "out" / "pheno.plink.tsv"
    out_cov = tmp_path / "out" / "cov.plink.tsv"
    out_report = tmp_path / "out" / "report.tsv"

    _write_tsv(
        mapping,
        ["canonical_id", "ena_sample_accession", "run_accession", "phenotype_id", "published_id"],
        [
            ["CAN_1", "SAMEA1", "ERR1", "PH1", "PUB_2"],
            ["CAN_2", "SAMEA2", "ERR2", "PH2", "PUB_1"],
            ["CAN_3", "SAMEA3", "ERR3", "PH3", "PUB_3"],
        ],
    )
    fam.write_text(
        "FAM2 PUB_2 0 0 0 -9\n"
        "FAM1 PUB_1 0 0 0 -9\n"
        "FAM3 PUB_3 0 0 0 -9\n"
        "FAM4 PUB_UNMAPPED 0 0 0 -9\n",
        encoding="utf-8",
    )
    _write_tsv(
        phenotypes,
        ["phenotype_id", "stress_growth"],
        [["PH1", "0.8"], ["PH2", "0.2"], ["PH3", "NA"]],
    )
    pcs.write_text(
        "#FID\tIID\tPC1\tPC2\n"
        "FAM1\tPUB_1\t0.1\t-0.1\n"
        "FAM2\tPUB_2\t0.2\t0.3\n"
        "FAM3\tPUB_3\t0.0\t0.0\n",
        encoding="utf-8",
    )

    code = match_samples(
        mapping,
        fam,
        phenotypes,
        pcs,
        "stress_growth",
        out_matched,
        out_excluded,
        out_pheno,
        out_cov,
        out_report,
    )
    assert code == 0

    matched = pd.read_csv(out_matched, sep="\t", dtype=str)
    values = dict(zip(matched["published_id"], matched["stress_growth"]))
    assert values == {"PUB_1": "0.2", "PUB_2": "0.8"}

    plink_pheno = pd.read_csv(out_pheno, sep="\t", dtype=str)
    assert list(plink_pheno.columns) == ["#FID", "IID", "stress_growth"]
    fid_map = dict(zip(plink_pheno["IID"], plink_pheno["#FID"]))
    assert fid_map == {"PUB_1": "FAM1", "PUB_2": "FAM2"}

    plink_cov = pd.read_csv(out_cov, sep="\t", dtype=str)
    assert list(plink_cov.columns) == ["#FID", "IID", "PC1", "PC2"]
    assert set(plink_cov["IID"]) == {"PUB_1", "PUB_2"}

    excluded = pd.read_csv(out_excluded, sep="\t", dtype=str)
    reasons = dict(zip(excluded["published_id"], excluded["reason"]))
    assert reasons["PUB_UNMAPPED"] == "unmapped_genotype"
    assert reasons["PUB_3"] == "invalid_or_na_phenotype"


def test_match_samples_rejects_duplicate_mapping_key(tmp_path: Path) -> None:
    mapping = tmp_path / "mapping.tsv"
    fam = tmp_path / "genotypes.qc.fam"
    phenotypes = tmp_path / "phenotypes.tsv"
    pcs = tmp_path / "pcs.eigenvec"

    _write_tsv(
        mapping,
        ["canonical_id", "ena_sample_accession", "run_accession", "phenotype_id", "published_id"],
        [
            ["YEAST_001", "SAMEA1", "ERR1", "PH1", "P1"],
            ["YEAST_002", "SAMEA2", "ERR2", "PH1", "P1"],
        ],
    )
    fam.write_text("0 P1 0 0 0 -9\n", encoding="utf-8")
    _write_tsv(phenotypes, ["phenotype_id", "stress_growth"], [["PH1", "0.8"]])
    pcs.write_text("#FID\tIID\tPC1\n0\tP1\t0.1\n", encoding="utf-8")

    with pytest.raises(ValueError, match="duplicados"):
        match_samples(
            mapping,
            fam,
            phenotypes,
            pcs,
            "stress_growth",
            tmp_path / "out/m.tsv",
            tmp_path / "out/e.tsv",
            tmp_path / "out/p.tsv",
            tmp_path / "out/c.tsv",
            tmp_path / "out/r.tsv",
        )


def test_match_samples_fails_on_empty_cohort(tmp_path: Path) -> None:
    mapping = tmp_path / "mapping.tsv"
    fam = tmp_path / "genotypes.qc.fam"
    phenotypes = tmp_path / "phenotypes.tsv"
    pcs = tmp_path / "pcs.eigenvec"

    _write_tsv(
        mapping,
        ["canonical_id", "ena_sample_accession", "run_accession", "phenotype_id", "published_id"],
        [["CAN_1", "SAMEA1", "ERR1", "PH1", "P1"]],
    )
    fam.write_text("0 P1 0 0 0 -9\n", encoding="utf-8")
    _write_tsv(phenotypes, ["phenotype_id", "stress_growth"], [["PH1", "NA"]])
    pcs.write_text("#FID\tIID\tPC1\n0\tP1\t0.1\n", encoding="utf-8")

    code = match_samples(
        mapping,
        fam,
        phenotypes,
        pcs,
        "stress_growth",
        tmp_path / "out/m.tsv",
        tmp_path / "out/e.tsv",
        tmp_path / "out/p.tsv",
        tmp_path / "out/c.tsv",
        tmp_path / "out/r.tsv",
    )
    assert code != 0
