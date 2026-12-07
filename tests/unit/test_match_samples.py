"""Pruebas unitarias para match_samples."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from scripts.match_samples import match_samples


def _write_tsv(path: Path, header: list[str], rows: list[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=header).to_csv(path, sep="\t", index=False)


def test_match_samples_one_to_one_not_row_order(tmp_path):
    mapping = tmp_path / "mapping.tsv"
    genotypes = tmp_path / "genotypes.tsv"
    phenotypes = tmp_path / "phenotypes.tsv"
    pcs = tmp_path / "pcs.tsv"
    out_matched = tmp_path / "out" / "matched.tsv"
    out_excluded = tmp_path / "out" / "excluded.tsv"
    out_pheno = tmp_path / "out" / "pheno.plink.tsv"
    out_cov = tmp_path / "out" / "cov.plink.tsv"
    out_report = tmp_path / "out" / "report.tsv"

    _write_tsv(mapping, ["canonical_id", "ena_sample_accession", "run_accession", "phenotype_id", "published_id"],
               [["YEAST_001", "SAMEA1", "ERR1", "PH1", "P2"], ["YEAST_002", "SAMEA2", "ERR2", "PH2", "P1"]])
    _write_tsv(genotypes, ["published_id"], [["P2"], ["P1"]])
    _write_tsv(phenotypes, ["phenotype_id", "stress_growth"], [["PH1", "0.8"], ["PH2", "0.2"]])
    _write_tsv(pcs, ["IID", "PC1"], [["YEAST_001", "0.1"], ["YEAST_002", "0.2"]])

    code = match_samples(
        mapping, genotypes, phenotypes, pcs, "stress_growth",
        out_matched, out_excluded, out_pheno, out_cov, out_report,
    )
    assert code == 0
    matched = pd.read_csv(out_matched, sep="\t", dtype=str)
    values = dict(zip(matched["canonical_id"], matched["stress_growth"]))
    assert values == {"YEAST_001": "0.8", "YEAST_002": "0.2"}


def test_match_samples_rejects_duplicate_mapping_key(tmp_path):
    mapping = tmp_path / "mapping.tsv"
    genotypes = tmp_path / "genotypes.tsv"
    phenotypes = tmp_path / "phenotypes.tsv"
    pcs = tmp_path / "pcs.tsv"
    out_matched = tmp_path / "out" / "matched.tsv"
    out_excluded = tmp_path / "out" / "excluded.tsv"
    out_pheno = tmp_path / "out" / "pheno.plink.tsv"
    out_cov = tmp_path / "out" / "cov.plink.tsv"
    out_report = tmp_path / "out" / "report.tsv"

    _write_tsv(mapping, ["canonical_id", "ena_sample_accession", "run_accession", "phenotype_id", "published_id"],
               [["YEAST_001", "SAMEA1", "ERR1", "PH1", "P1"], ["YEAST_002", "SAMEA2", "ERR2", "PH1", "P1"]])
    _write_tsv(genotypes, ["published_id"], [["P1"]])
    _write_tsv(phenotypes, ["phenotype_id", "stress_growth"], [["PH1", "0.8"]])
    _write_tsv(pcs, ["IID", "PC1"], [["YEAST_001", "0.1"]])

    with pytest.raises(ValueError, match="duplicados"):
        match_samples(
            mapping, genotypes, phenotypes, pcs, "stress_growth",
            out_matched, out_excluded, out_pheno, out_cov, out_report,
        )
