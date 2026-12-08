"""Unit tests for synthetic population genotype and phenotype simulator."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd

from scripts.match_samples import match_samples
from scripts.simulate_population import encode_plink_bed, simulate_population


def _decode_plink_bed(bed_bytes: bytes, n_variants: int, n_samples: int) -> np.ndarray:
    assert bed_bytes[:3] == b"\x6c\x1b\x01"
    bytes_per_var = math.ceil(n_samples / 4)
    assert len(bed_bytes) == 3 + n_variants * bytes_per_var
    out = np.empty((n_variants, n_samples), dtype=np.int8)
    code_to_val = {0: 2, 1: -1, 2: 1, 3: 0}
    offset = 3
    for v in range(n_variants):
        chunk = bed_bytes[offset : offset + bytes_per_var]
        offset += bytes_per_var
        for s in range(n_samples):
            code = (chunk[s // 4] >> (2 * (s % 4))) & 0b11
            out[v, s] = code_to_val[code]
    return out


def test_encode_plink_bed_round_trip() -> None:
    geno = np.array(
        [
            [2, 1, 0, -1, 2],
            [0, -1, 1, 2, 0],
        ],
        dtype=np.int8,
    )
    raw = encode_plink_bed(geno)
    decoded = _decode_plink_bed(raw, n_variants=2, n_samples=5)
    np.testing.assert_array_equal(decoded, geno)


def test_simulate_population_outputs_and_determinism(tmp_path: Path) -> None:
    out1 = tmp_path / "run1"
    out2 = tmp_path / "run2"

    def _run(base: Path) -> int:
        return simulate_population(
            out_prefix=base / "sim_pop",
            out_pheno=base / "phenotypes.tsv",
            out_mapping=base / "mapping.tsv",
            out_truth=base / "causal.tsv",
            phenotype_column="stress_growth",
            n_samples=60,
            n_variants=100,
            n_chromosomes=4,
            n_subpopulations=3,
            fst=0.1,
            n_causal=3,
            heritability=0.5,
            missing_rate=0.02,
            cnv_fraction=0.05,
            n_unmapped=4,
            n_missing_pheno=3,
            seed=2026,
        )

    assert _run(out1) == 0
    assert _run(out2) == 0

    for name in ("sim_pop.bed", "sim_pop.bim", "sim_pop.fam", "phenotypes.tsv", "mapping.tsv", "causal.tsv"):
        assert (out1 / name).read_bytes() == (out2 / name).read_bytes()

    bed_bytes = (out1 / "sim_pop.bed").read_bytes()
    decoded = _decode_plink_bed(bed_bytes, n_variants=100, n_samples=60)
    assert set(np.unique(decoded)) <= {-1, 0, 1, 2}

    bim = pd.read_csv(out1 / "sim_pop.bim", sep="\t", header=None, dtype=str)
    assert bim.shape == (100, 6)
    assert bim[1].is_unique
    assert set(bim[0]).issubset({"1", "2", "3", "4"})
    cnv_mask = bim[1].str.startswith("CNV_")
    assert int(cnv_mask.sum()) == 5
    assert set(bim.loc[cnv_mask, 4]) == {"CNVDUP"}
    assert set(bim.loc[cnv_mask, 5]) == {"CNVREF"}

    fam = pd.read_csv(out1 / "sim_pop.fam", sep=r"\s+", header=None, dtype=str)
    assert fam.shape == (60, 6)
    assert fam[1].iloc[0] == "SIMPOP_0001"
    assert fam[1].is_unique

    pheno = pd.read_csv(out1 / "phenotypes.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert list(pheno.columns) == ["phenotype_id", "stress_growth"]
    assert len(pheno) == 60
    assert int((pheno["stress_growth"] == "NA").sum()) == 3

    mapping = pd.read_csv(out1 / "mapping.tsv", sep="\t", dtype=str)
    assert len(mapping) == 56
    assert mapping["published_id"].is_unique
    assert mapping["canonical_id"].is_unique
    assert mapping["phenotype_id"].is_unique

    causal = pd.read_csv(out1 / "causal.tsv", sep="\t", dtype=str)
    assert list(causal.columns) == ["variant_id", "chrom", "pos", "a1", "a2", "beta"]
    assert len(causal) == 3
    assert set(causal["variant_id"]).issubset(set(bim.loc[~cnv_mask, 1]))


def test_simulate_population_aligns_manifest_vcf_ids_with_phenotypes(tmp_path: Path) -> None:
    manifest = tmp_path / "samples_simulation.tsv"
    pd.DataFrame(
        [
            ["SIM_001", "SIMRUN001", "2"],
            ["SIM_002", "SIMRUN002", "2"],
            ["SIM_003", "SIMRUN003", "1"],
            ["SIM_004", "SIMRUN004", "2"],
        ],
        columns=["sample_id", "run_accession", "ploidy"],
    ).to_csv(manifest, sep="\t", index=False)

    out_dir = tmp_path / "pop"
    code = simulate_population(
        out_prefix=out_dir / "sim_pop",
        out_pheno=out_dir / "phenotypes.tsv",
        out_mapping=out_dir / "mapping.tsv",
        out_truth=out_dir / "causal.tsv",
        phenotype_column="stress_growth",
        manifest=manifest,
        n_samples=40,
        n_variants=80,
        n_chromosomes=4,
        n_subpopulations=3,
        fst=0.1,
        n_causal=3,
        heritability=0.5,
        missing_rate=0.01,
        cnv_fraction=0.05,
        n_unmapped=3,
        n_missing_pheno=3,
        seed=2026,
    )
    assert code == 0

    fam = pd.read_csv(out_dir / "sim_pop.fam", sep=r"\s+", header=None, dtype=str)
    assert list(fam[1].iloc[:4]) == ["SIM_001", "SIM_002", "SIM_003", "SIM_004"]

    mapping = pd.read_csv(out_dir / "mapping.tsv", sep="\t", dtype=str)
    assert len(mapping) == 37
    sub_map = mapping.set_index("canonical_id")
    for sid, run_acc, ploidy in [
        ("SIM_001", "SIMRUN001", "2"),
        ("SIM_002", "SIMRUN002", "2"),
        ("SIM_003", "SIMRUN003", "1"),
        ("SIM_004", "SIMRUN004", "2"),
    ]:
        assert sid in sub_map.index
        assert sub_map.loc[sid, "published_id"] == sid
        assert sub_map.loc[sid, "phenotype_id"] == f"PH_{sid}"
        assert sub_map.loc[sid, "run_accession"] == run_acc
        assert sub_map.loc[sid, "ploidy"] == ploidy

    pheno = pd.read_csv(out_dir / "phenotypes.tsv", sep="\t", dtype=str, keep_default_na=False)
    pheno_map = pheno.set_index("phenotype_id")
    for sid in ["SIM_001", "SIM_002", "SIM_003", "SIM_004"]:
        val = pheno_map.loc[f"PH_{sid}", "stress_growth"]
        assert val != "NA"
        float(val)

    # Verify strict 1:1 matching directly from VCF-style sample IDs against phenotypes & mapping
    vcf_samples = tmp_path / "vcf_samples.fam"
    vcf_samples.write_text(
        "\n".join(f"{sid} {sid} 0 0 0 -9" for sid in ["SIM_001", "SIM_002", "SIM_003", "SIM_004"]) + "\n",
        encoding="utf-8",
    )
    pcs = tmp_path / "pcs.eigenvec"
    pcs.write_text(
        "#FID\tIID\tPC1\tPC2\tPC3\n"
        + "\n".join(f"{sid}\t{sid}\t0.1\t0.2\t0.3" for sid in ["SIM_001", "SIM_002", "SIM_003", "SIM_004"])
        + "\n",
        encoding="utf-8",
    )
    match_dir = tmp_path / "match"
    m_code = match_samples(
        out_dir / "mapping.tsv",
        vcf_samples,
        out_dir / "phenotypes.tsv",
        pcs,
        "stress_growth",
        match_dir / "matched.tsv",
        match_dir / "excluded.tsv",
        match_dir / "pheno.plink.tsv",
        match_dir / "cov.plink.tsv",
        match_dir / "report.tsv",
    )
    assert m_code == 0
    matched_df = pd.read_csv(match_dir / "matched.tsv", sep="\t", dtype=str)
    excluded_df = pd.read_csv(match_dir / "excluded.tsv", sep="\t", dtype=str)
    assert len(matched_df) == 4 and len(excluded_df) == 0
