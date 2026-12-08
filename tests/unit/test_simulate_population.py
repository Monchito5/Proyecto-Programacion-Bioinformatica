"""Unit tests for synthetic population genotype and phenotype simulator."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd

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
