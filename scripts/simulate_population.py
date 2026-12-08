#!/usr/bin/env python3
"""Deterministic synthetic PLINK1 population, phenotype, mapping, and truth generator."""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SNP_ALLELE_PAIRS = (("A", "G"), ("C", "T"), ("G", "A"), ("T", "C"))


def encode_plink_bed(geno: np.ndarray) -> bytes:
    """Encode a (n_variants, n_samples) genotype matrix into PLINK1 SNP-major .bed bytes.

    Encoding per 2-bit slot (lowest-order bits = first sample in byte):
      2 (hom A1) -> 0b00 (0)
     -1 (missing)-> 0b01 (1)
      1 (het)    -> 0b10 (2)
      0 (hom A2) -> 0b11 (3)
    """
    n_variants, n_samples = geno.shape
    codes = np.full(geno.shape, 1, dtype=np.uint8)
    codes[geno == 2] = 0
    codes[geno == 1] = 2
    codes[geno == 0] = 3

    pad = (-n_samples) % 4
    if pad:
        codes = np.pad(codes, ((0, 0), (0, pad)), constant_values=0)
    reshaped = codes.reshape(n_variants, -1, 4)
    packed = (
        reshaped[:, :, 0]
        | (reshaped[:, :, 1] << 2)
        | (reshaped[:, :, 2] << 4)
        | (reshaped[:, :, 3] << 6)
    ).astype(np.uint8)
    return b"\x6c\x1b\x01" + packed.tobytes()


def _simulate_balding_nichols_genotypes(
    rng: np.random.Generator,
    n_variants: int,
    n_samples: int,
    n_subpopulations: int,
    fst: float,
    missing_rate: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Generate diploid genotypes (0/1/2/-1) under Balding-Nichols model."""
    subpop = rng.permutation(np.arange(n_samples) % max(1, n_subpopulations))
    p_anc = rng.uniform(0.15, 0.50, size=n_variants)
    geno = np.zeros((n_variants, n_samples), dtype=np.int8)

    if fst <= 0.0 or n_subpopulations <= 1:
        for k in range(max(1, n_subpopulations)):
            idx = np.flatnonzero(subpop == k)
            geno[:, idx] = rng.binomial(2, p_anc[:, None], size=(n_variants, len(idx)))
    else:
        scale = (1.0 - fst) / fst
        alpha = np.maximum(p_anc * scale, 1e-3)
        beta = np.maximum((1.0 - p_anc) * scale, 1e-3)
        for k in range(n_subpopulations):
            idx = np.flatnonzero(subpop == k)
            if len(idx) == 0:
                continue
            p_k = np.clip(rng.beta(alpha, beta), 0.05, 0.95)
            geno[:, idx] = rng.binomial(2, p_k[:, None], size=(n_variants, len(idx)))

    if missing_rate > 0.0:
        miss_mask = rng.random(geno.shape) < missing_rate
        geno[miss_mask] = -1
    return geno, subpop


def _build_bim_table(
    rng: np.random.Generator,
    n_variants: int,
    n_chromosomes: int,
    cnv_fraction: float,
) -> tuple[pd.DataFrame, np.ndarray]:
    """Create sorted .bim variant table with SNP and CNV markers."""
    n_cnv = max(1, int(round(n_variants * cnv_fraction))) if cnv_fraction > 0 else 0
    n_cnv = min(n_cnv, n_variants)
    cnv_flags = np.zeros(n_variants, dtype=bool)
    if n_cnv > 0:
        cnv_idx = rng.choice(n_variants, size=n_cnv, replace=False)
        cnv_flags[cnv_idx] = True

    chroms = np.array([(i % n_chromosomes) + 1 for i in range(n_variants)], dtype=int)
    chroms.sort()
    positions = np.zeros(n_variants, dtype=int)
    for c in range(1, n_chromosomes + 1):
        mask = chroms == c
        cnt = int(mask.sum())
        positions[mask] = np.linspace(100, 49900, num=cnt, dtype=int)

    ids: list[str] = []
    a1_list: list[str] = []
    a2_list: list[str] = []
    snp_counter, cnv_counter = 0, 0
    for is_cnv in cnv_flags:
        if is_cnv:
            cnv_counter += 1
            ids.append(f"CNV_{cnv_counter:04d}")
            a1_list.append("CNVDUP")
            a2_list.append("CNVREF")
        else:
            snp_counter += 1
            ids.append(f"SIMSNP_{snp_counter:05d}")
            a1, a2 = SNP_ALLELE_PAIRS[int(rng.integers(0, len(SNP_ALLELE_PAIRS)))]
            a1_list.append(a1)
            a2_list.append(a2)

    bim_df = pd.DataFrame(
        {
            "chrom": chroms.astype(str),
            "variant_id": ids,
            "cm": "0",
            "pos": positions.astype(str),
            "a1": a1_list,
            "a2": a2_list,
        }
    )
    return bim_df, cnv_flags


def _simulate_phenotype_and_truth(
    rng: np.random.Generator,
    geno: np.ndarray,
    subpop: np.ndarray,
    bim_df: pd.DataFrame,
    cnv_flags: np.ndarray,
    n_causal: int,
    heritability: float,
    n_subpopulations: int,
) -> tuple[np.ndarray, pd.DataFrame]:
    """Select causal SNPs and simulate quantitative phenotype with heritability h2."""
    valid_snps = np.flatnonzero(~cnv_flags)
    mafs = []
    for idx in valid_snps:
        vals = geno[idx, geno[idx] >= 0]
        af = float(vals.mean() / 2.0) if len(vals) > 0 else 0.0
        mafs.append(min(af, 1.0 - af))
    eligible = [idx for idx, maf in zip(valid_snps, mafs) if maf >= 0.15]
    if len(eligible) < n_causal:
        eligible = list(valid_snps)

    causal_idx = np.sort(rng.choice(eligible, size=n_causal, replace=False))
    betas = np.array(
        [1.0 * (1 if i % 2 == 0 else -1) + 0.1 * i for i in range(n_causal)],
        dtype=float,
    )

    g_mat = geno[causal_idx].astype(float).T
    for j in range(n_causal):
        col = g_mat[:, j]
        miss = col < 0
        if miss.any():
            col[miss] = float(col[~miss].mean()) if (~miss).any() else 0.0
    g_signal = g_mat @ betas

    var_g = float(np.var(g_signal))
    var_env_total = var_g * (1.0 - heritability) / max(heritability, 1e-6)
    if n_subpopulations > 1 and var_env_total > 0:
        shift_raw = np.linspace(-1.0, 1.0, n_subpopulations)[subpop]
        shift_std = float(np.std(shift_raw))
        shift = (
            shift_raw * math.sqrt(0.2 * var_env_total) / shift_std
            if shift_std > 0
            else np.zeros_like(shift_raw)
        )
        noise_sd = math.sqrt(0.8 * var_env_total)
    else:
        shift = np.zeros(geno.shape[1], dtype=float)
        noise_sd = math.sqrt(max(var_env_total, 1e-6))

    y = g_signal + shift + rng.normal(0.0, noise_sd, size=geno.shape[1])
    truth_rows = []
    for idx, beta_val in zip(causal_idx, betas):
        row = bim_df.iloc[int(idx)]
        truth_rows.append(
            {
                "variant_id": row["variant_id"],
                "chrom": row["chrom"],
                "pos": row["pos"],
                "a1": row["a1"],
                "a2": row["a2"],
                "beta": f"{beta_val:.4f}",
            }
        )
    return y, pd.DataFrame(truth_rows)


def _load_manifest_entries(manifest: Path | None, n_samples: int) -> list[dict[str, str]]:
    """Load optional Branch A manifest entries to anchor VCF-compatible sample IDs."""
    if manifest is None:
        return []
    if not manifest.is_file():
        raise FileNotFoundError(f"Manifest not found: {manifest}")
    df = pd.read_csv(manifest, sep="\t", dtype=str).fillna("")
    if "sample_id" not in df.columns:
        raise ValueError(f"Manifest {manifest} missing required 'sample_id' column")
    entries: list[dict[str, str]] = []
    for i, row in enumerate(df.itertuples(index=False)):
        sid = str(row.sample_id).strip()
        run_acc = str(getattr(row, "run_accession", "")).strip() or f"ERR_SIM_{i + 1:04d}"
        ploidy = str(getattr(row, "ploidy", "")).strip() or "2"
        entries.append({"sample_id": sid, "run_accession": run_acc, "ploidy": ploidy})
    if len(entries) > n_samples:
        raise ValueError(f"Manifest sample count ({len(entries)}) exceeds n_samples ({n_samples})")
    return entries


def simulate_population(
    out_prefix: Path,
    out_pheno: Path,
    out_mapping: Path,
    out_truth: Path,
    phenotype_column: str = "stress_growth",
    manifest: Path | None = None,
    n_samples: int = 300,
    n_variants: int = 3000,
    n_chromosomes: int = 4,
    n_subpopulations: int = 3,
    fst: float = 0.1,
    n_causal: int = 3,
    heritability: float = 0.5,
    missing_rate: float = 0.01,
    cnv_fraction: float = 0.02,
    n_unmapped: int = 5,
    n_missing_pheno: int = 5,
    seed: int = 20261207,
) -> int:
    """Generate PLINK1 BED/BIM/FAM, phenotypes, sample mapping, and causal truth."""
    if n_samples < 10 or n_variants < 10 or n_causal < 1 or n_causal > n_variants:
        print("ERROR: invalid sample/variant/causal counts", file=sys.stderr)
        return 2

    try:
        manifest_entries = _load_manifest_entries(manifest, n_samples)
    except (FileNotFoundError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    rng = np.random.default_rng(seed)
    geno, subpop = _simulate_balding_nichols_genotypes(
        rng, n_variants, n_samples, n_subpopulations, fst, missing_rate
    )
    bim_df, cnv_flags = _build_bim_table(rng, n_variants, n_chromosomes, cnv_fraction)
    y, truth_df = _simulate_phenotype_and_truth(
        rng, geno, subpop, bim_df, cnv_flags, n_causal, heritability, n_subpopulations
    )

    k = len(manifest_entries)
    sample_ids = [e["sample_id"] for e in manifest_entries] + [
        f"SIMPOP_{i + 1:04d}" for i in range(k, n_samples)
    ]
    fam_lines = [f"{sid} {sid} 0 0 0 -9" for sid in sample_ids]

    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    out_prefix.with_suffix(".bed").write_bytes(encode_plink_bed(geno))
    bim_df.to_csv(out_prefix.with_suffix(".bim"), sep="\t", header=False, index=False)
    out_prefix.with_suffix(".fam").write_text("\n".join(fam_lines) + "\n", encoding="utf-8")

    eligible_pool = rng.permutation(np.arange(k, n_samples))
    n_unmapped_eff = min(n_unmapped, len(eligible_pool))
    unmapped_idx = set(eligible_pool[:n_unmapped_eff].tolist())
    mapped_pool = [int(i) for i in eligible_pool[n_unmapped_eff:]]
    missing_pheno_idx = set(mapped_pool[: min(n_missing_pheno, len(mapped_pool))])

    pheno_rows = []
    mapping_rows = []
    for i, pub_id in enumerate(sample_ids):
        pheno_id = f"PH_{pub_id}"
        val_str = "NA" if i in missing_pheno_idx else f"{y[i]:.6f}"
        pheno_rows.append({"phenotype_id": pheno_id, phenotype_column: val_str})
        if i in unmapped_idx:
            continue
        is_vcf_sample = i < k
        mapping_rows.append(
            {
                "canonical_id": pub_id if is_vcf_sample else f"CAN_{pub_id}",
                "ena_sample_accession": f"SAMEA_SIM_{i + 1:04d}",
                "run_accession": (
                    manifest_entries[i]["run_accession"] if is_vcf_sample else f"ERR_SIM_{i + 1:04d}"
                ),
                "phenotype_id": pheno_id,
                "published_id": pub_id,
                "ploidy": manifest_entries[i]["ploidy"] if is_vcf_sample else "2",
                "ploidy_source": "manifest_simulation" if is_vcf_sample else "simulation",
            }
        )

    out_pheno.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(pheno_rows).to_csv(out_pheno, sep="\t", index=False)

    out_mapping.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(mapping_rows).to_csv(out_mapping, sep="\t", index=False)

    out_truth.parent.mkdir(parents=True, exist_ok=True)
    truth_df.to_csv(out_truth, sep="\t", index=False)
    print(f"OK: simulated population written to {out_prefix}.* ({n_samples} samples, {n_variants} markers)")
    return 0


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-prefix", required=True, type=Path)
    parser.add_argument("--out-pheno", required=True, type=Path)
    parser.add_argument("--out-mapping", required=True, type=Path)
    parser.add_argument("--out-truth", required=True, type=Path)
    parser.add_argument("--phenotype-column", default="stress_growth")
    parser.add_argument("--manifest", type=Path, default=None)
    parser.add_argument("--n-samples", type=int, default=300)
    parser.add_argument("--n-variants", type=int, default=3000)
    parser.add_argument("--n-chromosomes", type=int, default=4)
    parser.add_argument("--n-subpopulations", type=int, default=3)
    parser.add_argument("--fst", type=float, default=0.1)
    parser.add_argument("--n-causal", type=int, default=3)
    parser.add_argument("--heritability", type=float, default=0.5)
    parser.add_argument("--missing-rate", type=float, default=0.01)
    parser.add_argument("--cnv-fraction", type=float, default=0.02)
    parser.add_argument("--n-unmapped", type=int, default=5)
    parser.add_argument("--n-missing-pheno", type=int, default=5)
    parser.add_argument("--seed", type=int, default=20261207)
    return parser


def main() -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args()
    return simulate_population(
        out_prefix=args.out_prefix,
        out_pheno=args.out_pheno,
        out_mapping=args.out_mapping,
        out_truth=args.out_truth,
        phenotype_column=args.phenotype_column,
        manifest=args.manifest,
        n_samples=args.n_samples,
        n_variants=args.n_variants,
        n_chromosomes=args.n_chromosomes,
        n_subpopulations=args.n_subpopulations,
        fst=args.fst,
        n_causal=args.n_causal,
        heritability=args.heritability,
        missing_rate=args.missing_rate,
        cnv_fraction=args.cnv_fraction,
        n_unmapped=args.n_unmapped,
        n_missing_pheno=args.n_missing_pheno,
        seed=args.seed,
    )


if __name__ == "__main__":
    raise SystemExit(main())
