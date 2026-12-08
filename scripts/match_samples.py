#!/usr/bin/env python3
"""Integrate genotypes (.fam), phenotypes, and PCA covariates via strict 1:1 ID matching."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from scripts.lib.contracts import normalize_id, require_columns, require_unique


def build_parser() -> argparse.ArgumentParser:
    """Build CLI argument parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mapping", help="Sample ID mapping TSV")
    parser.add_argument("genotypes", help="PLINK .fam file (or TSV with published_id)")
    parser.add_argument("phenotypes", help="Phenotypes TSV with phenotype_id and trait column")
    parser.add_argument("pcs", help="PLINK .eigenvec file with FID/IID and PC columns")
    parser.add_argument("phenotype_column", help="Quantitative trait column name")
    parser.add_argument("out_matched", help="Output matched cohort TSV")
    parser.add_argument("out_excluded", help="Output excluded samples TSV")
    parser.add_argument("out_phenotypes_plink", help="Output PLINK phenotype TSV")
    parser.add_argument("out_covariates_plink", help="Output PLINK covariates TSV")
    parser.add_argument("out_report", help="Output matching summary report TSV")
    return parser


def load_table(path: Path, required: set[str], name: str) -> pd.DataFrame:
    """Load a TSV table and verify required columns have no empty values."""
    if not path.is_file():
        raise FileNotFoundError(f"Missing {name}: {path}")
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    require_columns(set(df.columns), required)
    for col in required:
        if df[col].str.strip().eq("").any():
            raise ValueError(f"Empty values in column '{col}' of {name} ({path})")
        df[col] = df[col].map(normalize_id)
    return df


def load_genotypes_fam(path: Path) -> pd.DataFrame:
    """Load PLINK .fam (whitespace, no header) or TSV with published_id."""
    if not path.is_file():
        raise FileNotFoundError(f"Missing genotypes file: {path}")
    if path.suffix == ".fam":
        rows = []
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                stripped = line.strip()
                if not stripped:
                    continue
                parts = stripped.split()
                if len(parts) < 2:
                    raise ValueError(f"Malformed .fam line in {path}: {line!r}")
                rows.append((normalize_id(parts[0]), normalize_id(parts[1])))
        if not rows:
            raise ValueError(f"Empty .fam file: {path}")
        df = pd.DataFrame(rows, columns=["FID", "published_id"])
    else:
        df = load_table(path, {"published_id"}, "genotypes")
        if "FID" not in df.columns:
            df["FID"] = "0"
    require_unique(df["published_id"], "published_id (genotypes)")
    return df[["FID", "published_id"]]


def load_eigenvec(path: Path) -> pd.DataFrame:
    """Load PLINK 2 .eigenvec supporting #FID/FID or #IID headers."""
    if not path.is_file():
        raise FileNotFoundError(f"Missing eigenvec file: {path}")
    df = pd.read_csv(path, sep=r"\s+", dtype=str).fillna("")
    df.columns = [c.lstrip("#") for c in df.columns]
    if "IID" not in df.columns:
        raise ValueError(f"Missing IID column in {path}; found {list(df.columns)}")
    df["IID"] = df["IID"].map(normalize_id)
    require_unique(df["IID"], "IID (PCs)")
    pc_cols = [c for c in df.columns if c.startswith("PC")]
    if not pc_cols:
        raise ValueError(f"No PC* columns found in {path}")
    return df[["IID", *pc_cols]]


def match_samples(
    mapping: Path,
    genotypes: Path,
    phenotypes: Path,
    pcs: Path,
    phenotype_column: str,
    out_matched: Path,
    out_excluded: Path,
    out_phenotypes_plink: Path,
    out_covariates_plink: Path,
    out_report: Path,
) -> int:
    """Execute 1:1 ID matching across genotypes, phenotypes, and PCs."""
    out_matched.parent.mkdir(parents=True, exist_ok=True)
    map_df = load_table(
        mapping,
        {"canonical_id", "ena_sample_accession", "run_accession", "phenotype_id", "published_id"},
        "mapping",
    )
    geno_df = load_genotypes_fam(genotypes)
    if not phenotypes.is_file():
        raise FileNotFoundError(f"Missing phenotypes: {phenotypes}")
    pheno_df = pd.read_csv(phenotypes, sep="\t", dtype=str, keep_default_na=False)
    require_columns(set(pheno_df.columns), {"phenotype_id", phenotype_column})
    pheno_df["phenotype_id"] = pheno_df["phenotype_id"].map(normalize_id)
    pcs_df = load_eigenvec(pcs)

    require_unique(map_df["published_id"], "published_id (mapping)")
    require_unique(map_df["canonical_id"], "canonical_id (mapping)")
    require_unique(map_df["phenotype_id"], "phenotype_id (mapping)")
    require_unique(pheno_df["phenotype_id"], "phenotype_id (phenotypes)")

    mapped = geno_df.merge(
        map_df[["published_id", "canonical_id", "phenotype_id"]],
        on="published_id",
        how="inner",
        validate="one_to_one",
    )
    unmapped = geno_df[~geno_df["published_id"].isin(map_df["published_id"])].copy()
    unmapped["reason"] = "unmapped_genotype"

    with_pheno = mapped.merge(
        pheno_df[["phenotype_id", phenotype_column]],
        on="phenotype_id",
        how="inner",
        validate="one_to_one",
    )
    no_pheno_rec = mapped[~mapped["phenotype_id"].isin(pheno_df["phenotype_id"])].copy()
    no_pheno_rec["reason"] = "missing_phenotype_record"

    pcs_renamed = pcs_df.rename(columns={"IID": "published_id"})
    cohort = with_pheno.merge(
        pcs_renamed,
        on="published_id",
        how="inner",
        validate="one_to_one",
    )
    no_pcs = with_pheno[~with_pheno["published_id"].isin(pcs_renamed["published_id"])].copy()
    no_pcs["reason"] = "missing_pcs"

    cohort[phenotype_column] = pd.to_numeric(cohort[phenotype_column], errors="coerce")
    invalid_pheno = cohort[cohort[phenotype_column].isna()].copy()
    invalid_pheno["reason"] = "invalid_or_na_phenotype"
    cohort = cohort.dropna(subset=[phenotype_column]).copy()

    excluded = pd.concat(
        [unmapped, no_pheno_rec, no_pcs, invalid_pheno], ignore_index=True
    )
    if excluded.empty:
        excluded = pd.DataFrame(columns=["FID", "published_id", "canonical_id", "phenotype_id", "reason"])
    excluded.to_csv(out_excluded, sep="\t", index=False)

    if cohort.empty:
        cohort.to_csv(out_matched, sep="\t", index=False)
        print("ERROR: matched cohort is empty after exclusions", file=sys.stderr)
        return 2

    cohort.to_csv(out_matched, sep="\t", index=False)

    plink_pheno = pd.DataFrame(
        {
            "#FID": cohort["FID"],
            "IID": cohort["published_id"],
            phenotype_column: cohort[phenotype_column],
        }
    )
    plink_pheno.to_csv(out_phenotypes_plink, sep="\t", index=False)

    pc_cols = [c for c in pcs_df.columns if c.startswith("PC")]
    plink_cov = pd.DataFrame(
        {
            "#FID": cohort["FID"],
            "IID": cohort["published_id"],
            **{col: cohort[col] for col in pc_cols},
        }
    )
    plink_cov.to_csv(out_covariates_plink, sep="\t", index=False)

    report = pd.DataFrame(
        [
            {"metric": "genotypes_total", "count": len(geno_df)},
            {"metric": "matched_final", "count": len(cohort)},
            {"metric": "excluded_total", "count": len(excluded)},
            {"metric": "excluded_unmapped_genotype", "count": len(unmapped)},
            {"metric": "excluded_missing_phenotype_record", "count": len(no_pheno_rec)},
            {"metric": "excluded_missing_pcs", "count": len(no_pcs)},
            {"metric": "excluded_invalid_or_na_phenotype", "count": len(invalid_pheno)},
        ]
    )
    report.to_csv(out_report, sep="\t", index=False)
    print(f"OK: matched={len(cohort)} excluded={len(excluded)} (from {len(geno_df)} genotypes)")
    return 0


def main() -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args()
    try:
        return match_samples(
            Path(args.mapping),
            Path(args.genotypes),
            Path(args.phenotypes),
            Path(args.pcs),
            args.phenotype_column,
            Path(args.out_matched),
            Path(args.out_excluded),
            Path(args.out_phenotypes_plink),
            Path(args.out_covariates_plink),
            Path(args.out_report),
        )
    except (FileNotFoundError, ValueError, pd.errors.MergeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
