#!/usr/bin/env python3
"""Integra genotipos, fenotipo y PCs por identificadores (matching uno-a-uno)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from scripts.lib.contracts import normalize_id, require_columns, require_unique


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mapping", help="TSV canonical_id, ena_sample_accession, run_accession, phenotype_id, published_id")
    parser.add_argument("genotypes", help="TSV con columna published_id de las muestras genotipadas")
    parser.add_argument("phenotypes", help="TSV con phenotype_id y columna fenotípica cuantitativa")
    parser.add_argument("pcs", help="TSV con IID y columnas PC1..PCK")
    parser.add_argument("phenotype_column", help="Nombre de la columna fenotípica en phenotypes")
    parser.add_argument("out_matched", help="TSV salida: cohorte integrada")
    parser.add_argument("out_excluded", help="TSV salida: muestras excluidas")
    parser.add_argument("out_phenotypes_plink", help="TSV PLINK: FID IID Phenotype")
    parser.add_argument("out_covariates_plink", help="TSV PLINK: FID IID PC1..PCK")
    parser.add_argument("out_report", help="TSV salida: reporte de matching")
    return parser


def load_table(path: Path, required: set[str], name: str) -> pd.DataFrame:
    """Carga un TSV y valida columnas obligatorias y IDs no vacíos."""
    if not path.is_file():
        raise FileNotFoundError(f"No existe {name}: {path}")
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    require_columns(set(df.columns), required)
    for col in required:
        if df[col].str.strip().eq("").any():
            raise ValueError(f"Valores vacíos en columna '{col}' de {name}")
    return df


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
    """Ejecuta el matching y escribe los archivos de salida."""
    out_matched.parent.mkdir(parents=True, exist_ok=True)

    map_df = load_table(
        mapping,
        {"canonical_id", "ena_sample_accession", "run_accession", "phenotype_id", "published_id"},
        "mapping",
    )
    geno_df = load_table(genotypes, {"published_id"}, "genotypes")
    pheno_df = load_table(phenotypes, {"phenotype_id", phenotype_column}, "phenotypes")
    pcs_df = load_table(pcs, {"IID"}, "pcs")

    require_unique(map_df["published_id"], "published_id (mapping)")
    require_unique(map_df["canonical_id"], "canonical_id (mapping)")
    require_unique(pheno_df["phenotype_id"], "phenotype_id (phenotypes)")
    require_unique(pcs_df["IID"], "IID (PCs)")

    # Unión genotipo -> mapping por published_id (one_to_one)
    mapped = geno_df.merge(
        map_df[["published_id", "canonical_id", "phenotype_id"]],
        on="published_id",
        how="inner",
        validate="one_to_one",
    )
    unmapped_genotypes = geno_df[~geno_df["published_id"].isin(map_df["published_id"])].copy()
    unmapped_genotypes["reason"] = "sin_mapping_publicado"

    # Unión con fenotipo por phenotype_id (one_to_one)
    with_pheno = mapped.merge(
        pheno_df[["phenotype_id", phenotype_column]],
        on="phenotype_id",
        how="inner",
        validate="one_to_one",
    )
    no_pheno = mapped[~mapped["phenotype_id"].isin(pheno_df["phenotype_id"])].copy()
    no_pheno["reason"] = "sin_fenotipo"

    # Unión con PCs por IID = canonical_id (one_to_one)
    pcs_df = pcs_df.rename(columns={"IID": "canonical_id"})
    cohort = with_pheno.merge(
        pcs_df,
        on="canonical_id",
        how="inner",
        validate="one_to_one",
    )
    no_pcs = with_pheno[~with_pheno["canonical_id"].isin(pcs_df["canonical_id"])].copy()
    no_pcs["reason"] = "sin_PCs"

    # Excluir fenotipo no numérico o NA
    cohort[phenotype_column] = pd.to_numeric(cohort[phenotype_column], errors="coerce")
    invalid_pheno = cohort[cohort[phenotype_column].isna()].copy()
    invalid_pheno["reason"] = "fenotipo_no_numerico_o_NA"
    cohort = cohort.dropna(subset=[phenotype_column])

    # Archivos excluidos
    excluded = pd.concat(
        [unmapped_genotypes, no_pheno, no_pcs, invalid_pheno], ignore_index=True
    )
    excluded.to_csv(out_excluded, sep="\t", index=False)

    # Archivo integrado de la cohorte
    cohort.to_csv(out_matched, sep="\t", index=False)

    # Fenotipo PLINK: FID IID Phenotype
    plink_pheno = pd.DataFrame({
        "FID": 0,
        "IID": cohort["canonical_id"],
        "Phenotype": cohort[phenotype_column],
    })
    plink_pheno.to_csv(out_phenotypes_plink, sep="\t", index=False)

    # Covariables PLINK: FID IID PC1..PCK
    pc_cols = [c for c in pcs_df.columns if c.startswith("PC")]
    plink_cov = pd.DataFrame({"FID": 0, "IID": cohort["canonical_id"]})
    for c in pc_cols:
        plink_cov[c] = cohort[c]
    plink_cov.to_csv(out_covariates_plink, sep="\t", index=False)

    # Reporte de matching
    report_lines = [
        "metrica\tvalor",
        f"genotipos_entrada\t{len(geno_df)}",
        f"con_mapping\t{len(mapped)}",
        f"sin_mapping\t{len(unmapped_genotypes)}",
        f"con_fenotipo\t{len(with_pheno)}",
        f"sin_fenotipo\t{len(no_pheno)}",
        f"con_PCs\t{len(cohort) + len(no_pcs)}",
        f"sin_PCs\t{len(no_pcs)}",
        f"fenotipo_valido\t{len(cohort)}",
        f"fenotipo_invalido\t{len(invalid_pheno)}",
        f"cohorte_final\t{len(cohort)}",
    ]
    with open(out_report, "w", encoding="utf-8") as fh:
        fh.write("\n".join(report_lines) + "\n")

    print(f"OK: matching completado. Cohorte final: {len(cohort)} muestras")
    return 0


def main() -> int:
    args = build_parser().parse_args()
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


if __name__ == "__main__":
    raise SystemExit(main())
