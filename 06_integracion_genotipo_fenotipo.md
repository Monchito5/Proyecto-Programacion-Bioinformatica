# Documento 6 de 9 — Integración correcta de genotipos y fenotipos

## 1. Objetivo

Crear una cohorte de muestras donde cada matriz genotípica corresponda exactamente al fenotipo medido de la misma cepa. Esta etapa es un control crítico: una unión equivocada puede producir un GWAS que termina sin error computacional y, sin embargo, carece de validez biológica.

## 2. Tres identificadores diferentes

El proyecto integra al menos tres namespaces:

- ID de muestra/run de ENA para lecturas FASTQ.
- ID de cepa/fenotipo en la tabla `phenoMatrix...`.
- IID (y en su caso FID) de la matriz BED/BIM/FAM publicada.

Crear una tabla maestra `config/sample_id_mapping.tsv` con una fila por cepa y columnas `canonical_id`, `ena_sample_accession`, `run_accession`, `phenotype_id`, `published_id`, `ploidy` y `ploidy_source`.

No emparejar por orden de filas, nombres parecidos ni sufijos sin validación documental.

## 3. Normalizar el fenotipo

El archivo original se debe inspeccionar antes de asumir su forma. El proyecto necesita convertirlo a formato largo o una tabla simple con una fila por individuo:

```tsv
phenotype_id	stress_growth
ID_VERIFICADO_1	0.85
ID_VERIFICADO_2	0.42
```

Los IDs anteriores son ejemplos de formato, no IDs reales del estudio. El campo `stress_growth` representa el nombre de fenotipo elegido; reemplazar por el nombre exacto hallado en el archivo.

### 3.1 Si el archivo está en formato ancho

Cuando cada fila es una cepa y cada columna una condición:

```python
import pandas as pd

raw = pd.read_csv(
    "data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz",
    sep="\t", compression="gzip", dtype=str
)
print(raw.shape)
print(raw.columns.tolist())
print(raw.head())
```

Identificar explícitamente la columna que contiene el ID de cepa y el nombre exacto de la condición. Después:

```python
phenotype_name = "NOMBRE_EXACTO_DE_LA_COLUMNA"
id_column = "NOMBRE_EXACTO_DEL_ID"
phen = raw[[id_column, phenotype_name]].copy()
phen.columns = ["phenotype_id", "stress_growth"]
phen.to_csv("data/phenotypes/phenotype_long.tsv", sep="\t", index=False)
```

No usar `NOMBRE_EXACTO...` literalmente; sustituirlo después de inspeccionar encabezados. Si el dataset está transpuesto, transponerlo explícitamente y documentar la operación.

## 4. Exportar IDs genotípicos

Para un VCF:

```bash
printf 'vcf_sample_id\n' > results/matching/vcf_sample_ids.tsv
bcftools query -l results/variants/variants.filtered.vcf.gz \
  >> results/matching/vcf_sample_ids.tsv
```

Para la matriz PLINK publicada, usar `.fam` o `.psam` como fuente real de IDs. Si se conserva `.bed/.bim/.fam`:

```bash
cut -d' ' -f1-2 data/published_variants/1011GWASMatrix.fam \
  > results/matching/published_sample_ids.txt
```

Revisar separadores y encabezado con `head`. No asumir que un archivo `.fam` es tabulado: normalmente tiene seis columnas separadas por espacios en blanco.

## 5. Script de integración

Crear `scripts/match_samples.py`:

```python
#!/usr/bin/env python3
"""Empareja IDs genotípicos, mapping y fenotipo; falla ante ambigüedad."""
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd


def read_ids(path: str, column_name: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str)
    if column_name not in df.columns:
        raise ValueError(f"No existe la columna {column_name!r} en {path}")
    out = df[[column_name]].rename(columns={column_name: "canonical_id"})
    out["canonical_id"] = out["canonical_id"].str.strip()
    if out["canonical_id"].eq("").any() or out["canonical_id"].isna().any():
        raise ValueError("Hay identificadores vacíos")
    if out["canonical_id"].duplicated().any():
        raise ValueError("Los IDs genotípicos no son únicos")
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genotype-ids", required=True, help="TSV con columna vcf_sample_id o canonical_id")
    ap.add_argument("--genotype-id-column", default="vcf_sample_id")
    ap.add_argument("--mapping", required=True)
    ap.add_argument("--mapping-genotype-column", default="published_id",
                     help="Columna de mapping que usa el ID del genotipo de entrada")
    ap.add_argument("--phenotypes", required=True)
    ap.add_argument("--phenotype-column", required=True)
    ap.add_argument("--covariates", required=True,
                     help="Tabla PCA con FID, IID, PC1, PC2, PC3")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    geno = pd.read_csv(args.genotype_ids, sep="\t", dtype=str)
    if args.genotype_id_column not in geno:
        raise ValueError(f"Falta {args.genotype_id_column} en archivo de IDs")
    geno = geno[[args.genotype_id_column]].rename(
        columns={args.genotype_id_column: "genotype_id"}
    )
    geno["genotype_id"] = geno["genotype_id"].str.strip()
    if geno["genotype_id"].duplicated().any() or geno["genotype_id"].isna().any():
        raise ValueError("IDs genotípicos duplicados o vacíos")

    mapping = pd.read_csv(args.mapping, sep="\t", dtype=str)
    required_map = {"canonical_id", "phenotype_id", args.mapping_genotype_column}
    missing = required_map - set(mapping.columns)
    if missing:
        raise ValueError(f"Faltan columnas del mapping: {sorted(missing)}")
    for col in required_map:
        mapping[col] = mapping[col].str.strip()
    for col in ("canonical_id", "phenotype_id", args.mapping_genotype_column):
        if mapping[col].duplicated().any():
            raise ValueError(f"{col} no es único; revisar mapping")

    # El namespace de entrada (p. ej. published_id o canonical_id) se elige explícitamente.
    geno_map = geno.merge(
        mapping, left_on="genotype_id", right_on=args.mapping_genotype_column,
        how="left", validate="one_to_one", indicator=True
    )
    unmapped = geno_map.loc[geno_map["_merge"] != "both"].copy()
    mapped = geno_map.loc[geno_map["_merge"] == "both"].drop(columns="_merge")

    phen = pd.read_csv(args.phenotypes, sep="\t", dtype=str)
    if not {"phenotype_id", args.phenotype_column}.issubset(phen.columns):
        raise ValueError("El fenotipo debe contener phenotype_id y la columna seleccionada")
    phen = phen[["phenotype_id", args.phenotype_column]].copy()
    phen["phenotype_id"] = phen["phenotype_id"].str.strip()
    if phen["phenotype_id"].duplicated().any():
        raise ValueError("phenotype_id duplicado en la matriz fenotípica")
    phen[args.phenotype_column] = pd.to_numeric(phen[args.phenotype_column], errors="coerce")

    joined = mapped.merge(
        phen, on="phenotype_id", how="left", validate="one_to_one", indicator=True
    )
    excluded = joined.loc[
        (joined["_merge"] != "both") | joined[args.phenotype_column].isna()
    ].copy()
    matched = joined.loc[
        (joined["_merge"] == "both") & joined[args.phenotype_column].notna()
    ].copy()

    if matched.empty:
        raise ValueError("La intersección de genotipos y fenotipos está vacía")
    cov = pd.read_csv(args.covariates, sep=r"\s+", dtype=str)
    cov.columns = [c.lstrip("#") for c in cov.columns]
    if not {"FID", "IID", "PC1", "PC2", "PC3"}.issubset(cov.columns):
        raise ValueError("Covariables deben incluir FID, IID, PC1, PC2 y PC3")
    cov["IID"] = cov["IID"].str.strip()
    if cov["IID"].duplicated().any():
        raise ValueError("IID duplicado en covariables PCA")

    matched["IID"] = matched["genotype_id"]
    matched = matched.merge(
        cov[["FID", "IID", "PC1", "PC2", "PC3"]],
        on="IID", how="left", validate="one_to_one", indicator="_pca_merge"
    )
    no_pca = matched.loc[matched["_pca_merge"] != "both"].copy()
    matched = matched.loc[matched["_pca_merge"] == "both"].drop(columns="_pca_merge")
    if matched.empty:
        raise ValueError("La intersección de genotipo, fenotipo y PCA está vacía")
    matched[["FID", "IID", args.phenotype_column]].to_csv(
        outdir / "phenotypes.plink.tsv", sep="\t", index=False
    )
    matched[["FID", "IID", "PC1", "PC2", "PC3"]].to_csv(
        outdir / "covariates.plink.tsv", sep="\t", index=False
    )
    matched.to_csv(outdir / "matched_samples.tsv", sep="\t", index=False)
    excluded.to_csv(outdir / "excluded_samples.tsv", sep="\t", index=False)
    unmapped.to_csv(outdir / "unmapped_genotypes.tsv", sep="\t", index=False)
    no_pca.to_csv(outdir / "excluded_without_pca.tsv", sep="\t", index=False)

    if matched["IID"].duplicated().any():
        raise ValueError("IID repetido en cohorte final")
    print(f"Genotipos de entrada: {len(geno)}")
    print(f"Cohorte con fenotipo: {len(matched)}")
    print(f"Genotipos sin mapping: {len(unmapped)}")
    print(f"Excluidos por fenotipo ausente: {len(excluded)}")
    print(f"Excluidos por PCA ausente: {len(no_pca)}")


if __name__ == "__main__":
    main()
```

El script permite elegir el namespace que identifica el genotipo mediante `--mapping-genotype-column`. Para la matriz publicada se usa `published_id`; para el VCF de FASTQ se usa `canonical_id`. En ambos casos, `IID` de las covariables PCA debe ser exactamente el mismo identificador que la columna de genotipo de entrada. El nombre de la columna fenotípica de salida se conserva como `stress_growth` (o el nombre real elegido), de modo que `--pheno-name` de PLINK 2 pueda seleccionarla.

### 5.1 Preparar archivo de IDs de entrada

Para `1011GWASMatrix.fam`:

```bash
awk '{print $2}' data/published_variants/1011GWASMatrix.fam \
  | awk 'BEGIN{print "published_id"} {print}' \
  > results/matching/genotype_ids.tsv
```

Luego:

```bash
python scripts/match_samples.py \
  --genotype-ids results/matching/genotype_ids.tsv \
  --genotype-id-column published_id \
  --mapping config/sample_id_mapping.tsv \
  --mapping-genotype-column published_id \
  --phenotypes data/phenotypes/phenotype_long.tsv \
  --phenotype-column stress_growth \
  --covariates results/population/covariates_pca.tsv \
  --outdir results/matching
```

Para la matriz publicada, el archivo de IDs utiliza `published_id`. Para el VCF de la rama FASTQ, usar `--mapping-genotype-column canonical_id` y una tabla de IDs de VCF cuyo encabezado sea `vcf_sample_id`; los IDs de la tabla de covariables deben estar en el mismo namespace. El script realiza matching por `IID` y genera los dos archivos PLINK de fenotipo y covariables con la misma cohorte final.

## 6. Control de cohorte y covariables

La cohorte GWAS debe ser la intersección de:

```text
muestras con genotipos válidos
∩ muestras con fenotipo no faltante
∩ muestras con PCs disponibles
```

Guardar `matched_samples.tsv`, `excluded_samples.tsv` y `unmapped_genotypes.tsv`. No forzar un `FID/IID` común si PLINK usa otros IDs: usar el mismo namespace para phenotype, covariates y .psam/.fam.

Archivo fenotípico PLINK:

```tsv
FID	IID	stress_growth
0	PUBLISHED_ID_001	0.85
0	PUBLISHED_ID_002	0.42
```

Archivo de covariables:

```tsv
FID	IID	PC1	PC2	PC3
0	PUBLISHED_ID_001	0.12	-0.08	0.03
0	PUBLISHED_ID_002	-0.14	0.03	0.01
```

Los valores numéricos anteriores son ilustrativos. Si el `.fam` contiene un FID distinto de `0`, conservarlo o transformar de manera consistente todo el conjunto (genotipos, fenotipos, covariables).

## 7. Transformación del fenotipo

El archivo original indica normalización por YPD. Esto no garantiza que la columna elegida tenga distribución normal. El artículo publicado transformó los fenotipos normalizados mediante cuantiles de una distribución normal antes de FaST-LMM. La versión reducida puede analizar el valor publicado directamente y reportar la decisión, o realizar una transformación rank-based inverse normal si está justificada.

No transformar automáticamente sin registrar método, orden de filas, manejo de empates y valores faltantes. No reemplazar NA por cero.

## 8. Pruebas unitarias obligatorias

Crear al menos estos casos:

1. IDs genotípicos y mapping uno-a-uno: todos los pares correctos.
2. ID genotípico sin mapping: se registra en `unmapped_genotypes.tsv`.
3. Dos filas con mismo `published_id`: el script falla.
4. Fenotipo duplicado para un `phenotype_id`: el script falla.
5. Fenotipo `NA`: muestra queda excluida, no recibe cero.
6. Fenotipo con valor no numérico: se marca missing y se reporta.
7. IDs con espacios externos: se normalizan con `strip()`; IDs vacíos se rechazan.

## 9. Condición de aceptación

El GWAS no puede empezar si:

- hay IDs duplicados o ambiguos;
- la cohorte final está vacía;
- FID/IID no coinciden con el dataset PLINK;
- hay fenotipos faltantes sin documentar;
- la matriz de PCs pertenece a otro subconjunto/orden de muestras.

## 10. Referencias

- Peter et al. (2018), fenotipos y métodos GWAS: <https://doi.org/10.1038/s41586-018-0030-5>.
- PLINK 2 — formatos de fenotipo/covariables: <https://www.cog-genomics.org/plink/2.0/input>.
- PLINK 2 — formato de archivos: <https://www.cog-genomics.org/plink/2.0/formats>.
