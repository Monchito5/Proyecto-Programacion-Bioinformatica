# Documento 8 de 9 — Genome-Wide Association Study con PLINK 2

## 1. Objetivo

Realizar un GWAS para un único fenotipo cuantitativo usando la matriz poblacional publicada y un modelo de regresión lineal ajustado por los primeros componentes principales. Esta rama corresponde al análisis poblacional principal del proyecto.

La rama FASTQ de 10 muestras puede ejecutar un GWAS exploratorio como ejercicio técnico, pero no debe considerarse un resultado concluyente. No es válido usar diez muestras y cientos/miles de SNPs como si se tratara de una cohorte con potencia suficiente.

## 2. Diferencia frente al análisis original

El artículo Peter et al. (2018) describe análisis de asociación con FaST-LMM, utilizando un modelo mixto y matriz de similitud para controlar parentesco/estructura. La versión reducida de este proyecto utiliza PLINK 2 `--glm` con PC1–PC3 como covariables para simplificar la implementación.

Por ello, este ejercicio **no reproduce exactamente** el GWAS publicado ni garantiza el mismo control de confusión. El reporte debe declarar el modelo usado y su limitación. Los resultados son asociaciones estadísticas candidatas, no demostración de causalidad.

## 3. Entradas requeridas

- Genotipos poblacionales QC en formato PLINK 2 (`.pgen/.pvar/.psam`) o BED/BIM/FAM.
- Lista de SNPs; CNVs deben estar separados o excluirse si el análisis se etiqueta como SNP GWAS.
- `phenotypes.plink.tsv` con FID, IID y fenotipo cuantitativo.
- `covariates_pca.tsv` con FID, IID, PC1, PC2, PC3.
- Tabla de `sample_id_mapping.tsv` y reporte de matching.

## 4. Asegurar la misma cohorte

Antes de correr PLINK:

1. comprobar IDs de `.psam`/`.fam`;
2. generar `phenotypes.plink.tsv` mediante el documento 6;
3. unir PCs por FID/IID;
4. excluir cualquier IID sin fenotipo o PCs;
5. verificar que phenotype/covariate no contienen IDs duplicados ni filas extra.

Ejemplo de encabezados (los IDs son ficticios):

```tsv
FID	IID	stress_growth
0	YEAST_A	0.85
0	YEAST_B	0.42
```

```tsv
FID	IID	PC1	PC2	PC3
0	YEAST_A	0.12	-0.08	0.03
0	YEAST_B	-0.14	0.03	0.01
```

FID/IID deben coincidir exactamente con los identificadores de muestra del genotipo. No asignar `FID=0` automáticamente si el dataset mantiene otro FID; transformar los tres archivos de forma coordinada.

## 5. Comprobar archivos y versiones

```bash
plink2 --version
ls -lh results/population/qc.pgen results/population/qc.pvar results/population/qc.psam
head results/matching/phenotypes.plink.tsv
head results/population/covariates_pca.tsv
```

Si se trabaja con BED/BIM/FAM directamente, usar `--bfile`. Si ya se ha convertido a PGEN/PSAM, usar `--pfile`.

## 6. Ejecutar regresión lineal

### 6.1 Comando principal

```bash
mkdir -p results/gwas logs/gwas

plink2 \
  --pfile results/population/qc \
  --pheno results/matching/phenotypes.plink.tsv \
  --pheno-name stress_growth \
  --covar results/matching/covariates_pca.tsv \
  --covar-name PC1,PC2,PC3 \
  --glm hide-covar \
  --out results/gwas/stress_growth
```

Si se usa BED/BIM/FAM, sustituir `--pfile results/population/qc` por `--bfile data/published_variants/1011GWASMatrix` y añadir filtros/flags de cromosoma que correspondan. Es preferible usar el archivo PGEN derivado después del QC.

PLINK 2 `--glm` realiza regresión lineal para fenotipos cuantitativos y permite covariables fijas. El output contiene estimación de efecto (`BETA`), error estándar (`SE`), tamaño de prueba y valor p. Con `hide-covar`, no se listan filas de covariables en la tabla de asociación, pero las PCs sí se usan en el modelo.

### 6.2 Identificar el archivo de salida

Los nombres dependen de versión y nombre del fenotipo. Comprobar:

```bash
ls -lh results/gwas/
find results/gwas -maxdepth 1 -type f -name '*.glm.linear' -o -name '*.log'
```

Leer el log para comprobar número de variantes, individuos, fenotipo y covariables. Guardar el comando y versión.

## 7. Modelo estadístico

Para cada SNP se estima:

\[
Y_i = \beta_0 + \beta_1 G_i + \gamma_1 PC1_i + \gamma_2 PC2_i + \gamma_3 PC3_i + \varepsilon_i
\]

- `Y`: fenotipo cuantitativo.
- `G`: dosificación del alelo (0/1/2 para un marcador diploide bialélico estándar).
- `β1`: efecto aditivo estimado.
- `PC1–PC3`: covariables para estructura poblacional amplia.
- `ε`: residuo.

Hipótesis por variante:

```text
H0: β1 = 0
H1: β1 ≠ 0
```

El coeficiente `BETA` es el cambio esperado en unidades del fenotipo por copia del alelo de efecto, condicionado a las covariables. No es causalidad.

## 8. Comparaciones múltiples

Usar Bonferroni sobre el número `M` de tests válidos que realmente aparecen en el resultado (no el número original del BIM si algunos SNPs fueron omitidos):

\[
\alpha_{Bonferroni} = \frac{0.05}{M}
\]

Ejemplo: si se evaluaron 100,000 SNPs, el umbral sería `5e-7`. Calcularlo con el número de filas de prueba `ADD` que poseen P válido.

Se puede añadir FDR Benjamini–Hochberg como análisis complementario, pero no sustituye a la corrección declarada. El proyecto reducido solicita Bonferroni como umbral principal.

## 9. Script de evaluación de salida

Crear un resumen con:

- número de variantes probadas;
- número de individuos efectivos (`OBS_CT` puede cambiar por missingness);
- mínimo P;
- umbral Bonferroni;
- número de variantes que superan el umbral;
- 10 variantes con menor P;
- variantes sin valor P/errores de regresión.

Ejemplo:

```python
import pandas as pd
from pathlib import Path

candidates = sorted(Path("results/gwas").glob("stress_growth*.glm.linear"))
if len(candidates) != 1:
    raise RuntimeError(f"Se esperaba un único archivo .glm.linear; encontrados: {candidates}")
path = candidates[0]
df = pd.read_csv(path, sep=r"\s+")

# En resultados PLINK 2, el nombre exacto de columnas debe verificarse.
required = {"ID", "BETA", "SE", "P"}
missing = required - set(df.columns)
if missing:
    raise ValueError(f"Faltan columnas en {path}: {missing}")

if "TEST" in df.columns:
    df = df[df["TEST"] == "ADD"].copy()
df["P"] = pd.to_numeric(df["P"], errors="coerce")
valid = df[df["P"].between(0, 1, inclusive="both")].copy()
M = len(valid)
if M == 0:
    raise ValueError("No hay pruebas con P válido")
threshold = 0.05 / M
valid["bonferroni_significant"] = valid["P"] < threshold
valid.sort_values("P").head(10).to_csv(
    "results/gwas/top10.tsv", sep="\t", index=False
)
print({"M": M, "bonferroni": threshold,
       "n_significant": int(valid["bonferroni_significant"].sum()),
       "min_p": float(valid["P"].min())})
```

Los nombres de columnas pueden variar con versión/opciones. Inspeccionar la cabecera real y modificar el script con validaciones explícitas.

## 10. Resultados no significativos

No obtener SNPs bajo el umbral Bonferroni no significa que el pipeline esté mal. Puede reflejar tamaño muestral, potencia, fenotipo, heterogeneidad, estructura/parentesco, filtrado o un efecto pequeño. Se deben reportar top hits exploratorios con p-valores exactos, sin llamarlos “significativos” o “asociados causalmente”.

## 11. QC de GWAS

- Revisar distribución del fenotipo, NA y valores extremos.
- Verificar `N` por SNP; si hay variación fuerte, investigar missingness diferencial.
- Revisar errores/códigos de salida de PLINK.
- Calcular QQ plot y lambda de inflación si se incluye; una desviación global puede indicar confusión o problemas de modelo.
- No interpretar top SNPs sin considerar LD, población, CNVs, calidad y anotación.
- Reportar que PLINK 2 GLM + PCs es un modelo fijo simplificado; no controla parentesco tan directamente como el modelo mixto del artículo.

## 12. Rama exploratoria desde 10 FASTQ

Si se ejecuta `--glm` en la rama A, dejarlo en un objetivo opcional (`gwas_pilot`) y etiquetar resultados como **solo demostración técnica**. No aplicar una interpretación de significancia a escala genómica y no afirmar que tres PCs corrigen una cohorte de n=10.

## 13. Validación

- Fenotipo cargado como cuantitativo.
- Covariables con IDs exactos y sin faltantes.
- Al menos un conjunto razonable de muestras completas.
- El log confirma número de individuos y variantes.
- Output tiene BETA, SE y P.
- Bonferroni calculado con M de pruebas válidas.
- Top 10 está etiquetado como “priorizadas” si no supera el umbral.

## 14. Referencias

- PLINK 2 — asociación y `--glm`: <https://www.cog-genomics.org/plink/2.0/assoc>.
- PLINK 2 — formatos de salida: <https://www.cog-genomics.org/plink/2.0/formats>.
- PLINK 2 — PCs como covariables: <https://www.cog-genomics.org/plink/2.0/strat>.
- Peter et al. (2018), FaST-LMM y modelo original: <https://doi.org/10.1038/s41586-018-0030-5>.
