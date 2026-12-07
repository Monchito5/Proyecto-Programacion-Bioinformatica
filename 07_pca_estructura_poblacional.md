# Documento 7 de 9 — Control poblacional y análisis de componentes principales (PCA)

## 1. Objetivo

Evaluar la estructura genética del conjunto poblacional publicado, explorar agrupamientos y generar covariables para ajustar el GWAS. El PCA debe derivarse del mismo conjunto de individuos que se analizará, o de un conjunto definido y proyectado de manera explícita.

El PCA de 10 cepas de la rama FASTQ puede mostrarse como demostración, pero no debe interpretarse como una estimación sólida de estructura poblacional ni utilizarse para ajustar un GWAS de muchos SNPs con tan pocos individuos.

## 2. Preparar datos publicados

El archivo `1011GWASMatrix.tar.gz` contiene una matriz PLINK BED/BIM/FAM y combina SNPs y CNVs. Extraerlo según el documento 2 y definir:

```bash
PREFIX=data/published_variants/1011GWASMatrix
ls -lh ${PREFIX}.bed ${PREFIX}.bim ${PREFIX}.fam
```

Inspeccionar:

```bash
head ${PREFIX}.bim
head ${PREFIX}.fam
awk '{print $1}' ${PREFIX}.bim | sort | uniq -c | head -n 30
```

El formato BIM tiene seis columnas: cromosoma, ID, distancia genética, posición, alelo 1, alelo 2. El FAM identifica individuos y fenotipos originales. Confirmar la convención de cromosomas y los IDs antes de importar.

### 2.1 Convención cromosómica

PLINK suele usar códigos cromosómicos numéricos. Si los códigos de la matriz no son `1..16`, inspeccionar el contenido y crear un archivo de actualización explícito. No asumir que `I` equivale a `1` en todos los archivos ni usar `--chr-set 16` a ciegas.

Para inspección de IDs de cromosoma:

```bash
cut -f1 ${PREFIX}.bim | sort -u
```

Si la matriz ya usa 1–16, configurar el conjunto de cromosomas no humanos:

```bash
plink2 --bfile "$PREFIX" --chr-set 16 no-xy --make-pgen \
  --out results/population/raw
```

Si la matriz usa otra nomenclatura, se recomienda generar `config/chromosome_update.tsv` y utilizar `--update-chr`; probar primero en una copia pequeña y confirmar el resultado con `--make-just-pvar`/PVAR.

Si PLINK rechaza IDs de cromosoma no estándar, `--allow-extra-chr` puede ser útil para inspección/importación, pero no reemplaza la normalización de los 16 cromosomas antes del GWAS.

## 3. Distinguir SNP y CNV

Los CNV no son SNPs convencionales. Inspeccionar los IDs de marcador del `.bim`, buscar la descripción de esos IDs en el portal y el suplemento del estudio. Crear:

```text
config/snp_variant_ids.txt
config/cnv_variant_ids.txt
```

Ambos archivos contienen un ID de variante por línea, sin encabezado. No clasificar por una expresión regular arbitraria si el formato del ID no está documentado.

Para el PCA de SNPs:

```bash
plink2 --bfile "$PREFIX" \
  --extract config/snp_variant_ids.txt \
  --chr-set 16 no-xy \
  --make-pgen \
  --out results/population/snps_only
```

Ajustar la llamada si la matriz requiere `--allow-extra-chr` o actualización de cromosomas. La elección de SNPs se debe guardar en el repositorio como lista derivada versionada.

## 4. QC poblacional básico con PLINK 2

Parámetros iniciales propuestos por el proyecto:

| Parámetro | Umbral inicial |
|---|---:|
| MAF | ≥ 0.05 |
| Missingness individual | ≤ 10% |
| Missingness por variante | ≤ 10% |
| Tipo | SNP bialélico |
| Hardy-Weinberg | No requerido |

Aplicación orientativa:

```bash
plink2 \
  --pfile results/population/snps_only \
  --chr-set 16 no-xy \
  --mind 0.10 \
  --geno 0.10 \
  --maf 0.05 \
  --snps-only just-acgt \
  --make-pgen \
  --out results/population/qc
```

Si las variantes son todas bialélicas por diseño de origen, verificarlo con PLINK y registrar cuántas quedan. Para una cohorte diferente o con menor número de individuos, el MAF 0.05 puede permitir alelos con recuentos muy bajos; informar MAF y MAC de la cohorte final.

No aplicar filtro Hardy–Weinberg de forma automática: la estructura, reproducción clonal y ploidía de levadura pueden invalidar su interpretación habitual.

## 5. LD pruning

Para que unos pocos bloques de alta LD no dominen los componentes principales, seleccionar SNPs menos correlacionados.

```bash
plink2 \
  --pfile results/population/qc \
  --indep-pairwise 50 5 0.2 \
  --out results/population/pca_pruning
```

Interpretación de parámetros:

- Ventana de 50 variantes.
- Paso de 5 variantes.
- Umbral de r² 0.2.

Son valores iniciales didácticos; documentar cualquier ajuste. El archivo `pca_pruning.prune.in` contiene los marcadores usados para PCA y `.prune.out` los excluidos por LD.

## 6. Ejecutar PCA

```bash
plink2 \
  --pfile results/population/qc \
  --extract results/population/pca_pruning.prune.in \
  --pca 10 \
  --out results/population/pca
```

Salidas principales:

```text
results/population/pca.eigenvec
results/population/pca.eigenval
```

El archivo `.eigenvec` contiene IDs y componentes por muestra. El `.eigenval` contiene los valores propios. Confirmar encabezados y orden de columnas antes de generar covariables.

## 7. Construir covariables para GWAS

El proyecto propone empezar con los primeros tres componentes como covariables del GWAS poblacional. El número final debe justificarse inspeccionando varianza explicada y estabilidad de estructura.

Extraer PCs 1–3 desde `.eigenvec` mediante Pandas, preservando FID/IID:

```python
import pandas as pd

pca = pd.read_csv("results/population/pca.eigenvec", sep=r"\s+", dtype={"#FID": str, "IID": str})
# En algunas versiones el nombre de primera columna puede ser FID o #FID.
first = pca.columns[0]
if first not in {"FID", "#FID"}:
    raise ValueError(f"Columna FID inesperada: {first}")
pca = pca.rename(columns={first: "FID"})
required = ["FID", "IID", "PC1", "PC2", "PC3"]
pca[required].to_csv(
    "results/population/covariates_pca.tsv", sep="\t", index=False
)
```

Validar que los IID son únicos y que coinciden con el archivo `.psam` o `.fam` y con la cohorte fenotípica. El documento 6 realiza la intersección final.

## 8. Visualizar e interpretar PCA

Representar al menos:

- PC1 vs PC2.
- PC1 vs PC3 (recomendado).
- Color por clado/origen/ploidía si existe metadata validada; si no, color por categorías reales disponibles o un solo grupo.
- Porcentaje de varianza explicada por eje (derivado de eigenvalues).

No inferir origen geográfico o tipo de fermentación a partir de la posición del punto si esa metadata no existe. Revisar si los outliers están relacionados con:

- lote/plataforma;
- profundidad/cobertura;
- duplicación de muestras;
- ploidía/aneuploidía;
- cepas con identidad dudosa.

Un PCA que separa muestras por lote técnico puede confundir batch effect con estructura poblacional.

## 9. Límite estadístico del PCA

El documento general propone tres PCs para la población publicada y menor número para el pequeño subconjunto FASTQ. Para el GWAS principal, utilizar la matriz poblacional con suficiente n. Con diez individuos, un PCA con varios PCs consume grados de libertad y no convierte el análisis en un GWAS con potencia adecuada.

PLINK 2 explica que el LD pruning reduce el riesgo de que PCs dependan de unas pocas regiones y de inflación/deflación de estadísticos. Sin embargo, PCs no garantizan controlar el parentesco o la estructura fina. El estudio original usó FaST-LMM y un término poligénico/matriz de similitud; la versión reducida con PCs es una adaptación de enseñanza y no una reproducción exacta.

## 10. Validación

- El conjunto de SNPs para PCA no contiene CNV clasificados como SNP.
- SNPs de frecuencia extremadamente baja han sido retirados para estimar estructura.
- El archivo de pruning no está vacío.
- PCA devuelve eigenvec/eigenval.
- PCs se asocian uno a uno a FID/IID.
- Los gráficos no exhiben valores faltantes silenciosos.
- Se guardan parámetros de QC y número de muestras/variantes antes y después.

## 11. Referencias

- PLINK 2 — Population stratification y PCA: <https://www.cog-genomics.org/plink/2.0/strat>.
- PLINK 2 — formatos de salida: <https://www.cog-genomics.org/plink/2.0/formats>.
- PLINK 2 — entrada y codificación de cromosomas: <https://www.cog-genomics.org/plink/2.0/input>.
- Peter et al. (2018), diversidad, ploidía y GWAS: <https://doi.org/10.1038/s41586-018-0030-5>.
