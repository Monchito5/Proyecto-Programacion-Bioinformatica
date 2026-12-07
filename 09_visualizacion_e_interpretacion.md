# Documento 9 de 9 — Visualización, interpretación y reporte científico

## 1. Objetivo

Generar de forma reproducible las seis visualizaciones obligatorias del proyecto y producir un reporte que separe resultados reales, valores ilustrativos, resultados exploratorios y resultados estadísticamente significativos.

## 2. Visualizaciones obligatorias

| N.º | Figura | Datos fuente |
|---:|---|---|
| 1 | Variantes antes/después del filtrado | `bcftools stats` |
| 2 | Consecuencias funcionales | tabla ANN de SnpEff |
| 3 | PCA | `pca.eigenvec` y `pca.eigenval` |
| 4 | Manhattan plot | archivo PLINK `.glm.linear` |
| 5 | QQ plot | valores P GWAS válidos |
| 6 | Genotipo vs. fenotipo | genotipo del SNP priorizado + phenotype matched |

Añadir, como artefactos de QC, el HTML/JSON de fastp, métricas BAM y tres DAGs progresivos.

## 3. Entorno de visualización

`environments/report.yaml`:

```yaml
channels:
  - conda-forge
  - bioconda
  - defaults
dependencies:
  - python=3.11
  - pandas
  - numpy
  - matplotlib
  - scipy
  - pyyaml
```

La guía no exige seaborn; los ejemplos siguientes usan Matplotlib y Pandas. Registrar versiones.

## 4. Estilo común

- Fondo blanco, tipografía legible y resolución mínima de 300 dpi para figuras finales.
- Ejes titulados con unidades o significado.
- Cromosomas I–XVI en el orden correcto.
- Mostrar n de individuos/variantes en el subtítulo o pie.
- No dibujar umbrales sin etiquetarlos.
- Mantener los mismos IDs de variantes entre tablas, VCF y anotaciones.
- Guardar PNG y PDF cuando el gráfico se incluya en el informe.
- Los colores no deben codificar categorías que no están documentadas.

## 5. Figura 1 — Retención de variantes

Extraer los conteos de `bcftools stats` para etapas raw, normalizadas y filtradas. El resumen puede guardarse como:

```tsv
stage	variant_count
raw	150000
normalized	149000
site_filtered	132000
biallelic_snps	115000
final	108000
```

Los conteos arriba son únicamente un ejemplo de estructura; sustituir por resultados reales. Un script simple:

```python
import pandas as pd
import matplotlib.pyplot as plt

x = pd.read_csv("results/variants/variant_retention.tsv", sep="\t")
fig, ax = plt.subplots(figsize=(8, 4.5))
ax.bar(x["stage"], x["variant_count"])
ax.set_ylabel("Número de variantes")
ax.set_xlabel("Etapa del filtrado")
ax.set_title("Retención de variantes por etapa")
ax.tick_params(axis="x", rotation=25)
fig.tight_layout()
fig.savefig("results/figures/variant_retention.png", dpi=300)
fig.savefig("results/figures/variant_retention.pdf")
```

## 6. Figura 2 — Consecuencias funcionales

Usar una fila por anotación/variante o definir una estrategia que conserve anotaciones múltiples. Agrupar por `impact` o `consequence`:

```python
import pandas as pd
import matplotlib.pyplot as plt

ann = pd.read_csv("results/annotation/variant_annotations.tsv", sep="\t")
counts = ann["impact"].fillna("UNKNOWN").value_counts()
fig, ax = plt.subplots(figsize=(7, 4.5))
counts.plot(kind="bar", ax=ax)
ax.set_xlabel("Impacto predicho por SnpEff")
ax.set_ylabel("Número de anotaciones")
ax.set_title("Distribución de consecuencias funcionales")
fig.tight_layout()
fig.savefig("results/figures/functional_consequences.png", dpi=300)
```

Aclarar en el pie que son predicciones in silico. Si hay múltiples anotaciones por variante, el recuento se refiere a anotaciones, no necesariamente a variantes únicas.

## 7. Figura 3 — PCA

```python
import pandas as pd
import matplotlib.pyplot as plt

pca = pd.read_csv("results/population/pca.eigenvec", sep=r"\s+")
first = pca.columns[0]
pca = pca.rename(columns={first: "FID"})
fig, ax = plt.subplots(figsize=(6, 5))
ax.scatter(pca["PC1"], pca["PC2"], s=16, alpha=0.75)
ax.set_xlabel("PC1")
ax.set_ylabel("PC2")
ax.set_title(f"PCA — {len(pca)} cepas")
fig.tight_layout()
fig.savefig("results/figures/pca_pc1_pc2.png", dpi=300)
```

Agregar color por clado/ploidía solamente si los metadatos están validados y vinculados por IID. Calcular porcentaje de varianza explicada como eigenvalue dividido entre la suma de eigenvalues; no inventar porcentajes.

## 8. Figura 4 — Manhattan plot

El archivo `.glm.linear` suele contener columnas como `#CHROM`/`CHROM`, `POS`, `ID`, `TEST`, `BETA`, `SE` y `P`. La versión exacta debe inspeccionarse. Para `TEST=ADD`, preparar coordenadas acumuladas de los 16 cromosomas nucleares.

```python
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from pathlib import Path
candidates = sorted(Path("results/gwas").glob("stress_growth*.glm.linear"))
if len(candidates) != 1:
    raise RuntimeError(f"Se esperaba un único archivo .glm.linear; encontrados: {candidates}")
path = candidates[0]
df = pd.read_csv(path, sep=r"\s+")
df.columns = [c.lstrip("#") for c in df.columns]
if "TEST" in df.columns:
    df = df[df["TEST"] == "ADD"].copy()

chr_col = "CHROM" if "CHROM" in df else "CHR"
required = {chr_col, "POS", "P"}
if not required.issubset(df.columns):
    raise ValueError(f"Columnas no encontradas. Disponibles: {list(df.columns)}")
df["P"] = pd.to_numeric(df["P"], errors="coerce")
df["POS"] = pd.to_numeric(df["POS"], errors="coerce")
df = df.dropna(subset=[chr_col, "POS", "P"])
df = df[df["P"].between(0, 1, inclusive="both") & (df["P"] > 0)].copy()

roman = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII",
         "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI"]
def chr_key(value):
    s = str(value).upper().replace("CHR", "").strip()
    if s in roman:
        return roman.index(s) + 1
    try:
        return int(s)
    except ValueError:
        return 999

df["chr_order"] = df[chr_col].map(chr_key)
df = df[df["chr_order"].between(1, 16)].copy()
df = df.sort_values(["chr_order", "POS"])
lengths = df.groupby("chr_order")["POS"].max().reindex(range(1, 17), fill_value=0)
offsets = lengths.cumsum().shift(fill_value=0)
df["x"] = df.apply(lambda r: r["POS"] + offsets.loc[int(r["chr_order"])], axis=1)
df["minus_log10p"] = -np.log10(df["P"])
M = len(df)
bonf = 0.05 / M

fig, ax = plt.subplots(figsize=(13, 5))
for c in range(1, 17):
    sub = df[df["chr_order"] == c]
    ax.scatter(sub["x"], sub["minus_log10p"], s=5, alpha=0.7)
ax.axhline(-np.log10(bonf), linestyle="--", linewidth=1,
           label=f"Bonferroni: {bonf:.2e}")
centers = [offsets.loc[c] + lengths.loc[c] / 2 for c in range(1, 17)]
ax.set_xticks(centers)
ax.set_xticklabels(roman)
ax.set_xlabel("Cromosoma nuclear")
ax.set_ylabel("−log10(p)")
ax.set_title(f"GWAS Manhattan plot — M={M} pruebas")
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig("results/figures/manhattan.png", dpi=300)
fig.savefig("results/figures/manhattan.pdf")
```

Este código asume posiciones numéricas en un ensamblaje coherente, cromosomas nucleares etiquetables como I–XVI o 1–16 y una fila por prueba aditiva. Si los IDs cromosómicos de la matriz publicada no representan esos contigs, preparar un mapa explícito de conversión antes de graficar.

El umbral de Bonferroni debe calcularse con el número real de tests válidos (M) después del filtrado y del subconjunto `ADD`, no con el tamaño bruto del BIM.

## 9. Figura 5 — QQ plot

```python
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from pathlib import Path
candidates = sorted(Path("results/gwas").glob("stress_growth*.glm.linear"))
if len(candidates) != 1:
    raise RuntimeError(f"Se esperaba un único archivo .glm.linear; encontrados: {candidates}")
path = candidates[0]
df = pd.read_csv(path, sep=r"\s+")
if "TEST" in df.columns:
    df = df[df["TEST"] == "ADD"]
p = pd.to_numeric(df["P"], errors="coerce")
p = p[(p > 0) & (p <= 1)].dropna().sort_values().to_numpy()
if len(p) < 2:
    raise ValueError("No hay suficientes P-valores para QQ plot")
expected = (np.arange(1, len(p) + 1) - 0.5) / len(p)
obs = -np.log10(p)
exp = -np.log10(expected)

fig, ax = plt.subplots(figsize=(5.5, 5.5))
ax.scatter(exp, obs, s=8, alpha=0.65)
limit = max(float(exp.max()), float(obs.max()))
ax.plot([0, limit], [0, limit], linestyle="--", linewidth=1)
ax.set_xlabel("−log10(p) esperado")
ax.set_ylabel("−log10(p) observado")
ax.set_title(f"QQ plot (n={len(p)} pruebas)")
fig.tight_layout()
fig.savefig("results/figures/qq.png", dpi=300)
fig.savefig("results/figures/qq.pdf")
```

Interpretación:

- Puntos cercanos a la diagonal: distribución compatible con null en la mayor parte del rango.
- Cola superior que se separa: puede indicar señal real o inflación/confusión.
- Desviación amplia desde la zona central: posible inflación por estructura/parentesco, batch o problemas de genotipado.

No concluir “inflación genética” solo por inspección visual; cuantificar lambda y revisar PCs/parentesco/missingness.

## 10. Figura 6 — Genotipo vs. fenotipo

Para el SNP priorizado, extraer GT desde el VCF (rama A) o dosificación desde la matriz publicada. Relacionar por IID:

```bash
bcftools query \
  -r CHROMOSOME:POSITION-POSITION \
  -f '%CHROM\t%POS\t%REF\t%ALT[\t%SAMPLE=%GT]\n' \
  results/variants/variants.filtered.vcf.gz
```

El formato exacto del output por muestra debe parsearse con cuidado. Convertir genotipos diploides bialélicos `0/0`, `0/1`, `1/1` a 0, 1 y 2; mantener `./.` como missing. No inferir alelos faltantes.

Gráfico básico una vez generado `genotype_phenotype.tsv`:

```tsv
IID	genotype_dosage	phenotype
YEAST_A	0	0.32
YEAST_B	1	0.51
YEAST_C	2	0.73
```

```python
import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("results/gwas/genotype_phenotype.tsv", sep="\t")
df = df.dropna(subset=["genotype_dosage", "phenotype"])
fig, ax = plt.subplots(figsize=(6, 4.5))
for dosage, group in df.groupby("genotype_dosage"):
    ax.scatter([dosage] * len(group), group["phenotype"], alpha=0.7)
ax.set_xticks([0, 1, 2], ["0/0", "0/1", "1/1"])
ax.set_xlabel("Genotipo (dosificación del alelo ALT)")
ax.set_ylabel("Fenotipo")
ax.set_title("Fenotipo por genotipo en la variante priorizada")
fig.tight_layout()
fig.savefig("results/figures/genotype_phenotype.png", dpi=300)
```

No dibujar una caja/violin si hay solo una o dos muestras en un grupo sin explicar n por genotipo. La figura describe el patrón bruto; `BETA` del modelo es el efecto ajustado por PCs.

## 11. Interpretación biológica y genes candidatos

Seleccionar hasta 10 variantes con los menores P para revisión. Un hit es “significativo” solo si supera el umbral de corrección múltiple. De lo contrario, llamarlo “top hit”, “priorizado” o “exploratorio”.

Relacionar por `CHROM:POS:REF:ALT` (y comparar con los alelos del VCF de referencia) para evitar emparejar variantes únicamente por ID de marcador. Construir:

| Campo | Contenido |
|---|---|
| Variant ID | Cromosoma:posición:REF:ALT |
| BETA / SE / P | Valores de PLINK 2 |
| Gene | Gen SnpEff asignado |
| Consequence / Impact | Predicción funcional |
| MAF / N | Frecuencia y tamaño efectivo de prueba |
| Interpretation | Cautela, evidencia y limitaciones |

Consultar hasta tres genes candidatos en Saccharomyces Genome Database: <https://www.yeastgenome.org/>. Buscar función del gen, evidencia experimental y relación biológica con la condición estudiada. No afirmar que el gen causa el fenotipo a partir de una anotación y p-valor solamente.

## 12. Reporte científico

Extensión sugerida: 4–6 páginas sin anexos. Orden:

1. Introducción y pregunta biológica.
2. Objetivo.
3. Datos y criterios de selección de muestras.
4. Metodología y versiones.
5. Arquitectura y DAG progresivos.
6. QC, variantes y anotación.
7. Integración genotipo-fenotipo.
8. PCA y GWAS.
9. Resultados y figuras.
10. Discusión, limitaciones y reproducibilidad.
11. Conclusiones y referencias.

Anexos: manifests, mapping, parámetros, logs resumidos, estadísticas de filtrado, listas de exclusión y versiones de software.

## 13. Criterios mínimos de interpretación

- Distinguir n de individuos, número de variantes y número de pruebas efectivas.
- Aclarar que la matriz pública contiene CNVs además de SNPs y explicar cómo se filtraron/separaron.
- Informar el modelo: PLINK 2 `--glm` con PC1–PC3, fenotipo cuantitativo.
- Declarar que el modelo de este proyecto es una simplificación del FaST-LMM usado por el estudio original.
- Si no hay resultados Bonferroni significativos, decirlo directamente.
- No llamar causal a una asociación.
- Mencionar la sensibilidad a ploidía, aneuploidía, cobertura, parentesco, batch y fenotipo faltante.

## 14. Entregables finales

```text
results/figures/variant_retention.png
results/figures/functional_consequences.png
results/figures/pca_pc1_pc2.png
results/figures/manhattan.png
results/figures/qq.png
results/figures/genotype_phenotype.png
results/report/final_summary.md
results/report/top10_variants.tsv
results/report/software_versions.txt
```

Comprobar que todas las figuras se generan desde datos almacenados en `results/` y no desde datos copiados manualmente al código.

## 15. Referencias

- Peter et al. (2018), métodos de fenotipado y GWAS, *Nature*: <https://doi.org/10.1038/s41586-018-0030-5>.
- PLINK 2 — asociación: <https://www.cog-genomics.org/plink/2.0/assoc>.
- PLINK 2 — PCA: <https://www.cog-genomics.org/plink/2.0/strat>.
- SnpEff — bases de datos y anotación: <https://pcingola.github.io/SnpEff/>.
- Saccharomyces Genome Database: <https://www.yeastgenome.org/>.
