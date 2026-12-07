# Documento 1 de 9 — Orquestación, arquitectura y arranque del proyecto

**Proyecto:** *From FASTQ to GWAS: A Lightweight Automated Bioinformatics Pipeline*  
**Organismo:** *Saccharomyces cerevisiae*  
**Dataset:** 1002 Yeast Genomes / estudio de 1,011 aislados  
**Duración académica objetivo:** 3 días  
**Gestor de workflow de referencia en esta guía:** Snakemake 9.x

> Este documento fija las convenciones comunes a los otros ocho. Se elige Snakemake como implementación de referencia porque los scripts auxiliares del proyecto están en Python y el archivo de workflow es declarativo. Nextflow también es válido, pero no se deben mezclar reglas de Snakemake y procesos Nextflow en una misma ejecución. Si el equipo elige Nextflow, debe traducir la arquitectura completa y conservar los mismos contratos de entrada/salida.

## 1. Propósito y límites

El sistema automatiza dos ramas relacionadas, pero independientes en sus genotipos:

1. **Rama A — FASTQ a variantes:** seleccionar aproximadamente 10 cepas elegibles, iniciar con 2 para probar, descargar FASTQ paired-end, ejecutar fastp, alinear contra S288C, procesar BAM, llamar variantes con BCFtools y anotarlas con SnpEff.
2. **Rama B — GWAS poblacional:** utilizar la matriz pública de genotipos publicada para la población, integrarla por identificadores con un fenotipo cuantitativo, aplicar QC, realizar PCA y ejecutar un GWAS de regresión lineal en PLINK 2 con PCs como covariables.

La rama A demuestra el procesamiento desde lecturas crudas. **No se debe presentar un GWAS con 10 cepas como evidencia confirmatoria**: el tamaño de muestra es demasiado pequeño para un análisis genómico de alta dimensión y para ajustar adecuadamente covariables. La rama B es el análisis poblacional principal.

El documento de referencia establece 15 módulos, tres DAG progresivos, 16 cromosomas nucleares, un fenotipo cuantitativo, seis visualizaciones obligatorias y un único modelo GWAS ajustado por PCA. Se conservan esos objetivos. La matriz pública publicada tiene formato PLINK BED/BIM/FAM e incluye SNPs y CNV; ambos tipos de marcador deben distinguirse antes de interpretar el resultado como un GWAS de SNPs.

## 2. Arquitectura funcional

```mermaid
flowchart TD
  A[Metadatos ENA + tabla de cepas] --> B[Preparación del manifest]
  B --> C[Descarga FASTQ]
  D[FASTA + GFF3 S288C] --> E[Preparación de referencia]
  C --> F[fastp]
  E --> G[BWA index + FAI]
  F --> H[BWA-MEM]
  G --> H
  H --> I[Procesamiento BAM]
  I --> J[BCFtools joint calling]
  J --> K[Normalización y filtrado]
  K --> L[SnpEff]
  M[1011GWASMatrix BED/BIM/FAM] --> N[QC poblacional]
  N --> O[PCA]
  P[Matriz fenotípica] --> Q[Emparejamiento por ID]
  O --> Q
  N --> Q
  Q --> R[PLINK 2 --glm]
  R --> S[Manhattan, QQ y tablas]
  L --> S
```

### 2.1 Los 15 módulos propuestos

| N.º | Nombre lógico | Responsabilidad | Salida de aceptación |
|---:|---|---|---|
| 1 | `prepare_samples` | Validar metadatos, ploidía e IDs | `samples.tsv` válido |
| 2 | `download_fastq` | Descargar FASTQ paired-end | R1/R2 y MD5 verificados |
| 3 | `prepare_reference` | Descargar/indexar S288C y GFF3 | FASTA, FAI, índices BWA |
| 4 | `read_qc` | fastp | FASTQ limpios + HTML/JSON |
| 5 | `alignment` | BWA-MEM | SAM/BAM inicial |
| 6 | `bam_processing` | sort, fixmate, markdup, index y métricas | BAM/BAI + estadísticas |
| 7 | `joint_variant_calling` | BCFtools mpileup/call conjunto | VCF multimuestreo |
| 8 | `filter_variants` | normalizar y filtrar genotipos/sitios | VCF bialélico filtrado |
| 9 | `annotate_variants` | SnpEff | VCF anotado + tabla ANN |
| 10 | `prepare_published_genotypes` | Descomprimir/inspeccionar matriz publicada | BED/BIM/FAM localizados |
| 11 | `population_qc` | Filtrar muestras y SNPs | dataset PLINK 2 de QC |
| 12 | `pca` | LD pruning y PCA | eigenvec/eigenval |
| 13 | `match_samples` | Integrar IDs, fenotipo y PCs | cohorte GWAS validada |
| 14 | `gwas` | Regresión lineal PLINK 2 | tabla `.glm.linear` |
| 15 | `report_results` | Seis gráficos, tablas y reporte | `results/report/` |

No es necesario que cada módulo sea una única regla Snakemake. Se recomienda mantener reglas pequeñas, con una responsabilidad y archivos de salida verificables.

## 3. Entorno de ejecución recomendado

### 3.1 Windows, WSL2 y Linux

El procesamiento bioinformático se ejecutará en Linux. En Windows se recomienda WSL2 con Ubuntu; los FASTQ/BAM/VCF deben almacenarse en el sistema de archivos Linux de WSL (por ejemplo, `~/projects/fastq-to-gwas`), no en `/mnt/c`, para evitar penalizaciones de E/S en archivos grandes.

En PowerShell como administrador:

```powershell
wsl --install -d Ubuntu
```

Después de reiniciar, abrir Ubuntu y actualizar:

```bash
sudo apt update && sudo apt upgrade -y
sudo apt install -y git curl wget unzip gzip pigz make gcc g++ graphviz
```

Instalar Miniforge/Mambaforge siguiendo su instalador oficial dentro de WSL, cerrar y abrir la terminal y comprobar:

```bash
conda --version
mamba --version
```

Crear el entorno de orquestación:

```bash
mamba create -n yeast-workflow -c conda-forge -c bioconda \
  python=3.11 snakemake=9.27.2 graphviz pytest pandas pyyaml -y
conda activate yeast-workflow
snakemake --version
```

La versión exacta del gestor debe registrarse en `docs/software_versions.txt`. Las herramientas de bioinformática se instalarán en entornos por regla (`environments/*.yaml`) para evitar conflictos y mejorar la reproducibilidad.

### 3.2 Requisitos computacionales

| Recurso | Recomendación para el proyecto reducido |
|---|---|
| CPU | 4–8 núcleos |
| RAM | 8–16 GB; más ayuda con VCF/matriz poblacional |
| Almacenamiento | SSD; reservar 30–60 GB inicialmente, verificar tamaño antes de descargar |
| GPU | No requerida |
| SO | Linux o Windows + WSL2 |
| Red | Conexión estable para ENA/NCBI y los archivos del estudio |

Los recursos son orientativos. El tamaño final depende de la selección de FASTQ, la matriz pública y la cantidad de resultados intermedios.

## 4. Estructura de carpetas

```text
fastq-to-gwas/
├── README.md
├── Snakefile
├── .gitignore
├── config/
│   ├── config.yaml
│   ├── samples.tsv
│   ├── sample_id_mapping.tsv
│   ├── bcftools_samples_ploidy.tsv
│   └── phenotype_config.yaml
├── workflow/
│   └── rules/
│       ├── samples.smk
│       ├── fastq.smk
│       ├── reference.smk
│       ├── alignment.smk
│       ├── variants.smk
│       ├── population.smk
│       └── report.smk
├── scripts/
│   ├── validate_manifest.py
│   ├── download_ena_fastq.py
│   ├── match_samples.py
│   └── plot_results.py
├── environments/
│   ├── fastp.yaml
│   ├── alignment.yaml
│   ├── variants.yaml
│   ├── snpeff.yaml
│   ├── plink.yaml
│   └── report.yaml
├── data/
│   ├── raw/fastq/
│   ├── reference/
│   ├── metadata/
│   ├── phenotypes/
│   └── published_variants/
├── results/
│   ├── qc/
│   ├── alignment/
│   ├── variants/
│   ├── annotation/
│   ├── population/
│   ├── matching/
│   ├── gwas/
│   ├── figures/
│   └── report/
├── logs/
├── benchmarks/
├── tests/
│   ├── unit/
│   ├── integration/
│   └── data_tiny/
└── docs/
    ├── 01_workflow_arquitectura_y_arranque.md
    ├── 02_adquisicion_de_datos.md
    ├── 03_control_de_calidad_fastp.md
    ├── 04_alineamiento_bwa_samtools.md
    ├── 05_identificacion_filtrado_y_anotacion_de_variantes.md
    ├── 06_integracion_genotipo_fenotipo.md
    ├── 07_pca_estructura_poblacional.md
    ├── 08_gwas_plink2.md
    └── 09_visualizacion_e_interpretacion.md
```

## 5. Convenciones de datos y código

### 5.1 Identificadores

- `canonical_id`: identificador estable y único asignado a la cepa en este proyecto.
- `ena_sample_accession`: acceso de muestra ENA (por ejemplo, `SAMEA...`).
- `run_accession`: acceso de corrida ENA (por ejemplo, `ERR...`).
- `phenotype_id`: clave usada por la matriz fenotípica original.
- `published_id`: ID de muestra de la matriz publicada BED/BIM/FAM.

Nunca se deben relacionar muestras por el número de fila, orden de descarga ni coincidencia parcial de cadenas. La tabla de mapeo es la única fuente de unión entre repositorios.

### 5.2 `config/samples.tsv`

Separador: tabulador. Debe incluir encabezado.

```tsv
sample_id	run_accession	fastq_1	fastq_2	library_layout	platform	ploidy	is_euploid
YEAST_001	ERRXXXXXXX	data/raw/fastq/YEAST_001_R1.fastq.gz	data/raw/fastq/YEAST_001_R2.fastq.gz	PAIRED	ILLUMINA	2	true
```

La fila es un ejemplo de estructura; `ERRXXXXXXX` no es una corrida real. No reemplazarlo sin consultar ENA y el suplemento de cepas.

### 5.3 `config/sample_id_mapping.tsv`

```tsv
canonical_id	ena_sample_accession	run_accession	phenotype_id	published_id	ploidy	ploidy_source
YEAST_001	SAMEA... 	ERR... 	ID_REAL_1	ID_REAL_1	2	Supplementary_Table_1
```

No introducir espacios alrededor de los valores. El script de validación debe rechazar identificadores vacíos o duplicados.

### 5.4 Reglas de estilo

- Archivos de texto en UTF-8; tablas TSV con `\n` como fin de línea.
- Variables Python en `snake_case`, funciones con verbos, constantes en `UPPER_SNAKE_CASE`.
- Scripts con `argparse`, códigos de salida distintos de cero cuando hay errores y mensajes diagnósticos a `stderr`.
- Rutas relativas a la raíz del repositorio; no hardcodear rutas de usuario.
- Los comandos se declaran en reglas y entornos, no se copian en scripts ad hoc sin registro.
- Cada regla declara `input`, `output`, `log`, `threads`, `resources` y `conda` cuando aplique.
- Los datos derivados van a `results/`; los archivos públicos sin modificar van a `data/`.
- No subir FASTQ, BAM, VCF grandes, caches de Conda ni datos de origen al repositorio Git.

## 6. Configuración inicial

Ejemplo de `config/config.yaml`:

```yaml
project:
  name: fastq-to-gwas
  reference_assembly: GCF_000146045.2
  n_nuclear_chromosomes: 16

samples:
  manifest: config/samples.tsv
  mapping: config/sample_id_mapping.tsv
  pilot_n: 2
  target_n: 10

reference:
  fasta: data/reference/s288c.fa
  gff3: data/reference/s288c.gff3

fastp:
  qualified_quality_phred: 20
  length_required: 50
  detect_adapter_for_pe: true

variants:
  min_mapq: 20
  min_baseq: 20
  min_dp: 5
  min_gq: 20
  min_qual: 30
  max_missing: 0.10

population:
  plink_prefix: data/published_variants/1011GWASMatrix
  min_maf: 0.05
  max_sample_missing: 0.10
  max_variant_missing: 0.10
  pca_components: 10
  pca_covariates_gwas: 3

gwas:
  phenotype_column: stress_growth
  alpha: 0.05
  method: plink2_glm_linear_with_pcs
```

Mantener este archivo en Git, pero registrar en el reporte cualquier cambio de valores.

## 7. Snakemake: configuración y DAG progresivo

### 7.1 `Snakefile` mínimo

```snakemake
import pandas as pd

configfile: "config/config.yaml"
sample_table = pd.read_csv(
    config["samples"]["manifest"], sep="\t", dtype=str
).set_index("sample_id", verify_integrity=True)
SAMPLES = sample_table.index.tolist()

def read_group_for(sample):
    row = sample_table.loc[sample]
    return (r"@RG\tID:" + row["run_accession"] +
            r"\tSM:" + sample + r"\tPL:" + row["platform"])

include: "workflow/rules/samples.smk"
include: "workflow/rules/fastq.smk"
include: "workflow/rules/reference.smk"
include: "workflow/rules/alignment.smk"
include: "workflow/rules/variants.smk"
include: "workflow/rules/population.smk"
include: "workflow/rules/report.smk"

rule all:
    input:
        expand("results/qc/fastp/{sample}.fastp.html", sample=SAMPLES),
        expand("results/alignment/{sample}.bam.bai", sample=SAMPLES),
        "results/variants/variants.filtered.vcf.gz.tbi",
        "results/annotation/variant_annotations.tsv",
        "results/population/pca.eigenvec",
        "results/figures/manhattan.png",
        "results/figures/qq.png",
        "results/report/final_summary.md"
```

El resultado de `--glm` debe ser dependencia de `report_results`; no fijar a mano el sufijo del `.glm.linear`, porque el nombre puede depender del identificador fenotípico y de la versión/opciones de PLINK 2. El `sample_table` y la función `read_group_for()` son parte del contexto Python del Snakefile y pueden reutilizarse en las reglas incluidas.

### 7.2 Ejecución y DAG

```bash
# Validar sintaxis y mostrar reglas
snakemake --lint
snakemake --list

# Simular, sin ejecutar
snakemake --dry-run --cores 4

# Construir DAG del estado actual del workflow
snakemake --dag | dot -Tsvg > docs/dag_current.svg

# Ejecutar con entornos Conda declarados por regla
snakemake --cores 4 --use-conda --printshellcmds

# Volver a ejecutar solo lo necesario después de modificar una entrada
snakemake --cores 4 --use-conda
```

Guardar tres snapshots de DAG:

- `docs/dag_day1.svg`: reglas de preparación, descarga, referencia, QC, alineamiento y BAM.
- `docs/dag_day2.svg`: agrega variant calling, filtrado y anotación.
- `docs/dag_day3.svg`: agrega genotipos publicados, QC poblacional, PCA, matching, GWAS y reporte.

Para generar el DAG completo al final, ejecutar `snakemake --dag | dot -Tsvg > docs/dag_day3.svg`. Para conservar estados previos, copiar el DAG al cierre de cada jornada.

## 8. Requerimientos del software

### 8.1 Funcionales

| ID | Requerimiento | Criterio de aceptación |
|---|---|---|
| RF-01 | Leer manifiesto de muestras paired-end | Rechaza R1/R2 faltantes y IDs duplicados |
| RF-02 | Registrar procedencia de cada archivo | Accesión, URL, MD5 y tamaño en metadatos |
| RF-03 | Ejecutar fastp por muestra | FASTQ de salida y HTML/JSON válidos |
| RF-04 | Preparar referencia | Índice BWA y FAI asociados al FASTA seleccionado |
| RF-05 | Alinear y procesar BAM | BAM ordenado e indexado con read group `SM` correcto |
| RF-06 | Generar VCF multimuestreo | Header contiene exactamente las muestras procesadas |
| RF-07 | Filtrar genotipos y variantes | Filtros configurables, estadísticas antes/después |
| RF-08 | Anotar variantes | Salida VCF SnpEff y tabla de consecuencias |
| RF-09 | Preparar matriz publicada | BED/BIM/FAM o PGEN/PSAM validados |
| RF-10 | Emparejar genotipos y fenotipos | Une por clave y reporta exclusiones; no por orden |
| RF-11 | Ejecutar PCA | Produce eigenvec/eigenval y metadatos de parámetros |
| RF-12 | Ejecutar GWAS cuantitativo | Tabla con N, BETA, SE y P por variante |
| RF-13 | Generar seis visualizaciones | PNG/PDF con ejes, leyenda, umbral y datos fuente |
| RF-14 | Generar reportes y DAG | Archivos versionados en `docs/` y `results/report/` |

### 8.2 No funcionales

- **Reproducibilidad:** versiones de software, parámetros, accesiones y checksums registrados.
- **Modularidad:** cada regla debe poder ejecutarse de manera aislada con sus entradas.
- **Trazabilidad:** conservar logs y reportes HTML/JSON.
- **Portabilidad:** no depender de rutas absolutas ni de una estación específica.
- **Robustez:** detener el pipeline con errores explícitos si faltan entradas o las muestras no coinciden.
- **Eficiencia:** usar límites de CPU/RAM y paralelización por muestra donde aplique.
- **Integridad:** verificar MD5 de FASTQ descargados y no sobrescribir datos de origen.
- **Mantenibilidad:** código documentado, formato uniforme y pruebas automatizadas.
- **Seguridad:** no ejecutar scripts remotos sin revisión; no almacenar credenciales en config ni Git.

## 9. Esquema de pruebas

### 9.1 Pruebas unitarias

- `validate_manifest.py`: IDs únicos, R1/R2 presentes, extensión válida, ploidía permitida.
- `match_samples.py`: prueba de unión uno-a-uno, IDs sin match, duplicados, fenotipos faltantes.
- `plot_results.py`: p-valores finitos, coordenadas válidas, umbral Bonferroni y salida de imagen.
- Reglas críticas: utilizar FASTQ/FASTA/VCF pequeños de prueba, no archivos poblacionales completos.

Comandos:

```bash
pytest -q tests/unit
snakemake --lint
```

Ejemplo de prueba unitaria de la validación del manifest (`tests/unit/test_manifest.py`):

```python
import pandas as pd
import pytest

REQUIRED = ["sample_id", "run_accession", "fastq_1", "fastq_2",
            "library_layout", "platform", "ploidy", "is_euploid"]

def test_manifest_rejects_duplicate_sample_ids(tmp_path):
    rows = [
        ["A", "ERR1", "a_R1.fq.gz", "a_R2.fq.gz", "PAIRED", "ILLUMINA", "2", "true"],
        ["A", "ERR2", "b_R1.fq.gz", "b_R2.fq.gz", "PAIRED", "ILLUMINA", "2", "true"],
    ]
    path = tmp_path / "samples.tsv"
    pd.DataFrame(rows, columns=REQUIRED).to_csv(path, sep="\t", index=False)
    df = pd.read_csv(path, sep="\t", dtype=str)
    assert df["sample_id"].duplicated().any()

def test_manifest_has_both_mates():
    row = {"fastq_1": "R1.fastq.gz", "fastq_2": "R2.fastq.gz"}
    assert row["fastq_1"] and row["fastq_2"]
```

En el proyecto final, las pruebas deben llamar la misma función de validación que usa `validate_manifest.py` (extraerla a una función importable); la segunda prueba anterior es solo un ejemplo mínimo de contrato y debe evolucionar a comprobaciones de archivos existentes y paired-read counts.

Snakemake puede generar pruebas de regla después de una ejecución exitosa con datos pequeños:

```bash
snakemake --generate-unit-tests
pytest .tests/unit/
```

No se deben generar unit tests con los FASTQ reales grandes. La documentación oficial recomienda fixtures pequeños y casos de integración por separado.

### 9.2 Pruebas de integración

1. Seleccionar dos muestras piloto.
2. Descargar y verificar FASTQ.
3. Ejecutar fastp, BWA y SAMtools.
4. Generar VCF conjunto y comprobar las dos muestras.
5. Anotar un VCF diminuto de control antes de ejecutar todo el VCF.
6. Procesar un subconjunto de 20–50 muestras del dataset poblacional para probar PLINK/PCA/GWAS.
7. Ejecutar la matriz completa solo cuando la integración esté validada.

### 9.3 Criterios de calidad del dato

- FASTQ: `gzip -t`, MD5 coincide, ambos mates tienen el mismo número de reads.
- BAM: `samtools quickcheck`, `samtools index`, `samtools flagstat`; revisar mapping rate y cobertura, no imponer umbral universal sin valorar divergencia y calidad.
- VCF: `bcftools view -h`, `bcftools index -n`, `bcftools stats`; nombres de muestra coinciden con el manifest.
- Anotación: ensamblaje, nombres de contigs y coordenadas coinciden entre FASTA, GFF3 y VCF.
- Matching: cero IDs ambiguos, duplicados resueltos y tabla de excluidos completa.
- PCA: no usar SNPs monomórficos o de MAF extremadamente bajo; realizar LD pruning y revisar outliers/batch effects.
- GWAS: verificar número de individuos por prueba y que el fenotipo sea cuantitativo; distinguir valores faltantes de ceros.
- Gráficas: reproducibles desde tablas, con ejes, n, leyenda y umbral identificado.

## 10. Bootstrap del repositorio con PowerShell

El archivo `scripts/Initialize-Project.ps1` incluido con este paquete crea carpetas y archivos base. Desde PowerShell:

```powershell
Set-ExecutionPolicy -Scope Process -ExecutionPolicy Bypass
.\scripts\Initialize-Project.ps1 -ProjectRoot "$HOME\fastq-to-gwas"
```

El script prepara el scaffolding, copia las nueve guías desde `../docs` si se ejecuta desde el paquete completo y conserva una copia de sí mismo. No instala WSL2, Conda, BWA/SAMtools/BCFtools ni ejecuta el análisis en Windows. El workflow se ejecuta desde Ubuntu/WSL2. Copiar o clonar el repositorio dentro del filesystem Linux antes de procesar datos grandes.

Después, en WSL:

```bash
cd ~/fastq-to-gwas
mamba env create -n yeast-workflow -f environments/workflow.yaml
conda activate yeast-workflow
snakemake --dry-run --cores 4
```

El script PowerShell crea `environments/workflow.yaml` con dependencias de desarrollo iniciales. Los entornos bioinformáticos por regla se crearán desde los YAML incluidos en `environments/`.

## 11. Plan de tres días

| Día | Alcance | Criterio de cierre |
|---|---|---|
| 1 | Datos, manifest, referencia, QC, alineamiento y BAM | 2 muestras piloto terminan; luego ampliar a 10 |
| 2 | BCFtools, filtros, SnpEff | VCF multimuestreo filtrado y anotado; estadísticas guardadas |
| 3 | Matriz publicada, QC, PCA, matching, GWAS y gráficas | GWAS poblacional reproducible y seis visualizaciones |

Los tiempos de descarga y cómputo son variables. Si el plazo es estricto, se debe suministrar previamente la tabla de IDs y una selección de 2–10 muestras ya revisada. No se debe omitir la validación de identidad para ahorrar tiempo.

## 12. Referencias oficiales

- Snakemake — configuración: <https://snakemake.readthedocs.io/en/stable/snakefiles/configuration.html>
- Snakemake — pruebas unitarias: <https://snakemake.readthedocs.io/en/stable/snakefiles/testing.html>
- Snakemake — CLI: <https://snakemake.readthedocs.io/en/stable/executing/cli.html>
- NCBI Datasets CLI: <https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/command-line/datasets/download/genome/>
- Peter et al. (2018), *Genome evolution across 1,011 Saccharomyces cerevisiae isolates*: <https://doi.org/10.1038/s41586-018-0030-5>
