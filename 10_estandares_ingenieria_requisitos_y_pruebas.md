# Documento 10 — Estándares de ingeniería, requisitos y aseguramiento de calidad

**Proyecto:** *From FASTQ to GWAS: A Lightweight Automated Bioinformatics Pipeline*  
**Organismo:** *Saccharomyces cerevisiae*  
**Alcance:** documento transversal para complementar las guías 01–09.  
**Workflow de referencia:** Snakemake 9.x en Linux/WSL2. Nextflow puede sustituirlo, conservando los contratos de entrada/salida y la estrategia de pruebas.

---

## 1. Resultado de la revisión de las nueve guías

Las guías originales sí contienen una base para los temas solicitados, pero no todos tienen el mismo nivel de detalle ni están completamente convertidos en criterios verificables.

| Tema | Estado en las guías 01–09 | Ampliación de este documento |
|---|---|---|
| Convenciones de código y datos | Cubiertas en el documento 01, principalmente como reglas generales | Se concretan nombres, estructura de módulos, interfaces, errores, logs y revisión de cambios |
| Necesidades y arquitectura | Arquitectura lógica, componentes, carpetas y recursos descritos | Se definen límites entre ramas, contratos de datos y dependencias entre componentes |
| Requisitos funcionales | Tabla RF-01 a RF-14 en el documento 01 | Se agregan criterios de aceptación verificables y trazabilidad |
| Requisitos no funcionales | Enumerados en el documento 01 | Se convierten en objetivos medibles y evidencias |
| Aseguramiento de calidad | Hay controles por FASTQ, BAM, VCF, matching, PCA y GWAS | Se normalizan las puertas de calidad y la decisión de continuar/detener |
| Pruebas unitarias | Hay propuestas y un ejemplo inicial en el documento 01; las guías 05–08 incluyen verificaciones locales | Se especifican casos, fixtures, código de prueba y comandos de ejecución |
| Pruebas de integración y aceptación | Esquema general en el documento 01 | Se agrega matriz de pruebas por módulo y criterios de cierre |

**Conclusión de la auditoría:** no hace falta cambiar el alcance científico del proyecto, pero las pruebas unitarias y la trazabilidad de requisitos necesitaban mayor precisión. Este documento es la referencia transversal para cerrar esos vacíos. El ejemplo de prueba de manifiesto del documento 01 debe considerarse ilustrativo: no sustituye pruebas que llamen a las mismas funciones utilizadas por el programa real.

## 2. Alcance técnico que debe mantenerse

El proyecto tiene dos ramas que comparten procedencia y metadatos, pero no deben mezclarse como si fueran un único conjunto de muestras/genotipos:

1. **Rama A — FASTQ a variantes:** seleccionar 2 muestras para la prueba inicial y ampliar hasta unas 10 si el tiempo y el almacenamiento lo permiten. Ejecutar descarga, fastp, BWA, SAMtools, BCFtools y SnpEff.
2. **Rama B — GWAS poblacional:** partir de la matriz de genotipos publicada, aplicar QC, calcular PCA, integrar el fenotipo mediante identificadores verificados y ejecutar GWAS.

El GWAS poblacional es el análisis principal. Un GWAS con las diez muestras de la rama A solo puede presentarse como demostración técnica/exploratoria, no como evidencia confirmatoria. La matriz publicada incluye marcadores que deben distinguirse por tipo; si el análisis se define como GWAS de SNPs, excluir o separar CNV y otros marcadores que no sean SNPs bialélicos.

No unir VCF de la rama A con BED/BIM/FAM de la rama B por concatenación. No asumir que las muestras son idénticas, que la ploidía es uniforme o que los identificadores coinciden entre ENA, fenotipos y matriz publicada. La tabla de mapeo documentada en la guía 02 es la fuente autorizada para la integración.

## 3. Arquitectura general del sistema

### 3.1 Vista por capas

```mermaid
flowchart TB
    subgraph IN[Entradas y metadatos]
      ENA[ENA: accesiones y FASTQ]
      REF[Referencia S288C: FASTA y GFF3]
      PHENO[Matriz fenotípica]
      PUB[Matriz genotípica publicada]
      MAP[Manifiesto y tabla de correspondencia]
    end

    subgraph ORCH[Orquestación]
      CFG[Configuración validada]
      WF[Snakemake: DAG, dependencias y recursos]
      ENV[Entornos Conda por regla]
    end

    subgraph A[Rama A: FASTQ a variantes]
      QC[fastp]
      ALN[BWA-MEM]
      BAM[SAMtools: BAM y métricas]
      VCF[BCFtools: VCF conjunto]
      ANN[SnpEff: anotación]
      QC --> ALN --> BAM --> VCF --> ANN
    end

    subgraph B[Rama B: GWAS poblacional]
      PQC[PLINK 2: QC]
      PCA[LD pruning y PCA]
      JOIN[Matching de IDs + fenotipo + PCs]
      GWAS[PLINK 2: --glm]
      PQC --> PCA --> JOIN --> GWAS
    end

    subgraph OUT[Salidas auditables]
      LOG[Logs, versiones y parámetros]
      RES[VCF, tablas y resultados]
      FIG[Seis visualizaciones y reporte]
    end

    ENA --> MAP
    PHENO --> MAP
    PUB --> PQC
    MAP --> CFG
    REF --> CFG
    CFG --> WF
    ENV --> WF
    WF --> QC
    WF --> PQC
    ANN --> RES
    GWAS --> RES --> FIG
    WF --> LOG
```

### 3.2 Responsabilidades por componente

| Componente | Responsabilidad | No debe hacer |
|---|---|---|
| `config/` | Parámetros, manifiestos e identificadores | Contener código ejecutable o rutas personales |
| `workflow/rules/` | Declarar dependencias, comandos, recursos y salidas | Implementar transformaciones complejas de tablas |
| `scripts/` | Validación, matching y visualización reutilizables | Ocultar pasos bioinformáticos no declarados al workflow |
| `environments/` | Declarar paquetes y versiones de cada proceso | Compartir un entorno gigante para todas las herramientas |
| `data/` | Guardar entradas descargadas y referencias | Ser usado como carpeta de resultados intermedios |
| `results/` | Guardar resultados reproducibles | Ser fuente manual de entrada de reglas posteriores sin contrato |
| `logs/` | Registrar salida estándar y errores de reglas | Sustituir los archivos de resultado |
| `tests/` | Fixtures pequeños, pruebas unitarias e integración | Contener datos personales o FASTQ poblacionales completos |

### 3.3 Contratos de datos entre etapas

| Etapa | Entrada | Salida mínima | Validación antes de avanzar |
|---|---|---|---|
| Selección de muestras | Metadatos ENA y suplemento | `samples.tsv`, `sample_id_mapping.tsv` | IDs únicos, accesiones reales, layout y ploidía documentados |
| Descarga | Accesiones y metadatos ENA | R1/R2 `.fastq.gz` y checksums | HTTP/descarga exitosa, `gzip -t`, MD5 y pares concordantes |
| fastp | FASTQ pareados | FASTQ limpios, HTML y JSON | Archivos no vacíos, JSON parseable y pares sincronizados |
| Alineamiento | FASTQ limpios y referencia indexada | BAM alineado | Read group `SM` igual al `sample_id` canónico |
| BAM | BAM sin ordenar | BAM ordenado/indexado, métricas | `samtools quickcheck`, índice utilizable y estadísticas |
| Variant calling | BAMs de una misma cohorte | VCF multimuestreo | Muestras y ploidías correctas; 16 cromosomas representados según referencia |
| Filtrado | VCF raw y FASTA | VCF filtrado/indexado | REF compatible, bialelia/SNP según alcance, missingness calculado |
| Anotación | VCF filtrado, base compatible | VCF anotado y tabla ANN | Ensamblaje/contigs y versión de base registrados |
| QC poblacional | BED/BIM/FAM o PGEN/PVAR/PSAM | Dataset poblacional filtrado | IDs, tipos de marcador y número de muestras inspeccionados |
| PCA | Dataset de SNPs QC | Eigenvec/eigenval | PCA y covariables corresponden al mismo conjunto e IDs |
| Matching | IDs, mapping, fenotipo, PCs | Cohorte final y excluidos | Unión uno-a-uno; ninguna asignación por posición de fila |
| GWAS | Genotipos, fenotipo y PCs | Tabla `--glm` | N, modelo, columnas y número de tests válidos documentados |
| Reporte | Resultados validados | 6 figuras y resumen | Figuras regenerables desde tablas y parámetros registrados |

## 4. Convenciones de código y repositorio

### 4.1 Convenciones de nombres

| Elemento | Convención | Ejemplo |
|---|---|---|
| Carpetas | `snake_case` o nombre estable establecido | `published_variants/` |
| Python | `snake_case` | `match_samples.py` |
| Funciones | verbo + objeto en `snake_case` | `validate_manifest()` |
| Clases | `PascalCase` | `SampleManifest` |
| Constantes | `UPPER_SNAKE_CASE` | `REQUIRED_COLUMNS` |
| Reglas Snakemake | nombres descriptivos en `snake_case` | `rule align_sample` |
| Parámetros YAML | `snake_case` | `max_missing` |
| Muestras | `canonical_id` estable, sin espacios | `YEAST_001` |
| Outputs | extensión y sufijo explícitos | `.bam.bai`, `.vcf.gz.tbi` |
| Pruebas | `test_*.py` y `test_*` | `test_manifest_rejects_duplicate_ids` |

### 4.2 Reglas Python

1. Usar Python 3.11 conforme al entorno base definido en la guía 01.
2. Escribir funciones pequeñas y con una sola responsabilidad.
3. Añadir type hints a funciones públicas y docstrings breves que indiquen propósito, parámetros, retorno y errores.
4. Usar `pathlib.Path` para rutas y `argparse` para CLI.
5. Leer identificadores como cadenas (`dtype=str`); no convertir IDs de muestras a números.
6. Validar entradas al inicio y fallar con mensajes que incluyan archivo, campo y causa.
7. En scripts CLI, enviar diagnósticos a `stderr` y terminar con código distinto de cero ante errores.
8. No capturar excepciones de forma silenciosa. Si se agrega contexto, volver a lanzar la excepción o terminar con error.
9. Mantener las funciones de lógica de datos importables; reservar `main()` para la interfaz CLI.
10. No codificar rutas locales, claves, tokens o nombres personales.

Ejemplo de estructura de un script:

```python
from __future__ import annotations

import argparse
from pathlib import Path
import sys


def validate_file(path: Path) -> None:
    """Comprueba que exista un archivo legible y no vacío."""
    if not path.is_file():
        raise FileNotFoundError(f"No existe el archivo: {path}")
    if path.stat().st_size == 0:
        raise ValueError(f"El archivo está vacío: {path}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    return parser


def main() -> int:
    args = build_parser().parse_args()
    try:
        validate_file(args.input)
    except (OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(f"OK: {args.input}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
```

### 4.3 Reglas Snakemake

- Una regla debe representar una transformación reproducible y tener `input`, `output`, `log` y `conda` declarados cuando aplique.
- Declarar `threads` y recursos de memoria/tiempo según el proceso; no asumir que cada regla puede usar todos los núcleos.
- Utilizar `shell:` para comandos externos pequeños y `script:`/`run:` solo cuando la lógica lo justifique.
- Usar `params` o `config` para umbrales; no repetir valores mágicos en varios archivos.
- No crear archivos de salida sin escribirlos realmente; no marcar como output un archivo que la herramienta no produce.
- Los directorios se crean con `directory()` cuando son el producto explícito de la regla; preferir declarar archivos concretos cuando sea posible.
- Registrar `log:` y conservar comandos mediante `--printshellcmds`.
- Evitar dependencias circulares y dos reglas que escriban el mismo archivo.
- La ruta de `conda:` en un archivo incluido `.smk` debe comprobarse respecto a la ubicación de ese archivo y el comportamiento de Snakemake; hacer un `--dry-run` en CI antes de dar por buena la ruta.

Ejemplo orientativo:

```python
rule fastp:
    input:
        r1=lambda wc: sample_table.loc[wc.sample, "fastq_1"],
        r2=lambda wc: sample_table.loc[wc.sample, "fastq_2"]
    output:
        r1="results/qc/fastp/{sample}_R1.clean.fastq.gz",
        r2="results/qc/fastp/{sample}_R2.clean.fastq.gz",
        html="results/qc/fastp/{sample}.fastp.html",
        json="results/qc/fastp/{sample}.fastp.json"
    log:
        "logs/fastp/{sample}.log"
    threads: 4
    conda:
        "../../environments/fastp.yaml"
    shell:
        r"""fastp --thread {threads} \
          --in1 {input.r1} --in2 {input.r2} \
          --out1 {output.r1} --out2 {output.r2} \
          --html {output.html} --json {output.json} \
          > {log} 2>&1"""
```

Este bloque ilustra el estilo de una regla; debe ajustarse a cómo se resuelven las rutas del entorno Conda en los archivos incluidos y validarse con `snakemake --lint` y `snakemake --dry-run`.

### 4.4 YAML, TSV y metadatos

- YAML: dos espacios por nivel, sin tabuladores; usar comillas para IDs que podrían interpretarse como números.
- TSV: UTF-8, encabezado obligatorio, tabulador como separador, sin celdas combinadas.
- IDs: quitar espacios externos y rechazar valores vacíos; no modificar el significado ni eliminar ceros iniciales.
- Fechas: ISO 8601 (`YYYY-MM-DD`).
- Rutas: relativas a la raíz del repositorio.
- Metadatos de procedencia: repositorio, accession, URL de origen, fecha de descarga, tamaño, checksum, versión y parámetros.

### 4.5 Revisión de cambios

Antes de integrar cambios:

```bash
git status --short
git diff --check
snakemake --lint
pytest -q tests/unit
```

Cada cambio a reglas debe acompañarse de una actualización de la prueba correspondiente y de la descripción de cambios en el README o bitácora. No versionar datos brutos grandes ni resultados regenerables.

## 5. Requerimientos de software

Los requisitos siguientes amplían RF-01–RF-14 del documento 01 y deben utilizarse como lista de aceptación del producto.

### 5.1 Requerimientos funcionales (RF)

| ID | Requerimiento | Criterio de aceptación / evidencia |
|---|---|---|
| RF-01 | Validar manifiesto y tabla de IDs | Rechaza columnas obligatorias ausentes, muestras duplicadas, IDs vacíos, layout no paired o ploidía no documentada |
| RF-02 | Descargar FASTQ por accession | Guarda URL/accesión, MD5/tamaño y valida gzip; permite reanudar o volver a descargar sin corromper la entrada |
| RF-03 | Preparar referencia S288C | FASTA, FAI, índices BWA y GFF3 disponibles; ensamblaje y checksum documentados |
| RF-04 | Ejecutar fastp por muestra | R1/R2 limpios, HTML y JSON; logs y parámetros preservados |
| RF-05 | Alinear lecturas | BAM contiene read group; `SM` corresponde exactamente al `sample_id` |
| RF-06 | Procesar BAM | BAM ordenado e indexado; duplicados/métricas tratados según protocolo documentado |
| RF-07 | Llamar variantes en conjunto | VCF contiene solo muestras previstas y ploidía definida por evidencia |
| RF-08 | Normalizar y filtrar variantes | REF validado, genotipos low-quality como missing, filtros registrados y estadísticas before/after |
| RF-09 | Anotar variantes | Anotación compatible con ensamblaje; produce VCF anotado y tabla de consecuencias |
| RF-10 | Preparar genotipos publicados | Formato de entrada validado; tipos de marcador identificados y SNPs separados de CNV si el análisis es SNP-only |
| RF-11 | Calcular QC y PCA | Produce matriz/archivos QC, LD pruning, eigenvec/eigenval y parámetros |
| RF-12 | Integrar cohortes | Matching por claves explícitas; genera matched/excluded/unmapped y falla en ambigüedad |
| RF-13 | Ejecutar GWAS cuantitativo | Produce estadísticas BETA, SE, P y N; incluye PCs seleccionadas y parámetros del modelo |
| RF-14 | Corregir multiplicidad | Bonferroni calculado con el número real de pruebas válidas; umbral incluido en los resultados |
| RF-15 | Generar visualizaciones | Crea las seis figuras especificadas en la guía 09 con ejes, unidades, cohortes y umbrales |
| RF-16 | Generar reporte y DAG | Reporte, versiones, parámetros y DAGs progresivos conservados |
| RF-17 | Permitir ejecución parcial | Se puede solicitar un objetivo del DAG sin ejecutar etapas no dependientes |
| RF-18 | Reanudar ejecución | Si una entrada y sus parámetros no cambian, Snakemake reutiliza salidas válidas; si cambian, recalcula dependencias |

### 5.2 Requerimientos no funcionales (RNF)

| ID | Categoría | Requerimiento | Verificación |
|---|---|---|---|
| RNF-01 | Reproducibilidad | Registrar versiones, parámetros, accesiones y checksums | `software_versions.txt`, config, provenance TSV y logs |
| RNF-02 | Portabilidad | Ejecutar en Linux/WSL2 sin rutas absolutas de usuario | Clonar el proyecto en otra ruta y ejecutar dry-run |
| RNF-03 | Mantenibilidad | Separar reglas, scripts, configs y entornos | Revisión de estructura y `snakemake --lint` |
| RNF-04 | Trazabilidad | Cada output debe poder asociarse a entradas, versión y comando | Logs, trace/benchmark, metadatos y README |
| RNF-05 | Integridad | No avanzar con archivo truncado, vacío o checksum incorrecto | Pruebas negativas de FASTQ, BAM y VCF |
| RNF-06 | Robustez | Errores explícitos y terminación no exitosa ante entrada inválida | Pruebas CLI y tests de reglas |
| RNF-07 | Eficiencia | Paralelizar por muestra y respetar CPU/RAM disponibles | Ejecución con `--cores` y `resources`; benchmark |
| RNF-08 | Seguridad | No guardar secretos ni ejecutar scripts descargados sin inspección | Revisión Git y verificación de scripts externos |
| RNF-09 | Usabilidad | README con instalación, configuración, ejecución y resolución de errores comunes | Revisión por alguien distinto del autor |
| RNF-10 | Reproducibilidad estadística | Cohorte, PCs, fenotipo, modelo, filtros y corrección múltiple documentados | Reporte de GWAS con archivos auxiliares |
| RNF-11 | Calidad de código | Funciones importables, tipos/documentación y pruebas automáticas | Pytest y revisión de código |
| RNF-12 | Gestión de datos | Datos grandes no versionados en Git; los originales no se modifican | `.gitignore` y revisión del repositorio |

### 5.3 Recursos mínimos y limitaciones

| Recurso | Línea base del proyecto | Control |
|---|---|---|
| CPU | 4 núcleos mínimo práctico; 4–8 recomendados | Snakemake `--cores` y `threads` por regla |
| RAM | 8 GB como mínimo de trabajo; 16 GB recomendados | Establecer `resources.mem_mb` si se implementa |
| Almacenamiento | Reservar inicialmente 30–60 GB; puede requerirse más | Medir tamaño/espacio antes de descargar |
| GPU | No requerida | No aplica |
| SO | Linux o WSL2 Ubuntu | Ejecutar comandos de bioinformática dentro de WSL/Linux |
| Red | Descarga ENA/NCBI/portal del estudio | Checksums y reintentos controlados |

El uso de 30–60 GB es una estimación de planificación, no una garantía. Antes de descargar la matriz publicada o los FASTQ se deben consultar tamaños reales.

## 6. Plan de aseguramiento de calidad (QA)

La calidad se comprueba en cada frontera de datos. Una salida no se considera aceptada solo porque el comando terminó con código cero.

### 6.1 Puertas de calidad por etapa

| Puerta | Checks automáticos | Criterio para continuar | Acción ante fallo |
|---|---|---|---|
| QG-01 Manifest | columnas, IDs únicos, R1/R2, layout, ploidía | Todas las muestras seleccionadas son válidas | Detener antes de descargar y corregir manifest |
| QG-02 FASTQ | tamaño > 0, `gzip -t`, checksum, conteo de reads | Ambos mates válidos y número de pares concordante | Re-descargar o excluir con justificación |
| QG-03 fastp | JSON parseable, salidas presentes, reads retenidos | No existe truncamiento; métricas revisadas | Revisar parámetros/entrada; no imponer corte universal sin evaluación |
| QG-04 Referencia | checksum, contigs, índices | FASTA y GFF3 son del mismo ensamblaje y nomenclatura compatible | Detener; corregir referencia o anotación |
| QG-05 BAM | `samtools quickcheck`, index, flagstat, read groups | BAM íntegro y `SM` correcto | Corregir alineamiento/RG o excluir muestra con registro |
| QG-06 VCF | header, index, samples, REF, ploidía, contigs | Muestras esperadas; llamadas y missingness plausibles | Detener variant calling y revisar BAM/ploidía |
| QG-07 Filtrado | SNP bialélico, QUAL/DP/GQ/missingness | Umbrales configurados aplicados en orden correcto | Revisar filtros; no convertir baja calidad en 0/0 |
| QG-08 Anotación | build, contigs, database version, ANN | Variantes anotadas contra referencia compatible | Reconstruir/seleccionar base correcta |
| QG-09 Genotipos poblacionales | formato, IDs, tipo de marcador, allele coding | SNPs separados de CNV para la rama SNP-only | Revisar documentación y excluir marcadores no compatibles |
| QG-10 PCA | LD pruning, missingness, MAF, orden/IDs | PCs pertenecen a la cohorte usada; no hay muestras cruzadas | Recalcular PCA y matching |
| QG-11 Matching | unicidad, joins 1:1, missing phenotype/PCs | Cohorte final no vacía; exclusiones documentadas | Detener GWAS y corregir mapping/cohortes |
| QG-12 GWAS | N, BETA, SE, P, tests, PCs | Resultados válidos, N reportado y modelo reproducible | No interpretar; revisar entrada/modelo |
| QG-13 Reporte | figuras desde tablas, ejes, umbral, n, unidades | Seis figuras y tablas concuerdan con archivos fuente | Regenerar figuras y reporte |

### 6.2 Comandos de control recomendados

```bash
# FASTQ
for f in data/raw/fastq/*.fastq.gz; do
  test -s "$f" && gzip -t "$f" || exit 1
done

# BAM
samtools quickcheck results/alignment/YEAST_001.bam
samtools index -c results/alignment/YEAST_001.bam
samtools flagstat results/alignment/YEAST_001.bam

# VCF
bcftools view -h results/variants/variants.filtered.vcf.gz >/dev/null
bcftools index -n results/variants/variants.filtered.vcf.gz
bcftools stats results/variants/variants.filtered.vcf.gz \
  > results/variants/variants.filtered.stats.txt
bcftools query -l results/variants/variants.filtered.vcf.gz

# PLINK (ajustar --pfile/--bfile al formato real)
plink2 --bfile data/published_variants/1011GWASMatrix --freq counts --out results/population/marker_counts
```

### 6.3 Reglas para interpretar métricas

- No imponer mapping rate, profundidad o porcentaje de lecturas retenidas universales sin considerar la divergencia de cada cepa respecto a S288C, la calidad de la biblioteca y la cobertura esperada.
- Un genotipo que no cumpla DP/GQ se convierte en missing antes del filtro de missingness; no debe convertirse en `0/0`.
- La ploidía se deriva de la evidencia del aislado y debe ser consistente en llamada de variantes y análisis posterior. No utilizar `--ploidy 2` de forma global solo por conveniencia si el conjunto contiene ploidías distintas.
- PCA y GWAS deben utilizar el mismo conjunto de muestras o documentar exactamente las exclusiones y el subconjunto de PCs.
- Para un GWAS SNP-only, separar CNV y otros tipos de marcadores antes de PCA/GWAS. Conservar el inventario original para trazabilidad.
- La ausencia de SNPs significativos no implica que el pipeline haya fallado. La calidad del proceso se evalúa por integridad y reproducibilidad, no por obtener un resultado biológico positivo.

## 7. Estrategia de pruebas

### 7.1 Niveles de prueba

| Nivel | Qué se prueba | Herramientas | Frecuencia |
|---|---|---|---|
| Unitarias | Funciones Python puras, validadores, transformaciones y cálculos | `pytest` | Cada cambio de código |
| Contrato de datos | Headers, columnas, formatos, tipos, IDs y salidas | `pytest`, `pandas`, herramientas bioinformáticas | Cada módulo |
| Regla/workflow | Entradas/salidas, rutas, entornos, DAG, ejecución parcial | Snakemake `--lint`, `--dry-run`, rule tests | Al modificar reglas |
| Integración | Cadena de herramientas con fixtures pequeños | Snakemake, fastp, BWA, SAMtools, BCFtools, PLINK 2 | Por etapa y antes de ampliar a datos completos |
| Sistema/aceptación | Pipeline completo desde datos preparados hasta reporte | Snakemake + checklist | Al cierre del proyecto |
| Regresión | Evitar cambios inesperados en conteos, columnas y reportes | snapshots/tablas de referencia | Antes de entrega |
| Rendimiento | CPU, RAM, espacio, duración | Snakemake `benchmark:` / `--benchmark-repeats` | En piloto y al ampliar |

### 7.2 Estructura de pruebas

```text
tests/
├── conftest.py
├── unit/
│   ├── test_contracts.py
│   ├── test_manifest.py
│   ├── test_sample_mapping.py
│   ├── test_match_samples.py
│   ├── test_gwas_statistics.py
│   └── test_plot_inputs.py
├── integration/
│   ├── test_fastq_to_bam.sh
│   ├── test_bam_to_vcf.sh
│   ├── test_vcf_annotation.sh
│   ├── test_population_pca.sh
│   └── test_gwas_report.sh
└── data_tiny/
    ├── manifest_valid.tsv
    ├── manifest_duplicate.tsv
    ├── mapping_valid.tsv
    ├── phenotypes_valid.tsv
    ├── genotype_ids_valid.tsv
    ├── tiny_reference.fa
    ├── tiny_reference.gff3
    ├── tiny_R1.fastq.gz
    ├── tiny_R2.fastq.gz
    └── tiny_variants.vcf
```

Los fixtures deben ser pequeños y sintéticos o redistribuibles. Nunca usar FASTQ de decenas de GB como prueba unitaria.

### 7.3 Matriz de pruebas unitarias

| ID | Función/área | Caso | Resultado esperado |
|---|---|---|---|
| UT-01 | Manifest | Columnas obligatorias ausentes | Lanza error identificando las columnas |
| UT-02 | Manifest | `sample_id` duplicado | Falla antes del workflow |
| UT-03 | Manifest | R1 o R2 vacío | Falla indicando muestra/campo |
| UT-04 | Manifest | Layout single-end en pipeline paired-end | Falla con mensaje explícito |
| UT-05 | Mapping | ID con espacios exteriores | Se normaliza de forma determinista o se rechaza según política |
| UT-06 | Mapping | `published_id` duplicado | Falla por ambigüedad |
| UT-07 | Matching | Unión genotipo→mapping→fenotipo válida | Cohorte correcta, cardinalidad 1:1 |
| UT-08 | Matching | Genotipo sin mapping | Aparece en `unmapped_genotypes.tsv` |
| UT-09 | Matching | Fenotipo NA/no numérico | Muestra excluida, nunca convertida a cero |
| UT-10 | Matching | PCA no contiene IID | Muestra en reporte de exclusión o falla según política |
| UT-11 | Variantes | Genotipo low-DP/GQ | Genotipo en missing; no `0/0` |
| UT-12 | Estadística | M=1 en Bonferroni | Umbral igual a 0.05 |
| UT-13 | Estadística | P=0 o NA | No produce infinito no controlado; filas invalidadas se reportan |
| UT-14 | Plot | Tabla sin filas válidas | Falla con mensaje útil, no produce figura vacía como éxito |
| UT-15 | Plot | Datos válidos | Imagen generada con tamaño > 0 y ejes esperados |

### 7.4 Ejemplo de módulo de contratos importable

Para evitar pruebas que solo comprueban la lógica de la propia prueba, extraer validadores reutilizables a `scripts/lib/contracts.py` y llamar a esas funciones desde el CLI y los tests.

```python
from __future__ import annotations

from collections import Counter
from collections.abc import Iterable


def require_columns(columns: Iterable[str], required: set[str]) -> None:
    """Falla si el conjunto de columnas no incluye las obligatorias."""
    missing = required - set(columns)
    if missing:
        raise ValueError(f"Faltan columnas obligatorias: {sorted(missing)}")


def normalize_id(value: object) -> str:
    """Convierte un ID a texto y elimina espacios externos; rechaza vacío/NA."""
    if value is None:
        raise ValueError("Identificador vacío")
    normalized = str(value).strip()
    if not normalized or normalized.lower() in {"nan", "none", "na"}:
        raise ValueError("Identificador vacío o missing")
    return normalized


def require_unique(values: Iterable[str], field_name: str) -> None:
    """Comprueba que todos los valores sean únicos y no vacíos."""
    normalized = [normalize_id(value) for value in values]
    duplicates = sorted(value for value, count in Counter(normalized).items() if count > 1)
    if duplicates:
        raise ValueError(f"{field_name} contiene duplicados: {duplicates[:10]}")
```

Para tablas grandes, reemplazar la búsqueda cuadrática de duplicados por `pandas.Series.duplicated()` o un `Counter`; el ejemplo prioriza claridad didáctica.

### 7.5 Ejemplo de pruebas unitarias reales

Crear `tests/unit/test_contracts.py`:

```python
import pytest

from scripts.lib.contracts import normalize_id, require_columns, require_unique


def test_require_columns_accepts_complete_header():
    require_columns(["sample_id", "fastq_1", "fastq_2"],
                    {"sample_id", "fastq_1", "fastq_2"})


def test_require_columns_reports_missing_fields():
    with pytest.raises(ValueError, match="fastq_2"):
        require_columns(["sample_id", "fastq_1"],
                        {"sample_id", "fastq_1", "fastq_2"})


def test_normalize_id_strips_outer_whitespace():
    assert normalize_id("  YEAST_001  ") == "YEAST_001"


@pytest.mark.parametrize("value", [None, "", "   ", "NA", "nan"])
def test_normalize_id_rejects_missing(value):
    with pytest.raises(ValueError):
        normalize_id(value)


def test_require_unique_accepts_distinct_ids():
    require_unique(["YEAST_001", "YEAST_002"], "sample_id")


def test_require_unique_rejects_duplicates():
    with pytest.raises(ValueError, match="sample_id"):
        require_unique(["YEAST_001", "YEAST_001"], "sample_id")
```

Ejecutar:

```bash
python -m pytest -q tests/unit/test_contracts.py
```


### 7.6 Prueba unitaria del matching

La lógica de matching debe poder invocarse como función Python sin arrancar el CLI. Como mínimo, probar los siguientes comportamientos:

```python
import pandas as pd
import pytest


def test_matching_uses_ids_not_row_order():
    genotype_ids = pd.DataFrame({"published_id": ["P2", "P1"]})
    mapping = pd.DataFrame({
        "published_id": ["P1", "P2"],
        "canonical_id": ["YEAST_001", "YEAST_002"],
        "phenotype_id": ["PH1", "PH2"],
    })
    phenotypes = pd.DataFrame({
        "phenotype_id": ["PH1", "PH2"],
        "stress_growth": [0.8, 0.2],
    })

    mapped = genotype_ids.merge(mapping, on="published_id", validate="one_to_one")
    result = mapped.merge(phenotypes, on="phenotype_id", validate="one_to_one")

    values = dict(zip(result["canonical_id"], result["stress_growth"]))
    assert values == {"YEAST_002": 0.2, "YEAST_001": 0.8}


def test_matching_rejects_duplicate_mapping_key():
    genotypes = pd.DataFrame({"published_id": ["P1"]})
    mapping = pd.DataFrame({
        "published_id": ["P1", "P1"],
        "canonical_id": ["YEAST_001", "YEAST_002"],
    })
    with pytest.raises(pd.errors.MergeError):
        genotypes.merge(mapping, on="published_id", validate="one_to_one")
```

Para la implementación definitiva, mover el `merge` a una función como `build_cohort()` y hacer que el script `match_samples.py` y el test llamen a esa misma función. El ejemplo prueba explícitamente que el matching no depende del orden de las filas.

### 7.7 Pruebas de integración por cadena

| ID | Entrada pequeña | Cadena que se ejecuta | Evidencia |
|---|---|---|---|
| IT-01 | 2 pares FASTQ y tiny reference | fastp → BWA → SAMtools | BAM, BAI, flagstat y read groups |
| IT-02 | 2 BAM de prueba | BCFtools mpileup/call | VCF con dos muestras en header |
| IT-03 | tiny VCF + FASTA/GFF3/db SnpEff de prueba | norm/filter → SnpEff | VCF indexado y ANN parseable |
| IT-04 | BED/BIM/FAM de pocas muestras | PLINK QC → prune → PCA | archivos PCA y lista de IDs |
| IT-05 | IDs, mapping, fenotipo y PCs pequeños | matching | matched/excluded/unmapped sin duplicados |
| IT-06 | mini dataset con fenotipo cuantitativo | `plink2 --glm` | `.glm.linear` con P/BETA/SE/N |
| IT-07 | tabla GWAS de juguete | plots/report | seis figuras no vacías y reporte |

### 7.8 Pruebas de sistema y aceptación final

Ejecutar de forma secuencial:

```bash
# 1. Código y configuración
python -m pytest -q tests/unit
snakemake --lint
snakemake --dry-run --cores 4

# 2. Workflow de prueba (objetivos pequeños declarados para fixtures)
snakemake --cores 2 --use-conda --printshellcmds --rerun-incomplete

# 3. Revisar productos y formatos
find results -type f -size 0 -print
find logs -type f -size 0 -print

# 4. DAG y registro
snakemake --dag | dot -Tsvg > docs/dag_day3.svg
```

No utilizar `find ... -size 0` como único criterio: algunos archivos auxiliares legítimos podrían estar vacíos; revisar cada caso. Antes de correr el dataset completo, ejecutar las cadenas IT-01 a IT-07 y un piloto de dos muestras.

### 7.9 Criterios de aceptación del producto

El proyecto queda aceptado cuando se cumplen todos los puntos obligatorios:

- [ ] Repositorio reproducible con README, configuración, entornos y versiones.
- [ ] Manifiesto y mapping verificados con accesiones reales.
- [ ] Dos muestras piloto pasan FASTQ → BAM; después se amplía a diez si el recurso lo permite.
- [ ] BAMs íntegros y read groups correctos.
- [ ] VCF multimuestreo contiene las muestras previstas y ploidía correctamente documentada.
- [ ] VCF filtrado, indexado y anotado; filtros y conteos registrados.
- [ ] Genotipos publicados validados, tipos de marcador identificados y SNPs separados de CNV cuando proceda.
- [ ] PCA calculado para la cohorte declarada.
- [ ] Matching por identificadores con reportes de excluidos y sin ambigüedades.
- [ ] GWAS ejecutado sobre el conjunto poblacional adecuado; N y covariables documentados.
- [ ] Corrección Bonferroni basada en los tests válidos efectivamente realizados.
- [ ] Seis visualizaciones y reporte reproducibles desde tablas guardadas.
- [ ] Tres DAGs progresivos conservados.
- [ ] Pruebas unitarias e integración ejecutadas sin fallos no justificados.

## 8. Comandos de calidad y mantenimiento

Instalar dependencias de desarrollo en el entorno de workflow conforme a `environments/workflow.yaml`. Como mínimo, mantener `pytest`, `pandas`, `pyyaml` y Snakemake. Se recomienda incorporar `ruff` para lint/format de Python cuando el equipo acuerde su versión.

```bash
# Pruebas
python -m pytest -q

# Lint de Snakemake
snakemake --lint

# Validación sintáctica del workflow sin ejecutar herramientas
snakemake --dry-run --cores 4

# Ver configuración expandida (revisar que no haya defaults erróneos)
snakemake --configfile config/config.yaml --dry-run --cores 4

# DAG actual
snakemake --dag | dot -Tsvg > docs/dag_current.svg

# Estado del repositorio
git diff --check
git status --short
```

No declarar que el proyecto está probado solo porque `pytest` pasa: también deben pasar los tests de integración con fixtures y los controles de calidad de los datos.

## 9. Trazabilidad entre requisitos, guías y pruebas

| Requisito | Guía principal | Prueba/evidencia relacionada |
|---|---|---|
| RF-01 / RF-02 | 02 | UT-01–UT-05, QG-01, QG-02 |
| RF-03 | 02 y 04 | QG-04, IT-01 |
| RF-04 | 03 | QG-03, IT-01 |
| RF-05 / RF-06 | 04 | QG-05, IT-01 |
| RF-07 | 05 | QG-06, IT-02 |
| RF-08 / RF-09 | 05 | QG-07, QG-08, IT-03 |
| RF-10 / RF-11 | 07 | QG-09, QG-10, IT-04 |
| RF-12 | 06 | UT-05–UT-10, QG-11, IT-05 |
| RF-13 / RF-14 | 08 | UT-12–UT-13, QG-12, IT-06 |
| RF-15 / RF-16 | 09 y 01 | UT-14–UT-15, QG-13, IT-07 |
| RF-17 / RF-18 | 01 | Dry-run, ejecución parcial y reanudación |
| RNF-01–RNF-12 | 01 y 10 | Revisión de metadatos, logs, configuración, tests y repositorio |

## 10. Evidencias que se deben entregar

Crear `results/report/quality_summary.md` con:

1. Fecha de ejecución y commit Git.
2. Sistema operativo/WSL, CPU y RAM disponibles.
3. Versiones de Python, Snakemake y herramientas bioinformáticas.
4. Accesiones y checksums de entradas.
5. Número de muestras en cada puerta y motivos de exclusión.
6. Conteos FASTQ, BAM, variantes antes/después de filtros y SNPs analizados.
7. Cohorte final de PCA/GWAS, fenotipo, número de PCs y modelo.
8. Número de tests GWAS válidos y umbral Bonferroni.
9. Resultado de pruebas unitarias/integración y cualquier prueba no ejecutada.
10. Limitaciones y decisiones manuales justificadas.

La ausencia de una prueba ejecutada debe declararse como pendiente; no marcarla como aprobada.

## 11. Referencias técnicas

- Snakemake — pruebas de reglas: <https://snakemake.readthedocs.io/en/stable/snakefiles/testing.html>
- Snakemake — configuración y validación: <https://snakemake.readthedocs.io/en/stable/snakefiles/configuration.html>
- Snakemake — CLI: <https://snakemake.readthedocs.io/en/stable/executing/cli.html>
- pytest — documentación: <https://docs.pytest.org/en/stable/>
- PLINK 2 — input: <https://www.cog-genomics.org/plink/2.0/input>
- PLINK 2 — association: <https://www.cog-genomics.org/plink/2.0/assoc>
- SAMtools: <https://www.htslib.org/doc/samtools.html>
- BCFtools: <https://samtools.github.io/bcftools/bcftools.html>
- Peter et al. (2018): <https://doi.org/10.1038/s41586-018-0030-5>

---

**Relación con los documentos 01–09:** este documento no reemplaza las instrucciones bioinformáticas específicas. Define las condiciones de ingeniería, aceptación y calidad que deben cumplirse al implementar todas las etapas.
