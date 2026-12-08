# AGENTS.md — Contexto para agentes de IA

## Proyecto
**Nombre:** From FASTQ to GWAS: A Lightweight Automated Bioinformatics Pipeline  
**Organismo:** *Saccharomyces cerevisiae*  
**Dataset:** 1002 Yeast Genomes (ENA ERP014555), 1,011 aislados  
**Duración objetivo:** 3 días  
**Workflow de referencia:** Snakemake 9.x (Nextflow permitido, no mezclar ambos en una misma ejecución)

## Dos ramas de procesamiento
1. **Rama A — FASTQ a variantes:** 2 muestras piloto, ampliar a 10. Descarga FASTQ, fastp, BWA-MEM, SAMtools, BCFtools, SnpEff. Solo demostración técnica, no GWAS confirmatorio.
2. **Rama B — GWAS poblacional:** matriz publicada (BED/BIM/FAM o PGEN/PSAM), QC, PCA, matching por identificadores, PLINK 2 --glm con PCs como covariables. Análisis principal.

## 15 módulos lógicos (guía 01)
1 prepare_samples, 2 download_fastq, 3 prepare_reference, 4 read_qc, 5 alignment, 6 bam_processing, 7 joint_variant_calling, 8 filter_variants, 9 annotate_variants, 10 prepare_published_genotypes, 11 population_qc, 12 pca, 13 match_samples, 14 gwas, 15 report_results.

## Estructura de carpetas
```
config/          config.yaml, samples.tsv, sample_id_mapping.tsv, phenotype_config.yaml, bcftools_samples_ploidy.tsv
workflow/rules/  samples.smk, fastq.smk, reference.smk, alignment.smk, variants.smk, population.smk, report.smk
scripts/         validate_manifest.py, download_ena_fastq.py, match_samples.py, plot_results.py
environments/    fastp.yaml, alignment.yaml, variants.yaml, snpeff.yaml, plink.yaml, report.yaml, workflow.yaml
data/            raw/fastq/, reference/, metadata/, phenotypes/, published_variants/
results/         qc/, alignment/, variants/, annotation/, population/, matching/, gwas/, figures/, report/
logs/, benchmarks/, tests/unit/, tests/integration/, tests/data_tiny/, docs/
```

## Convenciones de código (reglas_codigo.md + guía 10)
- Python 3.11+, `snake_case` para variables/funciones/archivos, `PascalCase` para clases, `UPPER_SNAKE_CASE` para constantes.
- Funciones pequeñas (<= 50 líneas), responsabilidad única, type hints, docstrings Google-style.
- Rutas con `pathlib.Path`, CLI con `argparse`, diagnósticos a `stderr`, salida distinta de cero ante error.
- ID de muestra como texto (`dtype=str`), nunca convertir a número.
- Snakemake: cada regla declara `input`, `output`, `log`, `threads`, `conda` cuando aplique; umbrales en `params`/`config`, no valores mágicos.
- TSV UTF-8 con encabezado, separador tabulador, sin espacios alrededor de valores.
- Líneas <= 100 caracteres; black line-length 100; pylint max-line-length 100.
- No comentarios que dupliquen código, no código comentado, no excepciones capturadas sin actuar.
- Validar entradas al inicio y fallar con mensaje que incluya archivo, campo y causa.

## Reglas Git y contribución (reglas_github.md)
- Rama base del repositorio: `master` (rama principal protegida); trabajo en ramas `feature/nombre`, `fix/nombre`.
- Commits pequeños y lógicos, Conventional Commits: `feat`, `fix`, `docs`, `refactor`, `test`, `build`, `ci`, `perf`, `style`, `chore`.
- Pull Request obligatorio para `master`; revisión de código y pruebas antes del merge. No hacer `push` ni PR sin autorización explícita del usuario.

## Skill del proyecto
- `.agents/skills/yeast-pipeline-module/SKILL.md`: estándar obligatorio para auditar o modificar reglas Snakemake, scripts `python -m scripts.<modulo>`, entornos Conda y puertas `QG-01..QG-13`.
- Nunca subir secretos, .env, datos grandes (FASTQ/BAM/VCF), caches de Conda, `__pycache__`, `.snakemake/`.
- `.env.example` sin valores reales; CODEOWNERS opcional.

## Datos y grandes archivos
- No versionar FASTQ, BAM, VCF grandes, resultados regenerables ni datos de origen. `.gitignore` ya cubre `data/raw/`, `data/published_variants/*.bed|bim|fam|pgen|pvar|psam`, `results/`, `logs/`, `benchmarks/`, `.snakemake/`, `.conda/`, `.venv/`.
- El análisis bioinformático se ejecuta en **Linux/WSL2**, no en PowerShell nativo. Los FASTQ/BAM/VCF deben almacenarse en el filesystem Linux de WSL, no en `/mnt/c`.
- `config/config.yaml` se mantiene en Git; registrar cambios de valores en el reporte.
- `docs/software_versions.txt`: registrar versión real de cada herramienta y fecha de ejecución.

## Comandos clave
```bash
# Inicializar entorno (dentro de WSL/Ubuntu)
mamba create -n yeast-workflow -c conda-forge -c bioconda python=3.11 snakemake=9.27.2 graphviz pytest pandas pyyaml -y
conda activate yeast-workflow

# Validar y simular
snakemake --lint
snakemake --list
snakemake --dry-run --cores 4

# Ejecutar en modo simulación (por defecto; dentro de WSL ~/yeast-run)
snakemake --cores 4 --resources mem_mb=1500 --use-conda --conda-prefix ~/snakemake-conda --printshellcmds

# Simular modo real
snakemake --dry-run --cores 4 --config mode=real

# DAG
snakemake --dag | dot -Tsvg > docs/dag_simulation.svg

# Pruebas unitarias e integración
python -m pytest -q tests/unit tests/integration
```

## Calidad y pruebas (guía 10)
- `scripts/lib/contracts.py`: validadores importables reutilizables (`require_columns`, `normalize_id`, `require_unique`).
- Tests: `tests/unit/test_contracts.py`, `tests/unit/test_manifest.py`, `tests/unit/test_match_samples.py`, `tests/unit/test_gwas_statistics.py`, `tests/unit/test_plot_inputs.py`.
- Fixtures pequeños en `tests/data_tiny/`; nunca FASTQ poblacionales completos como prueba unitaria.
- Puertas de calidad QG-01 a QG-13 antes de avanzar cada etapa.
- Matching siempre por identificadores (`validate="one_to_one"`), nunca por posición de fila. Ninguna muestra sin fenotipo válido entra al GWAS.

## Advertencias críticas
- Un GWAS con 10 cepas desde FASTQ es solo demostración; no es evidencia confirmatoria por tamaño de muestra insuficiente.
- No concatenar VCF de Rama A con BED/BIM/FAM de Rama B. Procesar independientemente.
- No usar `--ploidy 2` global si el conjunto tiene ploidías distintas.
- PCA y GWAS deben usar el mismo conjunto de muestras o documentar exclusiones.
- Para GWAS SNP-only, separar CNV de SNPs antes de PCA/GWAS.
- Ausencia de variantes significativas no implica fallo del pipeline.

## Archivos de referencia del proyecto (solo locales en `_local_reference/`, excluidos de Git)
- `_local_reference/01_workflow_arquitectura_y_arranque.md` — arquitectura, módulos, config, Snakefile, pruebas.
- `_local_reference/proyecto_general.md` — objetivo general, cronograma, entregables, criterios de evaluación.
- `_local_reference/02` a `_local_reference/09_*.md` — guías por etapa (datos, fastp, BWA, variantes, integración, PCA, GWAS, visualización).
- `_local_reference/10_estandares_ingenieria_requisitos_y_pruebas.md` — estándares, requisitos RF/RNF, QA, estrategia de pruebas.
- `_local_reference/reglas_codigo.md` — convenciones de código (nota: origen Equipo GRIS/ESP32, adaptar a Python bioinformático).
- `_local_reference/reglas_github.md` — convenciones de Git, ramas, commits, PR, CI.
- `_local_reference/Initialize-Project.ps1` — scaffolding PowerShell (solo estructura, no ejecuta bioinformática).

## Qué no hacer
- No mezclar reglas de Snakemake y procesos Nextflow en una misma ejecución.
- No ejecutar comandos bioinformáticos manualmente y automatizar solo al final; cada etapa se incorpora al pipeline conforme se desarrolla.
- No subir datos brutos grandes ni resultados regenerables a Git.
- No ejecutar scripts remotos sin revisión; no almacenar credenciales en config ni Git.

## Control de módulo y cadena de seguimiento
Antes de iniciar el módulo N+1, auditar el módulo N actual:

1. Objetivo del módulo completado (archivos de salida del DAG presentes y no vacíos).
2. Requerimientos funcionales RF aplicables al módulo verificados (criterios de aceptación en `10_estandares_ingenieria_requisitos_y_pruebas.md`).
3. Requerimientos no funcionales RNF aplicables verificados (reproducibilidad, portabilidad, trazabilidad, robustez, integridad).
4. Puerta de calidad QG correspondiente aprobada antes de avanzar.
5. Pruebas unitarias/integración del módulo pasando (`pytest -q tests/unit`).
6. `snakemake --lint` y `snakemake --dry-run --cores 4` pasan.

Cadena de seguimiento para el módulo siguiente:
- Registrar en el commit de cierre del módulo N: módulo, regla Snakemake, archivos de salida, versión de herramientas, requisitos cubiertos.
- Al iniciar el módulo N+1, leer el último commit y AGENTS.md para recuperar: muestras validadas, rutas de entrada/salida, parámetros de config y puertas QG abiertas.
- No perder el hilo: el manifiesto y mapping de `config/` son la fuente autorizada de IDs entre módulos.