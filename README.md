# From FASTQ to GWAS — *Saccharomyces cerevisiae*

Pipeline bioinformático automatizado en **Snakemake 9** para analizar variantes genéticas de *Saccharomyces cerevisiae* mediante dos ramas independientes:

- **Rama A (FASTQ a variantes):** control de calidad (`fastp`), alineamiento contra referencia (`BWA-MEM`), procesamiento BAM (`SAMtools`), llamado conjunto y filtrado de SNPs bialélicos respetando ploidía por muestra (`BCFtools`), y anotación funcional (`SnpEff`).
- **Rama B (GWAS poblacional):** validación y extracción exclusiva de SNPs ACGT (`PLINK 2`, excluyendo CNVs), filtrado poblacional (`MAF`, `mind`, `geno`), estructura poblacional mediante PCA, integración estricta `1:1` por identificadores entre genotipos, fenotipos y covariables, regresión lineal `--glm hide-covar` ajustada por PCs con corrección Bonferroni, visualización de 6 figuras y reporte científico.
- **Modo `simulation` (por defecto):** flujo 100 % offline que genera genoma sintético (`chrI..chrIV`), base local de `SnpEff`, lecturas FASTQ paired-end y matriz poblacional/fenotipos compatibilizados con los IDs del VCF (`SIM_001..SIM_010`) y variantes causales conocidas para validar todo el DAG de principio a fin.
- **Modo `real` (`--config mode=real`):** configurado para procesar muestras reales de ENA (`ERP014555`), referencia `GCF_000146045.2` (16 cromosomas nucleares) y genotipos/fenotipos del proyecto *1002 Yeast Genomes*.

## Requisitos

- Windows 10/11 con **WSL2 + Ubuntu** o Linux nativo.
- **Miniforge / Mamba** dentro de Linux/WSL2 (`environments/workflow.yaml`).
- Consultar [module_audit.md](docs/audit/module_audit.md) y [software_versions.txt](docs/software_versions.txt) para el detalle técnico y versiones exactas de herramientas.

## Preparación y ejecución en Linux / WSL2

```bash
# 1. Crear y activar el entorno de orquestación en WSL2/Linux
mamba env create -n yeast-workflow -f environments/workflow.yaml
conda activate yeast-workflow
```

> **Importante en WSL2:** No ejecutar Snakemake ni almacenar archivos FASTQ/BAM/VCF sobre `/mnt/c/`. Sincronizar el código al sistema de archivos nativo de Linux (`~/yeast-run`):

```bash
rsync -a --delete --exclude .git --exclude .atl --exclude _local_reference \
  --exclude data/simulated --exclude data/raw --exclude results --exclude logs --exclude .snakemake \
  /mnt/c/Users/monch/Documents/Proyecto-Programacion-Bioinformatica/ ~/yeast-run/
cd ~/yeast-run

# 2. Validar reglas, sintaxis y plan de ejecución
snakemake --lint
snakemake --dry-run --cores 4

# 3. Ejecutar el pipeline completo en modo simulación (límites seguros para WSL2 con 1.8 GB RAM)
snakemake --use-conda --conda-prefix ~/snakemake-conda --cores 4 --resources mem_mb=1500 --printshellcmds

# 4. Generar diagrama DAG en SVG
snakemake --dag > /tmp/dag.dot && dot -Tsvg /tmp/dag.dot -o docs/dag_simulation.svg

# 5. Simular o ejecutar modo real (requiere insumos reales configurados en config/config.yaml)
snakemake --dry-run --cores 4 --config mode=real
```

## Pruebas automatizadas

```bash
conda activate yeast-workflow
python -m pytest -q tests/unit tests/integration
```

## Diagrama DAG del pipeline

El grafo acíclico dirigido muestra ambas ramas paralelas convergiendo en `report_results` (Rama A desde `simulate_fastq` / `simulate_reference` hasta `annotate_variants`; Rama B desde `simulate_population` hasta `gwas`):

![Diagrama DAG del pipeline (modo simulación)](docs/dag_simulation.svg)

## Figuras generadas (modo simulación)

> **Nota:** Estas figuras provienen de datos sintéticos generados offline (`MODE: SIMULATION`); validan la integridad técnica y estadística del pipeline, pero **no constituyen evidencia biológica real**.

| Variantes tras filtrado (Rama A) | Consecuencias funcionales SnpEff (Rama A) |
|---|---|
| ![Retención de variantes por etapa de filtrado](docs/figures/simulation/fig1_variantes_filtrado.png) | ![Distribución de consecuencias funcionales SnpEff](docs/figures/simulation/fig2_consecuencias_funcionales.png) |

| Estructura poblacional PCA (Rama B) | Manhattan plot GWAS (Rama B) |
|---|---|
| ![PCA poblacional PC1 vs PC2](docs/figures/simulation/fig3_pca.png) | ![Manhattan plot con umbral Bonferroni](docs/figures/simulation/fig4_manhattan.png) |

| QQ plot de valores p (Rama B) | Distribución fenotípica por genotipo del hit principal |
|---|---|
| ![QQ plot GWAS observado vs esperado](docs/figures/simulation/fig5_qq.png) | ![Fenotipo stress_growth según dosificación genotípica](docs/figures/simulation/fig6_genotipo_fenotipo.png) |

## Breve interpretación de los resultados (simulación)

- **Rama A (llamado y anotación):** De `300` sitios polimórficos simulados en 10 cepas (`SIM_001..SIM_010`), el filtrado estricto (`QUAL >= 30`, `DP >= 5`, `GQ >= 20`, `F_MISSING <= 0.10`) retuvo `298` SNPs bialélicos (`fig1`), logrando una precisión de `1.000` y recall de `0.993`. `SnpEff` generó `716` anotaciones funcionales (`fig2`), predominando variantes regulatorias (`upstream`/`downstream`) y codificantes (`167 missense`, `49 synonymous`) sobre los ORFs sintéticos.
- **Integración y control poblacional (Rama B):** Se filtraron `60` marcadores `CNV_*` no nucleotídicos conservando `2,940` SNPs ACGT (`2,938` tras QC poblacional). El análisis PCA (`fig3`, `PC1 = 38.7 %`, `PC2 = 37.7 %`) separa las `3` subpoblaciones simuladas. El emparejamiento `1:1` integró `290` muestras válidas —incluyendo compatibilidad `10/10` de los índices VCF `SIM_001..SIM_010` con sus fenotipos sintéticos— y excluyó de forma trazable `10` registros sin mapeo (`5`) o fenotipo `NA` (`5`).
- **GWAS y recuperación causal:** Bajo `M = 2,938` pruebas aditivas ajustadas por `PC1..PC3` (umbral Bonferroni $\alpha / M = 1.70 \times 10^{-5}$), el Manhattan plot (`fig4`) y el QQ plot (`fig5`) muestran ausencia de inflación genómica global junto con señales claras por encima del umbral: las **3 variantes causales inyectadas** se recuperaron exactamente en los rangos `#1` (`SIMSNP_02821`, $P = 3.29 \times 10^{-14}$), `#2` (`SIMSNP_02343`, $P = 1.73 \times 10^{-13}$) y `#3` (`SIMSNP_02630`, $P = 1.81 \times 10^{-8}$), con desplazamiento monotónico del rasgo `stress_growth` entre genotipos `0/0`, `0/1` y `1/1` (`fig6`).
