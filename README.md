# From FASTQ to GWAS — S. cerevisiae

Pipeline bioinformático automatizado en Snakemake 9 para procesar lecturas paired-end desde FASTQ hasta anotación de variantes (Rama A) y ejecutar un análisis de asociación poblacional GWAS con corrección por PCA y Bonferroni en *Saccharomyces cerevisiae* (Rama B).

## Requisitos

- Windows 10/11 con **WSL2 + Ubuntu** o Linux nativo.
- **Miniforge / Mamba** instalado dentro de Linux/WSL2 (`environments/workflow.yaml`).
- **Modo `simulation` (por defecto):** 100 % offline; genera genoma sintético (`chrI..chrIV`), base local de SnpEff, lecturas FASTQ paired-end y matriz poblacional PLINK1/fenotipos con variantes causales conocidas.
- **Modo `real` (`--config mode=real`):** requiere conectividad o datos descargados de ENA (`ERP014555`), referencia `GCF_000146045.2`, base SnpEff compatible con contigs RefSeq y matriz publicada del portal *1002 Yeast Genomes*.
- Consultar [module_audit.md](docs/audit/module_audit.md) y [software_versions.txt](docs/software_versions.txt) antes de ejecutar.

## Preparación en Linux / WSL2

```bash
mamba env create -n yeast-workflow -f environments/workflow.yaml
conda activate yeast-workflow
```

> **Importante en WSL2:** No ejecutar Snakemake ni almacenar archivos FASTQ/BAM/VCF sobre `/mnt/c/`. Sincronizar el código al sistema de archivos nativo de Linux (`~/yeast-run`) antes de ejecutar:

```bash
rsync -a --delete --exclude .git --exclude .atl --exclude data/simulated --exclude data/raw --exclude results --exclude logs --exclude .snakemake \
  /mnt/c/Users/monch/Documents/Proyecto-Programacion-Bioinformatica/ ~/yeast-run/
cd ~/yeast-run
```

## Ejecución del pipeline

```bash
# Validar sintaxis, reglas y entorno
snakemake --lint
snakemake --dry-run --cores 4

# Ejecución completa en modo simulación (por defecto; límites seguros para WSL2 de 1.8 GB RAM)
snakemake --use-conda --conda-prefix ~/snakemake-conda --cores 4 --resources mem_mb=1500 --printshellcmds

# Generar diagrama DAG en SVG
snakemake --dag > /tmp/dag.dot && dot -Tsvg /tmp/dag.dot -o docs/dag_simulation.svg

# Simular modo real (requiere insumos reales configurados en config/config.yaml)
snakemake --dry-run --cores 4 --config mode=real
```

## Pruebas automatizadas

```bash
conda activate yeast-workflow
python -m pytest -q tests/unit tests/integration
```

Las salidas generadas en modo simulación incluyen `results/report/final_summary.md` (con advertencia explícita `MODE: SIMULATION`) y las seis figuras `results/figures/fig1..fig6*.png`. No ejecutar procesos bioinformáticos desde PowerShell nativo.
