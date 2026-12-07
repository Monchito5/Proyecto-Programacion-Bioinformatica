# From FASTQ to GWAS — S. cerevisiae

Pipeline didáctico de tres días para procesar FASTQ de una selección de cepas y ejecutar un GWAS poblacional con genotipos publicados.

## Requisitos

- Linux o Windows con WSL2 + Ubuntu.
- Miniforge/Mamba instalado dentro de WSL.
- Datos de ERP014555, referencia GCF_000146045.2 y matriz publicada del portal 1002 Yeast Genomes.
- Revisar los nueve documentos de `docs/` antes de ejecutar.

## Preparación en WSL

```bash
mamba env create -n yeast-workflow -f environments/workflow.yaml
conda activate yeast-workflow
snakemake --dry-run --cores 4
```

No ejecutar el pipeline desde PowerShell nativo. PowerShell se utiliza para crear el scaffolding; los procesos bioinformáticos se ejecutan en Linux/WSL2.
