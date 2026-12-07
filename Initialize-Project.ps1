[CmdletBinding()]
param(
    [Parameter()]
    [string]$ProjectRoot = (Join-Path (Get-Location) 'fastq-to-gwas'),

    [Parameter()]
    [switch]$Force
)

$ErrorActionPreference = 'Stop'

function Write-ProjectFile {
    param(
        [Parameter(Mandatory = $true)][string]$RelativePath,
        [Parameter(Mandatory = $true)][string]$Content
    )

    $fullPath = Join-Path $ProjectRoot $RelativePath
    $parent = Split-Path -Parent $fullPath
    if (-not (Test-Path -LiteralPath $parent)) {
        New-Item -ItemType Directory -Path $parent -Force | Out-Null
    }

    if ((Test-Path -LiteralPath $fullPath) -and -not $Force) {
        Write-Host "SKIP (exists): $RelativePath" -ForegroundColor Yellow
        return
    }

    # UTF-8 sin BOM: evita que pandas interprete mal el primer encabezado TSV en Windows PowerShell 5.1.
    $utf8NoBom = [System.Text.UTF8Encoding]::new($false)
    [System.IO.File]::WriteAllText($fullPath, $Content, $utf8NoBom)
    Write-Host "CREATE: $RelativePath" -ForegroundColor Green
}

$directories = @(
    'config',
    'workflow/rules',
    'scripts',
    'environments',
    'data/raw/fastq',
    'data/reference',
    'data/metadata',
    'data/phenotypes',
    'data/published_variants',
    'results/qc',
    'results/alignment',
    'results/variants',
    'results/annotation',
    'results/population',
    'results/matching',
    'results/gwas',
    'results/figures',
    'results/report',
    'logs',
    'benchmarks',
    'tests/unit',
    'tests/integration',
    'tests/data_tiny',
    'docs'
)

New-Item -ItemType Directory -Path $ProjectRoot -Force | Out-Null
foreach ($directory in $directories) {
    New-Item -ItemType Directory -Path (Join-Path $ProjectRoot $directory) -Force | Out-Null
}

$files = [ordered]@{}

$files['README.md'] = @'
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
'@

$files['.gitignore'] = @'
# Datos grandes y resultados reproducibles
data/raw/
data/published_variants/*.bed
data/published_variants/*.bim
data/published_variants/*.fam
data/published_variants/*.pgen
data/published_variants/*.pvar
data/published_variants/*.psam
results/
logs/
benchmarks/
.snakemake/
.conda/
.venv/
__pycache__/
.pytest_cache/
*.py[cod]
.DS_Store
Thumbs.db
'@

$files['Snakefile'] = @'
configfile: "config/config.yaml"

# Agregar includes conforme se implementen las reglas:
# include: "workflow/rules/samples.smk"
# include: "workflow/rules/fastq.smk"
# include: "workflow/rules/reference.smk"
# include: "workflow/rules/alignment.smk"
# include: "workflow/rules/variants.smk"
# include: "workflow/rules/population.smk"
# include: "workflow/rules/report.smk"

rule all:
    input:
        # Agregar aquí los productos finales cuando las reglas estén implementadas.
        []
'@

$files['config/config.yaml'] = @'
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
'@

$files['config/samples.tsv'] = @'
sample_id	run_accession	fastq_1	fastq_2	library_layout	platform	ploidy	is_euploid
'@

$files['config/sample_id_mapping.tsv'] = @'
canonical_id	ena_sample_accession	run_accession	phenotype_id	published_id	ploidy	ploidy_source
'@

$files['config/phenotype_config.yaml'] = @'
phenotype:
  source_file: data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz
  source_column: REEMPLAZAR_POR_NOMBRE_REAL
  output_column: stress_growth
  value_type: quantitative
  transform: none  # documentar si se aplica normal-score u otra transformación
'@

$files['config/bcftools_samples_ploidy.tsv'] = @'
# Sin encabezado: una muestra y su ploidía por línea.
# Reemplazar estos comentarios por IDs confirmados y ploidía validada.
'@

$files['environments/workflow.yaml'] = @'
channels:
  - conda-forge
  - bioconda
  - defaults
dependencies:
  - python=3.11
  - snakemake=9.27.2
  - graphviz
  - pandas
  - pyyaml
  - pytest
'@

$files['environments/fastp.yaml'] = @'
channels:
  - conda-forge
  - bioconda
  - defaults
dependencies:
  - fastp=0.23.4
'@

$files['environments/alignment.yaml'] = @'
channels:
  - conda-forge
  - bioconda
  - defaults
dependencies:
  - bwa=0.7.18
  - samtools=1.22
'@

$files['environments/variants.yaml'] = @'
channels:
  - conda-forge
  - bioconda
  - defaults
dependencies:
  - bcftools=1.22
  - htslib
  - tabix
'@

$files['environments/snpeff.yaml'] = @'
channels:
  - conda-forge
  - bioconda
  - defaults
dependencies:
  - snpeff
  - openjdk
'@

$files['environments/plink.yaml'] = @'
channels:
  - conda-forge
  - bioconda
  - defaults
dependencies:
  - plink2
'@

$files['environments/report.yaml'] = @'
channels:
  - conda-forge
  - defaults
dependencies:
  - python=3.11
  - pandas
  - numpy
  - matplotlib
  - scipy
  - pyyaml
'@

$files['workflow/rules/README.md'] = @'
# Reglas Snakemake

Crear archivos `.smk` modulares conforme a los documentos 1–9. Mantener reglas idempotentes, entradas/salidas explícitas, logs y entornos Conda por proceso.
'@

$files['tests/unit/test_scaffold.py'] = @'
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def test_required_scaffold_exists():
    required = [
        "Snakefile",
        "config/config.yaml",
        "config/samples.tsv",
        "config/sample_id_mapping.tsv",
        "environments/workflow.yaml",
        "workflow/rules/README.md",
    ]
    for item in required:
        assert (ROOT / item).is_file(), f"Missing project file: {item}"


def test_sample_manifest_has_required_columns():
    header = (ROOT / "config/samples.tsv").read_text(encoding="utf-8").splitlines()[0]
    cols = header.split("\t")
    assert {"sample_id", "fastq_1", "fastq_2", "ploidy"}.issubset(set(cols))
'@

$files['scripts/validate_manifest.py'] = @'
#!/usr/bin/env python3
"""Validación mínima del manifest TSV antes de iniciar el workflow."""
from pathlib import Path
import argparse
import pandas as pd

REQUIRED = {
    "sample_id", "run_accession", "fastq_1", "fastq_2",
    "library_layout", "platform", "ploidy", "is_euploid"
}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("manifest", nargs="?", default="config/samples.tsv")
    parser.add_argument("--check-files", action="store_true")
    args = parser.parse_args()

    path = Path(args.manifest)
    if not path.is_file():
        raise SystemExit(f"ERROR: no existe {path}")
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    missing = REQUIRED - set(df.columns)
    if missing:
        raise SystemExit(f"ERROR: faltan columnas: {sorted(missing)}")
    if df.empty:
        raise SystemExit("ERROR: el manifest no contiene muestras")
    for col in ("sample_id", "run_accession", "fastq_1", "fastq_2"):
        if df[col].str.strip().eq("").any():
            raise SystemExit(f"ERROR: valores vacíos en {col}")
    if df["sample_id"].duplicated().any():
        raise SystemExit("ERROR: sample_id duplicado")
    if not df["library_layout"].eq("PAIRED").all():
        raise SystemExit("ERROR: este pipeline mínimo requiere layout PAIRED")
    if not df["ploidy"].isin(["1", "2", "3", "4", "5"]).all():
        raise SystemExit("ERROR: ploidy debe ser un entero documentado")
    if args.check_files:
        for col in ("fastq_1", "fastq_2"):
            for value in df[col]:
                if not Path(value).is_file():
                    raise SystemExit(f"ERROR: no existe archivo {value}")
    print(f"OK: {len(df)} muestras validadas")


if __name__ == "__main__":
    main()
'@

$files['docs/software_versions.txt'] = @'
Registrar aquí la versión real de cada herramienta y la fecha de ejecución.
Ejemplo de comandos:
  snakemake --version
  fastp --version
  bwa 2>&1 | head -n 3
  samtools --version | head -n 2
  bcftools --version | head -n 2
  plink2 --version
  snpEff -version
  python --version
'@

foreach ($entry in $files.GetEnumerator()) {
    Write-ProjectFile -RelativePath $entry.Key -Content $entry.Value
}

# Copiar las nueve guías cuando el script se ejecuta desde el paquete descargado.
$guideSource = Join-Path (Split-Path -Parent $PSScriptRoot) 'docs'
if (Test-Path -LiteralPath $guideSource) {
    Get-ChildItem -LiteralPath $guideSource -Filter '*.md' -File | ForEach-Object {
        $relative = Join-Path 'docs' $_.Name
        Write-ProjectFile -RelativePath $relative -Content ([System.IO.File]::ReadAllText($_.FullName))
    }
    Write-Host 'Guías Markdown copiadas desde el paquete.' -ForegroundColor Green
} else {
    Write-Host 'No se encontró ../docs; copie manualmente las nueve guías Markdown a la carpeta docs.' -ForegroundColor Yellow
}

# Conservar una copia del script dentro del proyecto generado.
$selfDestination = Join-Path $ProjectRoot 'scripts/Initialize-Project.ps1'
if ($PSCommandPath) {
    $sourceFull = [System.IO.Path]::GetFullPath($PSCommandPath)
    $destinationFull = [System.IO.Path]::GetFullPath($selfDestination)
    $sameFile = [string]::Equals($sourceFull, $destinationFull, [System.StringComparison]::OrdinalIgnoreCase)
    if (-not $sameFile -and ((-not (Test-Path -LiteralPath $selfDestination)) -or $Force)) {
        $selfParent = Split-Path -Parent $selfDestination
        if (-not (Test-Path -LiteralPath $selfParent)) {
            New-Item -ItemType Directory -Path $selfParent -Force | Out-Null
        }
        Copy-Item -LiteralPath $PSCommandPath -Destination $selfDestination -Force
    }
}

Write-Host ''
Write-Host "Proyecto preparado en: $ProjectRoot" -ForegroundColor Cyan
Write-Host 'Siguiente paso: completar samples.tsv, sample_id_mapping.tsv y phenotype_config.yaml con IDs/datos verificados.'
Write-Host 'El análisis bioinformático debe ejecutarse dentro de Linux/WSL2, no en PowerShell nativo.'
