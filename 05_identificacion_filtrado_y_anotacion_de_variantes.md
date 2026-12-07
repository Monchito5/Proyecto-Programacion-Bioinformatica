# Documento 5 de 9 — Variant calling, filtrado y anotación funcional

## 1. Objetivo

A partir de los BAM finales, generar un VCF multimuestreo, normalizar variantes, aplicar filtros a nivel de genotipo y sitio, conservar solo SNPs bialélicos para la tabla de SNPs del proyecto y anotar consecuencias funcionales con SnpEff.

## 2. Condiciones que deben cumplirse

- Todos los BAM deben corresponder a individuos distintos.
- Todos los BAM deben usar el mismo ensamblaje y nombres de contigs.
- El `SM` del read group debe ser `canonical_id`.
- El conjunto de muestras seleccionado para la rama A debe ser diploide/euploide según la metadata validada.
- La ploidía no se debe deducir del nombre de cepa. La población publicada contiene varios estados de ploidía y aneuploidía.

El uso de `ploidy=2` en este ejercicio es una simplificación deliberada y solo se aplica a las muestras seleccionadas que han sido verificadas como diploides y adecuadas para esa hipótesis.

## 3. Variant calling conjunto con BCFtools

### 3.1 Crear archivo de ploidía por muestra

`config/bcftools_samples_ploidy.tsv` (sin encabezado, dos columnas tabuladas):

```text
YEAST_001	2
YEAST_002	2
```

La segunda columna es el nivel de ploidía admitido por `bcftools call --samples-file`. No reutilizar este archivo para muestras con ploidía diferente sin definir y validar los valores apropiados.

### 3.2 Llamado conjunto

```bash
mkdir -p results/variants logs/variants

bcftools mpileup \
  --fasta-ref data/reference/s288c.fa \
  --annotate FORMAT/DP,FORMAT/AD \
  --min-MQ 20 \
  --min-BQ 20 \
  --output-type u \
  results/alignment/YEAST_001.bam \
  results/alignment/YEAST_002.bam \
| bcftools call \
    --multiallelic-caller \
    --variants-only \
    --samples-file config/bcftools_samples_ploidy.tsv \
    --format-fields GQ \
    --output-type u \
| bcftools norm \
    --fasta-ref data/reference/s288c.fa \
    --multiallelics -any \
    --output-type z \
    --output results/variants/variants.normalized.vcf.gz

bcftools index -t results/variants/variants.normalized.vcf.gz
```

`bcftools mpileup` calcula likelihoods por muestra; `bcftools call -m` realiza el llamado conjunto multialélico. La normalización descompone sitios multialélicos y valida el alelo de referencia contra el FASTA. Mantener el comando y la versión efectiva de BCFtools en logs.

### 3.3 Verificar identidad de muestras

```bash
bcftools query -l results/variants/variants.normalized.vcf.gz \
  > results/variants/vcf_samples.txt

cat results/variants/vcf_samples.txt
```

Comparar el conjunto de IDs con `config/samples.tsv`. Un mismatch en esta fase se debe corregir antes de filtrar o anotar.

## 4. Filtrado de genotipos y sitios

Los filtros propuestos inicialmente por el documento general son:

| Nivel | Criterio inicial |
|---|---|
| Genotipo | DP ≥ 5 |
| Genotipo | GQ ≥ 20 |
| Sitio | QUAL ≥ 30 |
| Sitio | Missingness ≤ 10% |
| Variante | SNP bialélico |

Primero convertir a missing los genotipos que fallen DP/GQ; luego calcular missingness del sitio. De lo contrario, se podría retener una llamada de baja confianza como si fuera homocigota de referencia.

### 4.1 Marcar genotipos de mala calidad como missing

```bash
bcftools filter \
  --set-GTs . \
  --exclude 'FMT/DP<5 | FMT/GQ<20' \
  --output-type z \
  --output results/variants/variants.gtfiltered.vcf.gz \
  results/variants/variants.normalized.vcf.gz

bcftools index -t results/variants/variants.gtfiltered.vcf.gz
```

La expresión `FMT/DP<5 | FMT/GQ<20` se evalúa por muestra. `--set-GTs .` convierte a missing el genotipo que no supera el filtro. Verificar la sintaxis de la versión de BCFtools instalada con `bcftools filter --help`.

### 4.2 Filtrar calidad de sitio, tipo y bialelia

```bash
bcftools view \
  --include 'QUAL>=30' \
  --min-alleles 2 --max-alleles 2 \
  --types snps \
  --output-type z \
  --output results/variants/variants.sitefiltered.vcf.gz \
  results/variants/variants.gtfiltered.vcf.gz

bcftools index -t results/variants/variants.sitefiltered.vcf.gz
```

### 4.3 Missingness por sitio

```bash
bcftools +fill-tags results/variants/variants.sitefiltered.vcf.gz \
  --output-type z \
  --output results/variants/variants.tags.vcf.gz \
  -- -t F_MISSING,MAF

bcftools view \
  --include 'F_MISSING<=0.10' \
  --output-type z \
  --output results/variants/variants.filtered.vcf.gz \
  results/variants/variants.tags.vcf.gz

bcftools index -t results/variants/variants.filtered.vcf.gz
```

Con solo diez muestras, el umbral del 10% equivale aproximadamente a permitir un genotipo faltante por sitio. Registrar el número efectivo de muestras en cada sitio.

### 4.4 Estadísticas

```bash
bcftools stats results/variants/variants.normalized.vcf.gz \
  > results/variants/stats.raw.txt
bcftools stats results/variants/variants.filtered.vcf.gz \
  > results/variants/stats.filtered.txt
```

Generar una tabla resumen con número de registros por estado (raw, normalizado, sitio, final), SNPs, genotipos faltantes y muestras.

## 5. Anotación funcional con SnpEff

### 5.1 Base de datos

Primero comprobar si la versión de SnpEff instalada contiene una base compatible con el ensamblaje exacto S288C R64. No usar una base parecida sin documentarlo.

Si no existe una base compatible, crear una base local con FASTA y GFF3 del mismo ensamblaje. SnpEff necesita secuencia de referencia y anotación de genes/transcritos. La documentación advierte que algunos GFF tienen particularidades y recomienda revisar la compatibilidad del archivo.

Ejemplo de estructura dentro del directorio de datos de SnpEff:

```text
snpEff/
├── snpEff.config
└── data/
    └── yeast_s288c_R64/
        ├── sequences.fa
        └── genes.gff
```

Copiar FASTA y GFF3 seleccionados, ajustando nombre de archivo sin modificar las coordenadas ni atributos. Añadir una entrada a `snpEff.config`:

```text
yeast_s288c_R64.genome : Saccharomyces cerevisiae S288C R64
```

Construir:

```bash
snpEff build -gff3 -v yeast_s288c_R64
```

Si la compilación falla, inspeccionar mensajes de atributos GFF3, IDs de genes/transcritos, contigs y secuencia. No silenciar errores ni mezclar GFF3 de SGD con FASTA de otro ensamblaje.

### 5.2 Anotar VCF

```bash
snpEff -v yeast_s288c_R64 \
  results/variants/variants.filtered.vcf.gz \
  > results/annotation/variants.annotated.vcf

bgzip -f results/annotation/variants.annotated.vcf
tabix -f -p vcf results/annotation/variants.annotated.vcf.gz
```

La base configurada debe corresponder exactamente al genoma utilizado por BWA/BCFtools.

### 5.3 Extraer resumen ANN

```bash
bcftools query \
  -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/ANN\n' \
  results/annotation/variants.annotated.vcf.gz \
  > results/annotation/variant_annotations_raw.tsv
```

`ANN` contiene anotaciones separadas por comas y campos separados por `|`. El siguiente script conserva una fila por anotación/transcrito (una variante puede tener más de una) y produce la tabla que utilizarán los documentos 9. Crear `scripts/parse_snpeff_ann.py`:

```python
#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd

ANN_FIELDS = [
    "allele", "consequence", "impact", "gene_name", "gene_id",
    "feature_type", "feature_id", "transcript_biotype", "rank",
    "hgvs_c", "hgvs_p", "cdna_pos_len", "cds_pos_len",
    "aa_pos_len", "distance", "warnings_info",
]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    raw = pd.read_csv(args.input, sep="\t", header=None, dtype=str,
                      names=["chromosome", "position", "ref", "alt", "qual", "ann"])
    rows = []
    for rec in raw.itertuples(index=False):
        if pd.isna(rec.ann) or rec.ann in (".", ""):
            continue
        variant_id = f"{rec.chromosome}:{rec.position}:{rec.ref}:{rec.alt}"
        for item in str(rec.ann).split(","):
            fields = item.split("|")
            fields += [""] * (len(ANN_FIELDS) - len(fields))
            ann = dict(zip(ANN_FIELDS, fields[:len(ANN_FIELDS)]))
            rows.append({
                "variant_id": variant_id,
                "chromosome": rec.chromosome,
                "position": int(rec.position),
                "ref": rec.ref,
                "alt": rec.alt,
                "gene": ann["gene_name"] or ann["gene_id"],
                "gene_id": ann["gene_id"],
                "consequence": ann["consequence"],
                "impact": ann["impact"],
                "feature_id": ann["feature_id"],
                "transcript_biotype": ann["transcript_biotype"],
                "hgvs_c": ann["hgvs_c"],
                "hgvs_p": ann["hgvs_p"],
            })

    result = pd.DataFrame(rows, columns=[
        "variant_id", "chromosome", "position", "ref", "alt", "gene",
        "gene_id", "consequence", "impact", "feature_id",
        "transcript_biotype", "hgvs_c", "hgvs_p"
    ])
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(out, sep="\t", index=False)
    print(f"Anotaciones escritas: {len(result)}; variantes: {result['variant_id'].nunique() if not result.empty else 0}")

if __name__ == "__main__":
    main()
```

Ejecutar:

```bash
python scripts/parse_snpeff_ann.py \
  --input results/annotation/variant_annotations_raw.tsv \
  --output results/annotation/variant_annotations.tsv
```

Una variante puede tener más de una anotación/transcrito; no eliminar anotaciones múltiples de forma inadvertida. Para el reporte, elegir una estrategia consistente (por ejemplo, mayor impacto predicho) y conservar el archivo raw para trazabilidad.

## 6. Interpretar consecuencias

| Consecuencia ilustrativa | Impacto SnpEff frecuente | Interpretación prudente |
|---|---|---|
| stop_gained | HIGH | Podría truncar una proteína |
| missense_variant | MODERATE | Cambia un aminoácido |
| synonymous_variant | LOW | Cambio sin sustitución aminoacídica |
| intron_variant | MODIFIER | Dentro de región intrónica |
| intergenic_region | MODIFIER | Entre genes |

La predicción de impacto no equivale a evidencia experimental de causalidad. Una variante missense no necesariamente altera la función; una variante intergénica puede afectar regulación. Conservar SNPs sinónimos/intergénicos en el análisis y no reducir el VCF solo a categorías HIGH/MODERATE.

## 7. Regla Snakemake y productos esperados

El flujo debe declarar los BAM como entradas y el VCF como salida. En la regla final, no escribir en el directorio temporal: usar `results/variants/` y `results/annotation/`.

Productos mínimos:

```text
results/variants/variants.normalized.vcf.gz
results/variants/variants.filtered.vcf.gz
results/variants/variants.filtered.vcf.gz.tbi
results/variants/stats.raw.txt
results/variants/stats.filtered.txt
results/annotation/variants.annotated.vcf.gz
results/annotation/variant_annotations.tsv
```

## 8. Validación y pruebas

```bash
bcftools view -h results/variants/variants.filtered.vcf.gz | tail
bcftools query -l results/variants/variants.filtered.vcf.gz
bcftools index -n results/variants/variants.filtered.vcf.gz
bcftools stats results/variants/variants.filtered.vcf.gz | head -n 40
```

Pruebas:

- La cabecera tiene los `SM` esperados.
- Solo registros bialélicos SNP en el VCF final de SNPs.
- Ningún genotipo con DP/GQ bajo permanece no-missing por error.
- Missingness final cumple umbral configurado.
- VCF está indexado y legible.
- SnpEff reporta el nombre de base local correcto.
- FASTA, GFF3 y VCF coinciden en nombres de contig y assembly.

## 9. Rama B: no mezclar fuentes de genotipos

Las variantes llamadas desde los 10 FASTQ no se concatenan directamente con `1011GWASMatrix`. La rama poblacional usa su propio set de genotipos publicado y sus IDs. La unión posterior es por identidad de cepa y se detalla en los documentos 6–8.

## 10. Referencias

- BCFtools — manual y llamada de variantes: <https://samtools.github.io/bcftools/bcftools.html>.
- BCFtools — filtros por muestra/genotipo: <https://samtools.github.io/bcftools/howtos/filtering.html>.
- SnpEff — construir una base local: <https://pcingola.github.io/SnpEff/snpeff/build_db/>.
- SnpEff — GFF/GTF y requisitos: <https://pcingola.github.io/SnpEff/snpeff/build_db_gff_gtf/>.
- Peter et al. (2018), datos y matriz de genotipos: <https://doi.org/10.1038/s41586-018-0030-5>.
