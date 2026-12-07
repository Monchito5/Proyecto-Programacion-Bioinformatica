# Documento 4 de 9 — Alineamiento con BWA-MEM y procesamiento BAM con SAMtools

## 1. Objetivo

Alinear los FASTQ limpios de las cepas elegidas contra la referencia S288C R64 y producir BAM ordenados, indexados y acompañados de métricas. Los 16 cromosomas nucleares deben estar representados en la referencia y procesarse sin separar el alineamiento por cromosoma.

## 2. Preparación de referencia

Usar la misma versión FASTA y GFF3 descargada de NCBI en el documento 2. Guardar:

```text
data/reference/s288c.fa
data/reference/s288c.gff3
```

Crear índices:

```bash
bwa index data/reference/s288c.fa
samtools faidx data/reference/s288c.fa
```

Resultados esperados: `.amb`, `.ann`, `.bwt`, `.pac`, `.sa` y `s288c.fa.fai`.

Validar secuencias FASTA:

```bash
grep '^>' data/reference/s288c.fa
cut -f1 data/reference/s288c.fa.fai
```

Confirmar los 16 cromosomas nucleares (la nomenclatura puede ser `NC_...` u otro identificador) y registrar el contig mitocondrial. No cambiar manualmente los nombres de contig en solo uno de los archivos: BWA, FASTA, VCF y anotación deben compartir una nomenclatura consistente.

## 3. Read groups: preservar identidad de muestra

BWA debe añadir un `@RG` al SAM. El campo más importante para el VCF es `SM`, que será el `canonical_id` usado en manifest y fenotipos.

Ejemplo:

```text
@RG\tID:ERR123456\tSM:YEAST_001\tPL:ILLUMINA
```

- `ID`: identificador de corrida/lane.
- `SM`: individuo/cepa; debe permanecer igual en todos los runs de esa cepa.
- `PL`: plataforma de secuenciación.

No establecer `SM` a un `ERR...` si el archivo representa una cepa con otro ID canónico. Si hay múltiples runs de una cepa, asignar el mismo `SM` y IDs de read group distintos.

## 4. Alineamiento BWA-MEM y procesamiento BAM

### 4.1 Comando de referencia

El siguiente comando usa una sola corrida paired-end por muestra y ejecuta el flujo estándar `sort name -> fixmate -> sort coordinate -> markdup`:

```bash
mkdir -p results/alignment logs/alignment

bwa mem -t 4 \
  -R '@RG\tID:ERR123456\tSM:YEAST_001\tPL:ILLUMINA' \
  data/reference/s288c.fa \
  results/qc/fastp/YEAST_001_R1.clean.fastq.gz \
  results/qc/fastp/YEAST_001_R2.clean.fastq.gz \
| samtools sort -n -@ 4 -O BAM - \
| samtools fixmate -m - - \
| samtools sort -@ 4 -O BAM - \
| samtools markdup -@ 4 -s - results/alignment/YEAST_001.bam \
  2> logs/alignment/YEAST_001.markdup.log
```

`samtools markdup` necesita las etiquetas añadidas por `samtools fixmate -m` y un BAM ordenado por coordenadas. La salida anterior marca duplicados; no se eliminan por defecto. Para retirar duplicados, usar `samtools markdup -r` solo si el protocolo del análisis lo justifica y se documenta.

### 4.2 Indexar y obtener estadísticas

```bash
samtools index -@ 4 results/alignment/YEAST_001.bam
samtools quickcheck -v results/alignment/YEAST_001.bam
samtools flagstat results/alignment/YEAST_001.bam \
  > results/alignment/YEAST_001.flagstat.txt
samtools idxstats results/alignment/YEAST_001.bam \
  > results/alignment/YEAST_001.idxstats.tsv
samtools coverage results/alignment/YEAST_001.bam \
  > results/alignment/YEAST_001.coverage.tsv
```

`samtools quickcheck` detecta varios problemas estructurales de BAM, pero no sustituye `flagstat`, cobertura ni inspección de la identidad de muestra.

### 4.3 Profundidad por posiciones/ventanas

```bash
samtools depth -aa results/alignment/YEAST_001.bam \
  > results/alignment/YEAST_001.depth.tsv
```

Para una evaluación más compacta, resumir profundidad por ventanas de 1 kb con un script o generar una salida de cobertura por contig. Revisar distribución desigual y contigs no nucleares.

## 5. Regla Snakemake de alineamiento

El manifiesto de muestras debe cargarse una sola vez en el Snakefile. Ejemplo orientativo:

```snakemake
rule alignment:
    input:
        ref=config["reference"]["fasta"],
        r1="results/qc/fastp/{sample}_R1.clean.fastq.gz",
        r2="results/qc/fastp/{sample}_R2.clean.fastq.gz"
    output:
        bam="results/alignment/{sample}.bam",
        bai="results/alignment/{sample}.bam.bai"
    log:
        "logs/alignment/{sample}.log"
    threads: 4
    conda:
        "../../environments/alignment.yaml"
    params:
        rg=lambda wc: read_group_for(wc.sample)
    shell:
        r"""
        set -euo pipefail
        mkdir -p results/alignment logs/alignment
        bwa mem -t {threads} -R {params.rg:q} {input.ref:q} {input.r1:q} {input.r2:q} \
          | samtools sort -n -@ {threads} -O BAM - \
          | samtools fixmate -m - - \
          | samtools sort -@ {threads} -O BAM - \
          | samtools markdup -@ {threads} -s - {output.bam:q} \
          2> {log:q}
        samtools index -@ {threads} {output.bam:q}
        """
```

Este snippet asume que la regla de referencia ya produjo los índices BWA y FAI. Para evitar carreras, `input` debe incluir los archivos de índice como dependencias explícitas o usar una regla `prepare_reference` cuya salida se conecte con `alignment`.

`read_group_for(sample)` debe devolver un string con escapes `\t` reales. Construirlo desde columnas validadas del manifest, sin concatenar datos arbitrarios de usuario.

## 6. Manejo de varias corridas por cepa

Si una cepa posee más de una corrida:

1. procesar fastp por corrida;
2. alinear cada corrida asignando `SM=<canonical_id>` y `ID=<run_accession>`;
3. combinar BAM de la misma cepa con `samtools merge`;
4. volver a ordenar/indexar y comprobar duplicados entre corridas;
5. pasar un solo BAM final por individuo a BCFtools.

No colocar dos BAM de una misma cepa como si fueran muestras separadas en `bcftools mpileup`.

## 7. Controles de calidad de alineamiento

Revisar por muestra:

- Porcentaje de reads mapped y properly paired.
- Lecturas secundarias/suplementarias y duplicadas.
- Cobertura media y su dispersión a lo largo de cada cromosoma.
- Contigs con cobertura nula o anomalías.
- `SM` del header BAM.

Comandos de inspección:

```bash
samtools view -H results/alignment/YEAST_001.bam | grep '^@RG'
samtools view -H results/alignment/YEAST_001.bam | grep '^@SQ' | head
samtools flagstat results/alignment/YEAST_001.bam
```

No imponer un valor de mapping universal sin evaluar la divergencia entre cepa y S288C. Un mapping rate inusualmente bajo debe disparar revisión de contaminación, calidad, referencia e identidad; no excluir automáticamente sin investigar.

## 8. Validación de aceptación

- FASTA indexado y BWA index presente.
- BAM no vacío, `samtools quickcheck` sin errores, BAI presente.
- Cada BAM tiene un único `SM` esperado.
- `SM` coincide con el `sample_id` del manifiesto.
- El archivo `.coverage.tsv` y el `.flagstat.txt` están generados.
- BAM de dos corridas de la misma cepa no se cuentan como individuos distintos.

Prueba de integración: alinear un pequeño FASTQ de prueba de pocos miles de reads y verificar salida BAM, índice y encabezado antes de procesar las diez muestras.

## 9. Entorno Conda

El entorno está en la raíz del repositorio; desde `workflow/rules/alignment.smk`, la regla lo referencia como `../../environments/alignment.yaml`. Archivo `environments/alignment.yaml`:

```yaml
channels:
  - conda-forge
  - bioconda
  - defaults
dependencies:
  - bwa=0.7.18
  - samtools=1.22
```

Si la resolución de paquetes requiere una versión menor, fijarla explícitamente y registrar la versión efectiva.

## 10. Referencias

- BWA, instrucciones de indexación y `mem`: <https://github.com/lh3/bwa>.
- SAMtools `markdup` y requisitos de orden/fixmate: <https://www.htslib.org/doc/samtools-markdup.html>.
- SAMtools documentación general: <https://www.htslib.org/doc/samtools.html>.
- Peter et al. (2018), mapeo al genoma S288C: <https://doi.org/10.1038/s41586-018-0030-5>.
