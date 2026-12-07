# Documento 3 de 9 — Control de calidad y preprocesamiento de FASTQ con fastp

## 1. Objetivo

Revisar y limpiar las lecturas paired-end de las cepas seleccionadas sin perder la correspondencia R1/R2. Se usará fastp como herramienta principal; FastQC y MultiQC no son obligatorios para la versión reducida porque fastp produce reportes HTML y JSON.

## 2. Entradas y salidas

**Entradas:** `R1.fastq.gz`, `R2.fastq.gz`, manifest de muestras.  
**Salidas por muestra:**

```text
results/qc/fastp/<sample>_R1.clean.fastq.gz
results/qc/fastp/<sample>_R2.clean.fastq.gz
results/qc/fastp/<sample>.fastp.html
results/qc/fastp/<sample>.fastp.json
logs/fastp/<sample>.log
```

## 3. Prevalidación de FASTQ

Antes de procesar:

```bash
gzip -t data/raw/fastq/YEAST_001_R1.fastq.gz
gzip -t data/raw/fastq/YEAST_001_R2.fastq.gz
```

Contar registros (FASTQ tiene cuatro líneas por read):

```bash
zcat data/raw/fastq/YEAST_001_R1.fastq.gz | awk 'END {print NR/4}'
zcat data/raw/fastq/YEAST_001_R2.fastq.gz | awk 'END {print NR/4}'
```

Los conteos de R1 y R2 deben coincidir. También se deben verificar los MD5 frente al reporte de ENA. No usar un `cat` simple para concatenar R1 y R2 en un mismo archivo.

## 4. Parámetros

| Parámetro | Valor de partida | Justificación |
|---|---:|---|
| `--qualified_quality_phred` | 20 | Base cualificada a Q20 |
| `--length_required` | 50 | Descartar lecturas demasiado cortas tras trimming |
| `--detect_adapter_for_pe` | habilitado | Detección de adaptadores paired-end |
| `--thread` | 4 | Ajustable a CPU asignada |
| Reportes HTML/JSON | habilitados | Inspección y trazabilidad |

Los umbrales son valores iniciales del proyecto, no una ley universal. Conservar el reporte previo/posterior y justificar cualquier cambio. Q20 significa una probabilidad de error aproximada del 1% por base; no equivale a que el 100% de cada read tenga Q20.

## 5. Ejecución manual de referencia

```bash
mkdir -p results/qc/fastp logs/fastp

fastp \
  --in1 data/raw/fastq/YEAST_001_R1.fastq.gz \
  --in2 data/raw/fastq/YEAST_001_R2.fastq.gz \
  --out1 results/qc/fastp/YEAST_001_R1.clean.fastq.gz \
  --out2 results/qc/fastp/YEAST_001_R2.clean.fastq.gz \
  --detect_adapter_for_pe \
  --qualified_quality_phred 20 \
  --length_required 50 \
  --thread 4 \
  --html results/qc/fastp/YEAST_001.fastp.html \
  --json results/qc/fastp/YEAST_001.fastp.json \
  2> logs/fastp/YEAST_001.log
```

En fastp las opciones de entrada paired-end son `--in1/--in2` y de salida `--out1/--out2`. Si se conserva el trimming de adaptadores por detección automática en paired-end, se debe solicitar explícitamente `--detect_adapter_for_pe`.

## 6. Regla Snakemake

Crear `environments/fastp.yaml`:

```yaml
channels:
  - conda-forge
  - bioconda
  - defaults
dependencies:
  - fastp=0.23.4
```

La versión fijada debe validarse en el ambiente de clase; si se actualiza, registrar versión exacta en `docs/software_versions.txt`.

En `workflow/rules/fastq.smk`:

```snakemake
rule read_qc:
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
    params:
        q=config["fastp"]["qualified_quality_phred"],
        minlen=config["fastp"]["length_required"]
    shell:
        r"""
        mkdir -p results/qc/fastp logs/fastp
        fastp --in1 {input.r1:q} --in2 {input.r2:q} \
          --out1 {output.r1:q} --out2 {output.r2:q} \
          --detect_adapter_for_pe \
          --qualified_quality_phred {params.q} \
          --length_required {params.minlen} \
          --thread {threads} --html {output.html:q} --json {output.json:q} \
          2> {log:q}
        """
```

`sample_table` debe crearse al inicio del Snakefile desde `config/samples.tsv`, indexado por `sample_id`, como se indica en el documento 1. La columna `fastq_1`/`fastq_2` debe contener rutas existentes. Como esta regla vive en `workflow/rules/fastq.smk`, la ruta Conda se escribe como `../../environments/fastp.yaml`, relativa al archivo `.smk` que contiene la regla (no al directorio actual de la terminal).

## 7. Lectura e interpretación de los reportes

Para cada muestra registrar:

- Total reads antes y después.
- Bases totales y calidad media.
- Porcentaje de bases Q20/Q30.
- Porcentaje de reads descartados por calidad y longitud.
- Adaptadores detectados/eliminados.
- Pares retenidos y consistencia de mates.

Revisar el HTML en navegador o extraer los campos JSON con Python. Comparar muestras entre sí para detectar una muestra que se comporte como outlier.

No establecer una aceptación única basada solo en Q30. Una muestra con calidad inferior puede seguir siendo utilizable según profundidad, alineamiento y distribución del error; la decisión se justificará con todas las métricas.

## 8. Validación automática

```bash
# Archivos íntegros y no vacíos
for f in results/qc/fastp/*.clean.fastq.gz; do
  test -s "$f" && gzip -t "$f" || exit 1
done

# Verificar que cada muestra tiene ambos mates y los dos reportes
for s in YEAST_001 YEAST_002; do
  test -s "results/qc/fastp/${s}_R1.clean.fastq.gz"
  test -s "results/qc/fastp/${s}_R2.clean.fastq.gz"
  test -s "results/qc/fastp/${s}.fastp.html"
  test -s "results/qc/fastp/${s}.fastp.json"
done
```

Prueba unitaria recomendada: pasar dos FASTQ sintéticos de pocos reads a fastp y comprobar que los cuatro productos se crean, se pueden descomprimir y el JSON es parseable.

## 9. Fallos frecuentes

- **R1/R2 no coinciden:** revisar si el FTP entregó dos archivos de la misma corrida y si no se mezclaron runs.
- **HTML vacío:** revisar código de salida/log y permisos de carpeta.
- **Muchos reads descartados por longitud:** revisar si los adaptadores/lecturas son de tamaño esperado; no bajar el umbral sin evaluar efecto.
- **Fastp se ejecuta dos veces:** comprobar que la regla tenga inputs y outputs declarados y no haya escrituras fuera de Snakemake.
- **Muestras con layouts single-end:** excluirlas de la cohorte paired-end o implementar una rama single-end explícita; no inventar R2.

## 10. Referencias

- fastp, README y opciones de filtrado: <https://github.com/OpenGene/fastp>.
- ENA API para metadatos FASTQ: <https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/advanced-search.html>.
- Snakemake, reglas y entornos: <https://snakemake.readthedocs.io/en/stable/snakefiles/rules.html>.
