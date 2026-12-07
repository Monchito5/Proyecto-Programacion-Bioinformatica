# Documento 2 de 9 — Obtención y validación de datos genómicos y fenotípicos

## 1. Objetivo

Obtener los insumos públicos del proyecto 1002 Yeast Genomes, conservar su procedencia y crear las tablas que relacionan cada cepa con sus FASTQ, fenotipo y genotipo publicado.

El proyecto de referencia utiliza:

- Lecturas Illumina disponibles en ENA bajo el estudio `ERP014555`.
- Referencia S288C, ensamblaje `R64`, acceso NCBI `GCF_000146045.2`.
- Anotación GFF3 compatible con la referencia seleccionada.
- Matriz de fenotipos `phenoMatrix_35ConditionsNormalizedByYPD.tab.gz` indicada en el documento general.
- Matriz poblacional `1011GWASMatrix.tar.gz` o panel de variantes `1011Matrix.gvcf.gz` del portal de 1002 Yeast Genomes.

El artículo original informa 1,011 aislados. El acceso `ERP014555` corresponde a las lecturas Illumina. La matriz de asociación publicada contiene posiciones bialélicas observadas en al menos 1,000 aislados con MAF > 5%, además de CNV codificados como 0/1/2. Por tanto, no asumir que todos sus marcadores son SNPs.

## 2. Preparar las carpetas

Desde la raíz del repositorio:

```bash
mkdir -p data/{raw/fastq,reference,metadata,phenotypes,published_variants}
mkdir -p logs results
```

## 3. Consultar ENA mediante Portal API

### 3.1 Obtener metadatos de todas las corridas del estudio

```bash
curl -fsSL -G 'https://www.ebi.ac.uk/ena/portal/api/search' \
  --data-urlencode 'result=read_run' \
  --data-urlencode 'query=study_accession="ERP014555"' \
  --data-urlencode 'fields=run_accession,sample_accession,study_accession,scientific_name,instrument_platform,library_layout,fastq_ftp,fastq_md5,fastq_bytes' \
  --data-urlencode 'format=tsv' \
  --data-urlencode 'limit=0' \
  -o data/metadata/ena_runs.tsv
```

Comprobar encabezado y registros:

```bash
head -n 5 data/metadata/ena_runs.tsv
wc -l data/metadata/ena_runs.tsv
```

El campo `fastq_ftp` puede contener más de una ruta separada por punto y coma. Para paired-end se esperan dos archivos por corrida. Consultar `library_layout`, `instrument_platform`, `scientific_name` y los metadatos de muestra; no seleccionar únicamente por tener dos FASTQ.

### 3.2 Selección de cepas

Seleccionar inicialmente dos cepas para validar el flujo y luego ampliar a diez (máximo 20 como extensión). Criterios:

1. Organismo *Saccharomyces cerevisiae*.
2. Plataforma Illumina y layout `PAIRED`.
3. Ambos mates están disponibles en `fastq_ftp`.
4. La cepa tiene fenotipo disponible y un ID que puede vincularse con la matriz pública.
5. La ploidía está documentada. Para la rama didáctica desde FASTQ, preferir cepas diploides y euploides para sostener la hipótesis uniforme de ploidía 2.
6. Preferir una corrida por cepa. Si una cepa tiene múltiples corridas, no contarlas como individuos independientes; unir los BAM por cepa o procesar corridas con el mismo `SM` y combinar antes del variant calling.

**Importante:** la población original presenta diversidad de ploidía y aneuploidía. El artículo reporta haploides, diploides y aislados con ploidía superior, además de aneuploidía. No se debe asumir que cualquier aislado es diploide solo por tratarse de levadura. La ploidía y la euploidía de cada muestra deben comprobarse con suplemento/metadatos y, cuando sea posible, cobertura.

### 3.3 Obtener las URLs de FASTQ y descargarlas

Después de crear `config/samples.tsv` con las URLs resueltas, descargar de manera reanudable desde ENA. Si se trabaja directamente desde las rutas `fastq_ftp` del TSV:

```bash
# Ejemplo de inspección del campo fastq_ftp; revisar el orden de columnas del TSV.
python - <<'PY'
import pandas as pd
p = 'data/metadata/ena_runs.tsv'
df = pd.read_csv(p, sep='\t', dtype=str)
print(df[['run_accession','sample_accession','library_layout','fastq_ftp','fastq_md5','fastq_bytes']].head(10).to_string(index=False))
PY
```

Para cada corrida aprobada, convertir `ftp.sra.ebi.ac.uk/...` en `https://ftp.sra.ebi.ac.uk/...` y descargar:

```bash
wget -c 'https://ftp.sra.ebi.ac.uk/vol1/fastq/...' -P data/raw/fastq/
```

El fragmento de URL anterior es ilustrativo: copiar la ruta real devuelta por ENA. Registrar el archivo original, no renombrarlo de forma que se pierda la relación con `run_accession`.

Verificar integridad:

```bash
gzip -t data/raw/fastq/*.fastq.gz
md5sum data/raw/fastq/*.fastq.gz > data/metadata/fastq_md5.local.txt
```

Comparar cada hash con el correspondiente valor de `fastq_md5` de ENA. Si el campo tiene dos hashes, verificar ambos mates en el mismo orden de la URL.

## 4. Descargar referencia S288C desde NCBI

Usar NCBI Datasets CLI para recibir la secuencia y anotación del mismo ensamblaje:

```bash
mamba install -c conda-forge -c bioconda ncbi-datasets-cli unzip -y

datasets download genome accession GCF_000146045.2 \
  --include genome,gff3 \
  --filename data/reference/s288c_GCF_000146045.2.zip

unzip -q data/reference/s288c_GCF_000146045.2.zip -d data/reference/ncbi
find data/reference/ncbi -type f \( -name '*.fna' -o -name '*.gff' -o -name '*.gff3' \)
```

Copiar los archivos elegidos a nombres estables:

```bash
cp "$(find data/reference/ncbi -name '*genomic.fna' | head -n 1)" data/reference/s288c.fa
cp "$(find data/reference/ncbi -name '*.gff' -o -name '*.gff3' | head -n 1)" data/reference/s288c.gff3
```

Confirmar la versión/ensamblaje usando `assembly_data_report.jsonl` o el registro NCBI. El ensamblaje `GCF_000146045.2` corresponde a S288C R64. NCBI/UCSC informa 17 secuencias de ensamblaje; el proyecto se centra en los **16 cromosomas nucleares**. El cromosoma mitocondrial puede estar presente en el FASTA, pero debe excluirse del análisis GWAS nuclear salvo que se decida explícitamente analizarlo por separado.

## 5. Descargar los datos fenotípicos

El documento general fija el archivo:

```text
phenoMatrix_35ConditionsNormalizedByYPD.tab.gz
```

La fuente original indicada es:

<http://1002genomes.u-strasbg.fr/files/>

Intentar la descarga y verificar el resultado:

```bash
wget -c 'http://1002genomes.u-strasbg.fr/files/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz' \
  -O data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz

gzip -t data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz
zcat data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz | head -n 5
```

Si el host antiguo no responde, no sustituir silenciosamente el archivo por una matriz diferente. Registrar el fallo y revisar el portal oficial/suplemento del artículo o un espejo institucional autorizado. Guardar URL, fecha de descarga y checksum.

### 5.1 Inspeccionar la matriz antes de elegir el fenotipo

No asumir la orientación (filas=cepas o columnas=cepas). Examinar encabezados y primeras filas:

```bash
zcat data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz | head -n 8
```

Con Python:

```python
import pandas as pd
p = "data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz"
df = pd.read_csv(p, sep="\t", compression="gzip", dtype=str)
print(df.shape)
print(df.columns.tolist())
print(df.head())
```

Seleccionar **un solo fenotipo cuantitativo** que esté medido para una cantidad suficiente de los aislados que también aparecen en la matriz genómica. Identificar el nombre exacto y documentarlo en `config/phenotype_config.yaml`. El documento general menciona estrés oxidativo, osmótico, calor, resistencia química y disponibilidad nutricional como posibilidades; los nombres exactos se deben obtener del archivo real.

## 6. Descargar genotipos publicados

El portal oficial citado en el artículo:

<http://1002genomes.u-strasbg.fr/files/>

El artículo describe:

- `1011Matrix.gvcf.gz`: variantes SNP e indels llamadas a nivel poblacional.
- `1011GWASMatrix.tar.gz`: matriz usada para GWAS, formato PLINK `.bed`, `.bim`, `.fam`, con SNPs bialélicos que cumplen cobertura poblacional y MAF > 5%, además de CNV.

Descargar preferentemente la matriz de GWAS para reducir tiempos de preparación:

```bash
wget -c 'http://1002genomes.u-strasbg.fr/files/1011GWASMatrix.tar.gz' \
  -O data/published_variants/1011GWASMatrix.tar.gz

tar -tzf data/published_variants/1011GWASMatrix.tar.gz | head -n 30
mkdir -p data/published_variants/1011GWASMatrix
tar -xzf data/published_variants/1011GWASMatrix.tar.gz \
  -C data/published_variants/1011GWASMatrix
find data/published_variants/1011GWASMatrix -type f
```

Localizar los archivos BED/BIM/FAM y consolidar su prefijo en `config/config.yaml`. No renombrar separadamente los tres archivos: deben compartir prefijo y conservar su asociación.

### 6.1 Advertencia sobre CNV

La matriz contiene SNPs y CNV. Los CNV son una clase de marcador estructural; no deben tratarse como SNP bialélicos de secuencia. Inspeccionar el `.bim`, los IDs de marcador y la información del suplemento/portal. Crear una lista explícita de IDs de SNPs y otra de CNVs; si no se puede discriminar con certeza, no etiquetar el análisis como GWAS de SNPs exclusivamente. Alternativa: derivar un conjunto SNP-only de `1011Matrix.gvcf.gz`, documentando el filtrado y el tamaño resultante.

## 7. Construir las tablas de trazabilidad

### 7.1 `config/samples.tsv`

Una fila por cepa (no una fila por individuo si una cepa tiene múltiples corridas combinadas):

```tsv
sample_id	run_accession	fastq_1	fastq_2	library_layout	platform	ploidy	is_euploid
YEAST_001	ERR... 	data/raw/fastq/YEAST_001_R1.fastq.gz	data/raw/fastq/YEAST_001_R2.fastq.gz	PAIRED	ILLUMINA	2	true
```

### 7.2 `config/sample_id_mapping.tsv`

```tsv
canonical_id	ena_sample_accession	run_accession	phenotype_id	published_id	ploidy	ploidy_source
YEAST_001	SAMEA... 	ERR... 	PHENO... 	PUBLISHED... 	2	Supplementary_Table_1
```

### 7.3 Registro de descargas

Guardar en `data/metadata/data_manifest.tsv`:

```tsv
logical_name	accession_or_url	local_path	version_or_date	md5	notes
reference_s288c	GCF_000146045.2	data/reference/s288c.fa	R64	...
phenotype_matrix	URL_DEL_ARCHIVO	data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz	fecha	...
```

## 8. Validación final de adquisición

```bash
# Las dos parejas tienen que existir y estar comprimidas correctamente
awk -F'\t' 'NR>1 {print $3; print $4}' config/samples.tsv | while read f; do
  test -s "$f" || { echo "Falta $f"; exit 1; }
  gzip -t "$f" || exit 1
done

# FASTA y anotación tienen que existir
 test -s data/reference/s288c.fa
 test -s data/reference/s288c.gff3

# Tres archivos del prefijo PLINK deben existir
ls -lh data/published_variants/1011GWASMatrix.*
```

Crear un informe de selección con: número de corridas recuperadas, número de cepas elegidas, motivo de exclusión, layout, ploidía, disponibilidad del fenotipo y coincidencia de IDs.

## 9. Fuentes

1. Peter et al. (2018), *Genome evolution across 1,011 Saccharomyces cerevisiae isolates*, Nature: <https://doi.org/10.1038/s41586-018-0030-5>.
2. ENA Portal API — búsqueda programática: <https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/advanced-search.html>.
3. ENA — descarga de registros y archivos: <https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access.html>.
4. NCBI Datasets CLI — descarga de genomas: <https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/command-line/datasets/download/genome/>.
5. Genoma de referencia S288C R64: <https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000146045.2/>.
6. Portal 1002 Yeast Genomes: <http://1002genomes.u-strasbg.fr/files/>.
