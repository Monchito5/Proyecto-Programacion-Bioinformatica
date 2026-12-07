Para que el proyecto pueda realizarse en tres días, reduciría la complejidad de la implementación y el volumen de datos, pero conservaría todas las etapas fundamentales: desde los archivos FASTQ hasta el GWAS, incluyendo el filtrado, la anotación funcional y la integración genotipo-fenotipo.

También mantendría el uso obligatorio de Nextflow o Snakemake desde el inicio, así como la construcción progresiva del DAG.

La idea sería pasar de un proyecto de 63 módulos a uno de aproximadamente 15 módulos, conservando los datos del proyecto 1002 Yeast Genomes.
Comparación entre ambos proyectos
Característica	Proyecto original	Proyecto reducido
Organismo	S. cerevisiae	S. cerevisiae
Dataset	1002 Yeast Genomes	El mismo
Muestras de prueba	5	2
Muestras para variant calling	30–100	10, ampliables a 20
Cromosomas	16	16
Fenotipos	Uno o más	Uno
Workflow	Nextflow o Snakemake	Nextflow o Snakemake
Control de calidad	FastQC, fastp y MultiQC	fastp
Alineamiento	BWA	BWA
Procesamiento BAM	Completo	Simplificado
Variant calling	BCFtools o GATK	BCFtools
Scatter-gather por cromosoma	Obligatorio	Opcional
Variantes	SNPs e INDELs	SNPs bialélicos para GWAS
Filtrado	Técnico y poblacional avanzado	Básico
Anotación funcional	SnpEff o VEP	SnpEff
PCA	Sí	Sí
Kinship	Sí	No
Modelos GWAS	Tres	Uno ajustado por PCA
GWAS con datos publicados	Complementario	Análisis poblacional principal
Enriquecimiento funcional	Sí	No
Benchmarking	Completo	Opcional
Visualizaciones	32	6
DAGs progresivos	12	3
Módulos	63 propuestos	15 propuestos

La modificación más importante sería utilizar dos ramas: una para aprender a generar variantes desde FASTQ con pocas cepas y otra para realizar un GWAS con una población más grande utilizando los genotipos publicados del mismo estudio. Esto evita que el tamaño reducido de la muestra comprometa todo el análisis estadístico.

Proyecto final de Bioinformática
From FASTQ to GWAS: A Lightweight Automated Bioinformatics Pipeline
Duración: 3 días.

Modalidad: desarrollo de un pipeline bioinformático automatizado mediante Nextflow o Snakemake para la identificación, filtrado y anotación de variantes genéticas y el análisis de asociación de genoma completo.
1. Objetivo general
Diseñar e implementar un pipeline bioinformático automatizado, modular y reproducible que permita procesar datos de secuenciación de ADN, identificar variantes genéticas, determinar sus posibles consecuencias funcionales y evaluar su asociación con un fenotipo experimental.

Se utilizarán datos públicos de Saccharomyces cerevisiae y se deberán considerar sus 16 cromosomas nucleares completos.
1.1. Objetivos específicos
- Implementar un pipeline mediante Nextflow o Snakemake.
- Obtener datos genómicos y fenotípicos de repositorios públicos.
- Realizar el control de calidad y preprocesamiento de secuencias.
- Alinear secuencias contra un genoma de referencia.
- Identificar, filtrar y anotar variantes genéticas.
- Integrar correctamente genotipos y fenotipos.
- Evaluar la estructura genética de la población mediante PCA.
- Realizar un análisis GWAS.
- Visualizar e interpretar los resultados obtenidos.
2. Alcance del proyecto
Duración3 días


Cepas desde FASTQ10


Cromosomas16


Fenotipos1


Módulos propuestos15


Modelos estadísticos1



El proyecto deberá implementarse mediante dos ramas de procesamiento que utilizarán datos del mismo estudio.

Procesamiento desde FASTQ

GWAS poblacional


El pipeline deberá permitir también ejecutar un GWAS exploratorio con las variantes generadas desde FASTQ, aunque sus resultados tendrán principalmente una finalidad didáctica debido al reducido número de muestras.

3. Implementación mediante Nextflow o Snakemake
Desde el inicio del proyecto, los estudiantes deberán seleccionar uno de los siguientes gestores de workflows.
Característica	Nextflow	Snakemake
Lenguaje	Groovy DSL2	Basado en Python
Unidad de procesamiento	Process	Rule
Archivo principal	main.nf	Snakefile
Configuración	nextflow.config	config.yaml
Paralelización	Sí	Sí
Reanudación	Sí	Sí
Gestión de dependencias	Docker o Conda	Conda o Apptainer
Generación del DAG	Sí	Sí

No será necesario implementar ambos gestores.

Cada nueva etapa deberá incorporarse al pipeline conforme se desarrolle. No será válido ejecutar todos los comandos manualmente y automatizarlos únicamente al finalizar el proyecto.
3.1. Herramientas bioinformáticas
Herramienta	Función
Nextflow / Snakemake	Automatización
fastp	Control de calidad y trimming
BWA-MEM	Alineamiento
SAMtools	Procesamiento de BAM
BCFtools	Variant calling y filtrado
SnpEff	Anotación funcional
PLINK 2	Genética poblacional y GWAS
Python	Integración y visualización
Pandas	Procesamiento de tablas
Matplotlib	Generación de gráficos
Git	Control de versiones

3.2. Recursos computacionales
Recurso	Recomendación
CPU	4–8 núcleos
RAM	8–16 GB
Almacenamiento	SSD
Espacio libre	30–60 GB como estimación inicial
GPU	No requerida
Sistema operativo	Linux o Windows con WSL2
Editor	Visual Studio Code

El espacio necesario dependerá del tamaño real de los FASTQ y del conjunto de genotipos publicados.

4. Día 1. Adquisición de datos, control de calidad y alineamiento
Objetivo bioinformático: obtener secuencias de ADN, establecer la identidad de las muestras y generar archivos BAM.

Objetivo de ingeniería: implementar las primeras reglas o procesos del pipeline y establecer sus dependencias.
4.1. Obtención de datos
Se utilizarán los datos públicos del proyecto 1002 Yeast Genomes, correspondiente al artículo:

Peter et al. (2018). Genome evolution across 1,011 Saccharomyces cerevisiae isolates. Nature.

Consultar artículo científico










Saccharomyces cerevisiae
Organismo de estudioGenoma nuclear de aproximadamente 12 Mb, distribuido en 16 cromosomas.


4.1.1. Archivos FASTQ
Descargar datos de secuenciación de genoma completo desde European Nucleotide Archive (ENA).
Característica	Descripción
Proyecto	ERP014555
Organismo	Saccharomyces cerevisiae
Formato	FASTQ.gz
Secuenciación	Whole-genome sequencing
Muestras iniciales	2
Muestras objetivo	10
Muestras adicionales	Hasta 20, opcional

Repositorio ENA – ERP014555

Se recomienda seleccionar cepas diploides, con secuenciación paired-end, fenotipo disponible y sin complicaciones importantes de ploidía.

Antes de descargar los FASTQ se deberá comprobar la correspondencia entre las muestras genómicas y fenotípicas.
4.1.2. Genoma de referencia
Descargar el genoma de referencia de la cepa S288C.
Característica	Descripción
Cepa	S288C
Ensamblaje	R64
Accession	GCF_000146045.2
Formato	FASTA
Cromosomas nucleares	16

Descargar desde NCBI
Cromosomas nucleares de la levadura
Representación esquemática de los tamaños relativos de los 16 cromosomas.
4.1.3. Anotaciones genómicas
Descargar el archivo GFF3 correspondiente a la misma versión del genoma de referencia.

Saccharomyces Genome Database

También podrá utilizarse el archivo GFF3 proporcionado por NCBI junto con el ensamblaje seleccionado.

Se deberá verificar que los nombres de los cromosomas y las coordenadas genómicas sean compatibles entre el FASTA y el GFF3.
4.1.4. Datos fenotípicos
Descargar el siguiente archivo del proyecto 1002 Yeast Genomes:
phenoMatrix_35ConditionsNormalizedByYPD.tab.gz


Repositorio de datos fenotípicos

Enlace al archivo de fenotipos

Seleccionar únicamente un fenotipo cuantitativo.
Posible fenotipo	Interpretación
Oxidative stress	Respuesta al estrés oxidativo
Osmotic stress	Respuesta al estrés osmótico
Heat stress	Tolerancia a temperaturas elevadas
Chemical resistance	Resistencia a compuestos químicos
Nutrient availability	Crecimiento bajo diferentes condiciones nutricionales

Los nombres exactos de las variables deberán identificarse inspeccionando el archivo original.
4.1.5. Genotipos publicados
Para realizar un GWAS con una población más grande, se utilizará uno de los conjuntos de genotipos publicados por los autores.
Archivo	Propósito
1011Matrix.gvcf.gz	Genotipos publicados
1011GWASMatrix.tar.gz	Datos para GWAS

Repositorio de variantes publicadas

No será necesario descargar ambos archivos. Se deberá seleccionar el que permita recuperar los genotipos de manera más sencilla y compatible con los recursos disponibles.

Los enlaces y nombres de archivos se conservan del proyecto original; su disponibilidad efectiva y formato deberán comprobarse antes de comenzar.
4.2. Identificación y correspondencia de muestras
Esta etapa será obligatoria antes de descargar los FASTQ.

Una misma cepa puede tener diferentes identificadores dependiendo del repositorio o archivo utilizado.
Ejemplo ilustrativo de la relación entre una cepa, sus secuencias y su fenotipo.
4.2.1. Construir una tabla de correspondencia
Utilizar los metadatos de ENA y las tablas suplementarias del artículo para generar el archivo:
sample_id_mapping.tsv


Ejemplo ilustrativo:
canonical_id	phenotype_id	run_accession	published_vcf_id
Strain_A	A	ERR001	A
Strain_B	B	ERR002	B
Strain_C	C	ERR003	C
Strain_D	D	ERR004	D

Los identificadores de este ejemplo son ficticios.

Para simplificar el proyecto se recomienda seleccionar cepas que dispongan de una sola corrida de secuenciación adecuada. Si se utilizan múltiples corridas de una misma cepa, deberán combinarse sus alineamientos.

No se deberán considerar dos corridas de una misma cepa como dos individuos independientes.
4.2.2. Generar el sample manifest
Crear un archivo que permita al pipeline identificar las muestras y localizar sus archivos.
config/samples.tsv


sample_id	fastq_1	fastq_2
Strain_A	ERR001_1.fastq.gz	ERR001_2.fastq.gz
Strain_B	ERR002_1.fastq.gz	ERR002_2.fastq.gz
Strain_C	ERR003_1.fastq.gz	ERR003_2.fastq.gz

Se deberá conservar adicionalmente la URL original de descarga y el identificador de ENA.

Seleccionar inicialmente dos cepas para comprobar el funcionamiento del pipeline y posteriormente ampliar el procesamiento a diez.
4.3. Preparación del genoma de referencia
Utilizar BWA y SAMtools para generar los índices correspondientes.

Se deberá verificar que estén presentes los 16 cromosomas nucleares.
Entrada	Salida
reference.fasta	Índices BWA
reference.fasta	reference.fasta.fai
annotation.gff3	Anotaciones compatibles

4.4. Control de calidad y preprocesamiento
Utilizar fastp para realizar simultáneamente el control de calidad y la limpieza de los archivos FASTQ.
Parámetro	Valor sugerido
Calidad Phred	Q20
Longitud mínima	50 bp
Eliminación de adaptadores	Sí
Conservación de pares	Obligatorio
Reporte HTML	Sí
Reporte JSON	Sí

Se deberán comparar el número de reads y las métricas de calidad antes y después del procesamiento.

No será obligatorio utilizar FastQC ni MultiQC, ya que fastp genera reportes de calidad antes y después del filtrado.
4.5. Alineamiento de secuencias
Alinear las secuencias procesadas contra el genoma de referencia completo mediante BWA-MEM.

Es indispensable incorporar los read groups correspondientes.
Campo	Ejemplo
ID	ERR001
SM	Strain_A
PL	ILLUMINA

El campo SM deberá coincidir con el identificador canónico de la cepa.

Por ejemplo:
bwa mem \
    -t 4 \
    -R '@RG\tID:ERR001\tSM:Strain_A\tPL:ILLUMINA' \
    reference.fasta \
    Strain_A_R1.clean.fastq.gz \
    Strain_A_R2.clean.fastq.gz


El identificador definido en SM será utilizado por BCFtools para identificar la muestra durante el llamado de variantes.
4.6. Procesamiento y calidad de los BAM
Utilizar SAMtools para ordenar los alineamientos, marcar duplicados mediante un procedimiento compatible, indexar los BAM y generar estadísticas básicas.
Indicador	Propósito
Mapping rate	Evaluar el alineamiento
Mean coverage	Evaluar profundidad
Properly paired reads	Evaluar consistencia de pares
Chromosome coverage	Comprobar cobertura genómica
Sample name	Validar identidad

Archivos esperados:
Strain_A.bam
Strain_A.bam.bai
Strain_A.flagstat.txt
Strain_A.coverage.tsv


4.7. Módulos del día 1
N.º	Módulo	Función
1	prepare_samples	Seleccionar y relacionar muestras
2	download_fastq	Descargar secuencias
3	prepare_reference	Preparar FASTA e índices
4	read_qc	Control de calidad y trimming
5	alignment	Alineamiento
6	bam_processing	Procesamiento y calidad del BAM

DAG acumulado — Día 1
Módulos acumulados6


Validación del día 1
0 de 7 requisitos
0%


[ ] Correspondencia de muestras establecida
[ ] FASTQ descargados correctamente
[ ] Genoma de referencia indexado
[ ] Reportes fastp generados
[ ] BAM ordenados e indexados
[ ] Identificadores SM correctos
[ ] Primer DAG generado


5. Día 2. Identificación, filtrado y anotación de variantes
Objetivo bioinformático: identificar variantes genéticas en los 16 cromosomas y determinar sus posibles consecuencias funcionales.

Objetivo de ingeniería: implementar procesos que reciban múltiples muestras y generar ramas independientes de análisis.
5.1. Variant calling
Utilizar BCFtools para identificar variantes genéticas a partir de los archivos BAM.

Se deberá realizar un llamado conjunto de variantes utilizando todos los BAM que hayan superado los criterios de calidad.

Herramientas:
- bcftools mpileup
- bcftools call
Se deberá configurar la ploidía diploide para las cepas seleccionadas y solicitar las métricas de profundidad y calidad genotípica necesarias para el filtrado.

El llamado podrá realizarse en una sola ejecución para los 16 cromosomas nucleares. No será obligatorio dividir el procesamiento por cromosoma.

Archivo de salida:
variants.raw.vcf.gz


5.2. Comprender el contenido del VCF
El VCF generado deberá contener los genotipos de todas las cepas seleccionadas.

Ejemplo simplificado:
CHROM	POS	REF	ALT	Strain_A	Strain_B	Strain_C
I	1050	A	G	0/0	0/1	1/1
I	2100	C	T	0/1	0/0	0/1
II	3500	G	A	1/1	0/1	0/0
III	4200	T	C	0/0	./.	1/1

Las últimas columnas corresponden a los genotipos de las muestras biológicas.
Genotipo	Interpretación	Dosificación ALT
0/0	Homocigoto de referencia	0
0/1	Heterocigoto	1
1/1	Homocigoto alternativo	2
./.	Genotipo faltante	NA

Extraer los identificadores de las muestras:
bcftools query -l variants.raw.vcf.gz


Comprobar que coincidan con los identificadores definidos en samples.tsv.
5.3. Normalización y filtrado de variantes
Utilizar BCFtools para normalizar las variantes, verificar los alelos de referencia y seleccionar SNPs bialélicos.

Se deberán aplicar los siguientes filtros iniciales.
Parámetro	Umbral sugerido
Variant quality (QUAL)	≥ 30
Genotype depth (DP)	≥ 5
Genotype quality (GQ)	≥ 20
Missing genotypes	≤ 10%
Tipo de variante	SNP
Número de alelos	Bialélico

Los genotipos que no cumplan con los criterios de profundidad o calidad deberán marcarse como faltantes antes de aplicar el filtro de missingness.

Ejemplo:
Muestra	Genotipo original	DP	Genotipo filtrado
Strain_A	0/0	25	0/0
Strain_B	0/1	3	./.
Strain_C	1/1	30	1/1

No se deberá convertir un genotipo de baja calidad en un genotipo homocigoto de referencia.
5.3.1. Estadísticas de filtrado
Generar una tabla que muestre el número de variantes antes y después del filtrado.
Variant retention
Ejemplo ilustrativo de los resultados esperadosRaw variants

150,000



Normalized variants

149,000



Quality filtering

132,000



Biallelic SNPs

115,000



Final variants

108,000




Archivos esperados:
variants.raw.vcf.gz
variants.filtered.vcf.gz
filtering_statistics.tsv


5.4. Anotación funcional
Utilizar SnpEff para identificar las posibles consecuencias funcionales de las variantes.

La base de datos utilizada deberá ser compatible con el ensamblaje y la nomenclatura cromosómica del genoma de referencia.

Se deberá obtener, como mínimo, la siguiente información.
Campo	Descripción
Variant ID	Identificador de variante
Chromosome	Cromosoma
Position	Posición
REF	Alelo de referencia
ALT	Alelo alternativo
Gene	Gen asociado
Consequence	Consecuencia funcional
Impact	Impacto predicho

Clasificar las variantes de acuerdo con su consecuencia funcional.
Consecuencia	Impacto esperado
Stop gained	HIGH
Missense variant	MODERATE
Synonymous variant	LOW
Intron variant	MODIFIER
Intergenic variant	MODIFIER

No deberán eliminarse las variantes sinónimas o intergénicas únicamente por su clasificación funcional.

Archivos esperados:
variants.annotated.vcf.gz
variant_annotations.tsv
annotation_summary.html


5.5. Módulos del día 2
N.º	Módulo	Función
7	joint_variant_calling	Llamado conjunto de variantes
8	filter_variants	Normalización y filtrado
9	annotate_variants	Anotación funcional

DAG acumulado — Día 2

Módulos anteriores

Módulos nuevos


Módulos acumulados9


Validación del día 2
0 de 7 requisitos
0%


[ ] Llamado de variantes en los 16 cromosomas
[ ] VCF multimuestreo generado
[ ] Identificadores del VCF verificados
[ ] Variantes normalizadas y filtradas
[ ] Estadísticas de filtrado disponibles
[ ] Anotaciones funcionales generadas
[ ] Segundo DAG generado


6. Día 3. Integración genotipo-fenotipo y GWAS
Objetivo bioinformático: identificar asociaciones estadísticas entre variantes genéticas y un fenotipo cuantitativo.

Objetivo de ingeniería: integrar diferentes ramas del pipeline, validar los datos de entrada y generar resultados automáticamente.
6.1. Preparación de los genotipos para GWAS
Se utilizarán dos conjuntos de genotipos.
Experimento	Genotipos	Propósito
A	VCF generado desde 10 cepas	Demostración del pipeline completo
B	Genotipos publicados de las cepas elegibles	GWAS poblacional principal

Para el experimento B se recomienda utilizar todas las cepas diploides elegibles con fenotipo disponible, siempre que los recursos computacionales lo permitan.

Los genotipos publicados deberán procesarse de manera independiente. No deberán concatenarse directamente con el VCF generado durante el día 2.
6.2. Control de calidad poblacional
Convertir los genotipos a un formato compatible con PLINK 2.

Se deberá configurar correctamente la nomenclatura de los 16 cromosomas de la levadura.
Parámetro	Umbral sugerido
Minor allele frequency (MAF)	≥ 0.05
Minor allele count (MAC)	≥ 5
Sample missingness	≤ 10%
Variant missingness	≤ 10%
SNPs bialélicos	Sí

No será necesario aplicar filtros de Hardy-Weinberg.

Los umbrales podrán adaptarse justificadamente para el experimento de diez cepas.
6.3. Análisis de componentes principales
Realizar LD pruning y posteriormente un PCA utilizando PLINK.

El PCA permitirá identificar posibles agrupamientos genéticos y considerar parcialmente la estructura poblacional durante el GWAS.
Principal Component Analysis
Ejemplo ilustrativo de agrupamientos genéticos identificados mediante PCA.
Para el GWAS poblacional se utilizarán inicialmente los primeros tres componentes principales como covariables.

Para el análisis exploratorio de diez cepas podrá utilizarse un número menor de componentes, dependiendo de los grados de libertad disponibles.

No será necesario calcular una matriz de parentesco ni implementar modelos lineales mixtos.
6.4. Integración de genotipos y fenotipos
Esta será una de las etapas más importantes del proyecto.

No se deberá ejecutar el GWAS hasta comprobar que los valores fenotípicos corresponden exactamente a las cepas genotipadas.
6.4.1. Extraer los identificadores genómicos
Para un archivo VCF:
bcftools query -l variants.filtered.vcf.gz


Ejemplo:
Strain_A
Strain_B
Strain_C
Strain_D


Si se han eliminado muestras durante el filtrado poblacional de PLINK, se deberán utilizar los identificadores del archivo FAM o PSAM definitivo.
6.4.2. Preparar los datos fenotípicos
Leer el archivo fenotípico original y reorganizarlo para que cada fila corresponda a una cepa.

Ejemplo:
phenotype_id	stress_growth
B	0.42
D	0.63
A	0.85
F	0.78
C	0.91
E	NA

Obsérvese que el orden de las muestras es diferente al del VCF.
6.4.3. Empatar las muestras mediante identificadores
Utilizar la tabla sample_id_mapping.tsv generada durante el día 1.
Tabla 1. Identificadores del VCF
vcf_sample_id
Strain_A
Strain_B
Strain_C
Strain_D

Join: vcf_sample_id = canonical_id
Tabla 2. Correspondencia de identificadores
canonical_id	phenotype_id
Strain_A	A
Strain_B	B
Strain_C	C
Strain_D	D

Join mediante phenotype_id
Tabla 3. Fenotipos originales
phenotype_id	stress_growth
B	0.42
D	0.63
A	0.85
F	0.78
C	0.91
E	NA


Tabla final integrada
VCF sample ID	Phenotype ID	Phenotype
Strain_A	A	0.85
Strain_B	B	0.42
Strain_C	C	0.91
Strain_D	D	0.63


6.4.4. Comprender el efecto de una integración incorrecta

Asignación incorrectaAsignación correcta

VCF sample	Genotipo	Fenotipo asignado
Strain_A	0/0	0.85
Strain_B	0/1	0.42
Strain_C	1/1	0.91
Strain_D	0/1	0.63

Los fenotipos corresponden a las cepas correctas.

El software podría ejecutar el GWAS sin generar ningún error, incluso si los fenotipos fueron asignados incorrectamente.

Por esta razón, la integración deberá realizarse mediante identificadores y no mediante la posición de las filas.
6.4.5. Integración mediante Python
Desarrollar un script denominado:
match_samples.py


El script deberá leer las tablas, validar la unicidad de los identificadores, realizar las uniones mediante merge() de Pandas, identificar muestras sin correspondencia y excluir aquellas que no dispongan de fenotipo válido.

Se recomienda utilizar:
merge(..., validate="one_to_one")



La cohorte final estará definida por:
\[
S_{\text{GWAS}}=
S_{\text{genotypes}}
\cap S_{\text{phenotypes}}
\cap S_{\text{covariates}}
\]

Solamente las cepas presentes en los tres conjuntos podrán incluirse en el análisis.
6.4.6. Preparar los archivos para PLINK
Generar el archivo de fenotipos:
phenotypes.plink.tsv


FID	IID	Phenotype
0	Strain_A	0.85
0	Strain_B	0.42
0	Strain_C	0.91
0	Strain_D	0.63

Generar también el archivo de covariables:
covariates.plink.tsv


FID	IID	PC1	PC2	PC3
0	Strain_A	0.12	'-0.08	0.03
0	Strain_B	'-0.14	0.03	0.01
0	Strain_C	0.15	'-0.02	0.05
0	Strain_D	0.02	0.05	'-0.02

Los valores anteriores son ilustrativos. Los identificadores FID e IID deberán coincidir con los archivos reales generados por PLINK.
6.4.7. Validación automática
El módulo de integración deberá impedir la ejecución del GWAS si existen identificadores duplicados, correspondencias ambiguas o inconsistencias entre genotipos, fenotipos y covariables.
#chatgpt-mermaid-_r_1hn_{font-family:-apple-system-body,ui-sans-serif,-apple-system,system-ui,"Segoe UI",Helvetica,"Apple Color Emoji",Arial,sans-serif,"Segoe UI Emoji","Segoe UI Symbol";font-size:16px;fill:rgb(13, 13, 13);}@keyframes edge-animation-frame{from{stroke-dashoffset:0;}}@keyframes dash{to{stroke-dashoffset:0;}}#chatgpt-mermaid-_r_1hn_ .edge-animation-slow{stroke-dasharray:9,5!important;stroke-dashoffset:900;animation:dash 50s linear infinite;stroke-linecap:round;}#chatgpt-mermaid-_r_1hn_ .edge-animation-fast{stroke-dasharray:9,5!important;stroke-dashoffset:900;animation:dash 20s linear infinite;stroke-linecap:round;}#chatgpt-mermaid-_r_1hn_ .error-icon{fill:rgb(243, 243, 243);}#chatgpt-mermaid-_r_1hn_ .error-text{fill:rgb(13, 13, 13);stroke:rgb(13, 13, 13);}#chatgpt-mermaid-_r_1hn_ .edge-thickness-normal{stroke-width:1px;}#chatgpt-mermaid-_r_1hn_ .edge-thickness-thick{stroke-width:3.5px;}#chatgpt-mermaid-_r_1hn_ .edge-pattern-solid{stroke-dasharray:0;}#chatgpt-mermaid-_r_1hn_ .edge-thickness-invisible{stroke-width:0;fill:none;}#chatgpt-mermaid-_r_1hn_ .edge-pattern-dashed{stroke-dasharray:3;}#chatgpt-mermaid-_r_1hn_ .edge-pattern-dotted{stroke-dasharray:2;}#chatgpt-mermaid-_r_1hn_ .marker{fill:rgb(143, 143, 143);stroke:rgb(143, 143, 143);}#chatgpt-mermaid-_r_1hn_ .marker.cross{stroke:rgb(143, 143, 143);}#chatgpt-mermaid-_r_1hn_ svg{font-family:-apple-system-body,ui-sans-serif,-apple-system,system-ui,"Segoe UI",Helvetica,"Apple Color Emoji",Arial,sans-serif,"Segoe UI Emoji","Segoe UI Symbol";font-size:16px;}#chatgpt-mermaid-_r_1hn_ p{margin:0;}#chatgpt-mermaid-_r_1hn_ .label{font-family:-apple-system-body,ui-sans-serif,-apple-system,system-ui,"Segoe UI",Helvetica,"Apple Color Emoji",Arial,sans-serif,"Segoe UI Emoji","Segoe UI Symbol";color:rgb(13, 13, 13);}#chatgpt-mermaid-_r_1hn_ .cluster-label text{fill:rgb(13, 13, 13);}#chatgpt-mermaid-_r_1hn_ .cluster-label span{color:rgb(13, 13, 13);}#chatgpt-mermaid-_r_1hn_ .cluster-label span p{background-color:transparent;}#chatgpt-mermaid-_r_1hn_ .label text,#chatgpt-mermaid-_r_1hn_ span{fill:rgb(13, 13, 13);color:rgb(13, 13, 13);}#chatgpt-mermaid-_r_1hn_ .node rect,#chatgpt-mermaid-_r_1hn_ .node circle,#chatgpt-mermaid-_r_1hn_ .node ellipse,#chatgpt-mermaid-_r_1hn_ .node polygon,#chatgpt-mermaid-_r_1hn_ .node path{fill:rgb(222, 234, 251);stroke:rgb(83, 154, 248);stroke-width:1px;}#chatgpt-mermaid-_r_1hn_ .rough-node .label text,#chatgpt-mermaid-_r_1hn_ .node .label text,#chatgpt-mermaid-_r_1hn_ .image-shape .label,#chatgpt-mermaid-_r_1hn_ .icon-shape .label{text-anchor:middle;}#chatgpt-mermaid-_r_1hn_ .node .katex path{fill:#000;stroke:#000;stroke-width:1px;}#chatgpt-mermaid-_r_1hn_ .rough-node .label,#chatgpt-mermaid-_r_1hn_ .node .label,#chatgpt-mermaid-_r_1hn_ .image-shape .label,#chatgpt-mermaid-_r_1hn_ .icon-shape .label{text-align:center;}#chatgpt-mermaid-_r_1hn_ .node.clickable{cursor:pointer;}#chatgpt-mermaid-_r_1hn_ .root .anchor path{fill:rgb(143, 143, 143)!important;stroke-width:0;stroke:rgb(143, 143, 143);}#chatgpt-mermaid-_r_1hn_ .arrowheadPath{fill:rgb(143, 143, 143);}#chatgpt-mermaid-_r_1hn_ .edgePath .path{stroke:rgb(143, 143, 143);stroke-width:1px;}#chatgpt-mermaid-_r_1hn_ .flowchart-link{stroke:rgb(143, 143, 143);fill:none;}#chatgpt-mermaid-_r_1hn_ .edgeLabel{background-color:rgb(252, 252, 252);text-align:center;}#chatgpt-mermaid-_r_1hn_ .edgeLabel p{background-color:rgb(252, 252, 252);}#chatgpt-mermaid-_r_1hn_ .edgeLabel rect{opacity:0.5;background-color:rgb(252, 252, 252);fill:rgb(252, 252, 252);}#chatgpt-mermaid-_r_1hn_ .labelBkg{background-color:rgba(252, 252, 252, 0.5);}#chatgpt-mermaid-_r_1hn_ .cluster rect{fill:rgb(243, 243, 243);stroke:rgba(0, 0, 0, 0.1);stroke-width:1px;}#chatgpt-mermaid-_r_1hn_ .cluster text{fill:rgb(13, 13, 13);}#chatgpt-mermaid-_r_1hn_ .cluster span{color:rgb(13, 13, 13);}#chatgpt-mermaid-_r_1hn_ div.mermaidTooltip{position:absolute;text-align:center;max-width:200px;padding:2px;font-family:-apple-system-body,ui-sans-serif,-apple-system,system-ui,"Segoe UI",Helvetica,"Apple Color Emoji",Arial,sans-serif,"Segoe UI Emoji","Segoe UI Symbol";font-size:12px;background:rgb(243, 243, 243);border:1px solid rgba(0, 0, 0, 0.1);border-radius:2px;pointer-events:none;z-index:100;}#chatgpt-mermaid-_r_1hn_ .flowchartTitleText{text-anchor:middle;font-size:18px;fill:rgb(13, 13, 13);}#chatgpt-mermaid-_r_1hn_ rect.text{fill:none;stroke-width:0;}#chatgpt-mermaid-_r_1hn_ .icon-shape,#chatgpt-mermaid-_r_1hn_ .image-shape{background-color:rgb(252, 252, 252);text-align:center;}#chatgpt-mermaid-_r_1hn_ .icon-shape p,#chatgpt-mermaid-_r_1hn_ .image-shape p{background-color:rgb(252, 252, 252);padding:2px;}#chatgpt-mermaid-_r_1hn_ .icon-shape .label rect,#chatgpt-mermaid-_r_1hn_ .image-shape .label rect{opacity:0.5;background-color:rgb(252, 252, 252);fill:rgb(252, 252, 252);}#chatgpt-mermaid-_r_1hn_ .label-icon{display:inline-block;height:1em;overflow:visible;vertical-align:-0.125em;}#chatgpt-mermaid-_r_1hn_ .node .label-icon path{fill:currentColor;stroke:revert;stroke-width:revert;}#chatgpt-mermaid-_r_1hn_ .node .neo-node{stroke:rgb(83, 154, 248);}#chatgpt-mermaid-_r_1hn_ [data-look="neo"].node rect,#chatgpt-mermaid-_r_1hn_ [data-look="neo"].cluster rect,#chatgpt-mermaid-_r_1hn_ [data-look="neo"].node polygon{stroke:url(#chatgpt-mermaid-_r_1hn_-gradient);filter:drop-shadow( 1px 2px 2px rgba(185,185,185,1));}#chatgpt-mermaid-_r_1hn_ [data-look="neo"].swimlane.cluster rect{filter:none;}#chatgpt-mermaid-_r_1hn_ [data-look="neo"].node path{stroke:url(#chatgpt-mermaid-_r_1hn_-gradient);stroke-width:1px;}#chatgpt-mermaid-_r_1hn_ [data-look="neo"].node .outer-path{filter:drop-shadow( 1px 2px 2px rgba(185,185,185,1));}#chatgpt-mermaid-_r_1hn_ [data-look="neo"].node .neo-line path{stroke:rgb(83, 154, 248);filter:none;}#chatgpt-mermaid-_r_1hn_ [data-look="neo"].node circle{stroke:url(#chatgpt-mermaid-_r_1hn_-gradient);filter:drop-shadow( 1px 2px 2px rgba(185,185,185,1));}#chatgpt-mermaid-_r_1hn_ [data-look="neo"].node circle .state-start{fill:#000000;}#chatgpt-mermaid-_r_1hn_ [data-look="neo"].icon-shape .icon{fill:url(#chatgpt-mermaid-_r_1hn_-gradient);filter:drop-shadow( 1px 2px 2px rgba(185,185,185,1));}#chatgpt-mermaid-_r_1hn_ [data-look="neo"].icon-shape .icon-neo path{stroke:url(#chatgpt-mermaid-_r_1hn_-gradient);filter:drop-shadow( 1px 2px 2px rgba(185,185,185,1));}#chatgpt-mermaid-_r_1hn_ .node text{font-size:14px;font-weight:600;letter-spacing:normal;fill:rgb(0, 79, 153);}#chatgpt-mermaid-_r_1hn_ .edgeLabels text{font-size:13px;font-weight:600;letter-spacing:-0.08px;fill:rgb(0, 79, 153);}#chatgpt-mermaid-_r_1hn_ .node tspan[font-weight="normal"],#chatgpt-mermaid-_r_1hn_ .edgeLabels tspan[font-weight="normal"]{font-weight:600;}#chatgpt-mermaid-_r_1hn_ .edgeLabel .label rect{opacity:1;rx:13px;ry:13px;fill:rgb(245, 250, 255);stroke:rgb(206, 219, 229);stroke-width:1px;}#chatgpt-mermaid-_r_1hn_ .node rect,#chatgpt-mermaid-_r_1hn_ .node circle,#chatgpt-mermaid-_r_1hn_ .node ellipse,#chatgpt-mermaid-_r_1hn_ .node polygon,#chatgpt-mermaid-_r_1hn_ .node path{fill:rgb(229, 243, 255);stroke:rgba(0, 0, 0, 0.1);stroke-width:1px;}#chatgpt-mermaid-_r_1hn_ .node rect{rx:16px;ry:16px;}#chatgpt-mermaid-_r_1hn_ .mermaid-decision .label-container{fill:rgb(245, 250, 255);stroke:rgb(206, 219, 229);stroke-dasharray:2,2;}#chatgpt-mermaid-_r_1hn_ .edgePaths .flowchart-link{stroke:rgb(143, 143, 143);stroke-width:1px;stroke-linecap:round;stroke-linejoin:round;}#chatgpt-mermaid-_r_1hn_ .marker{fill:rgb(143, 143, 143);stroke:rgb(143, 143, 143);}#chatgpt-mermaid-_r_1hn_ :root{--mermaid-font-family:-apple-system-body,ui-sans-serif,-apple-system,system-ui,"Segoe UI",Helvetica,"Apple Color Emoji",Arial,sans-serif,"Segoe UI Emoji","Segoe UI Symbol";}GenotypesValidate sample matchingPhenotypesPCA covariatesValidation passed?Run GWASStop pipelineYesNo





Archivos esperados:
matched_samples.tsv
excluded_samples.tsv
phenotypes.plink.tsv
covariates.plink.tsv
sample_matching_report.tsv


6.5. Genome-Wide Association Study
Realizar un GWAS mediante regresión lineal ajustada por componentes principales.

El modelo estadístico será:
\[
Y_i=\beta_0+\beta_1G_i+
\sum_{k=1}^{K}\gamma_kPC_{ik}
+\varepsilon_i
\]

Variable	Descripción
\(Y_i\)	Fenotipo de la cepa
\(G_i\)	Dosificación del alelo evaluado
\(\beta_0\)	Intercepto
\(\beta_1\)	Efecto genético estimado
\(PC_{ik}\)	Componente principal
\(\gamma_k\)	Efecto de la covariable
\(\varepsilon_i\)	Error residual

Para cada SNP se evaluarán las siguientes hipótesis:
\[
H_0:\beta_1=0
\]

\[
H_1:\beta_1\neq0
\]

El análisis deberá realizarse utilizando PLINK 2.
6.5.1. Resultados estadísticos
Obtener, como mínimo:
Campo	Descripción
CHROM	Cromosoma
POS	Posición
SNP_ID	Identificador
Effect allele	Alelo evaluado
N	Número de muestras
BETA	Efecto estimado
SE	Error estándar
P	Valor p

6.5.2. Corrección por comparaciones múltiples
Aplicar la corrección de Bonferroni:
\[
\alpha_{\text{corrected}}=\frac{0.05}{M}
\]

Donde \(M\) representa el número de SNPs efectivamente evaluados.
Calculadora de Bonferroni
Número de variantes evaluadas
Umbral de valor p5.000e-7

−log₁₀(p)6.301



La ausencia de variantes estadísticamente significativas no deberá considerarse automáticamente un error del pipeline.
6.6. Visualización de resultados
6.6.1. Manhattan plot
Generar un Manhattan plot que represente los 16 cromosomas nucleares.
Manhattan plot
Ejemplo ilustrativo, no corresponde a resultados reales del dataset.
El gráfico deberá mostrar las posiciones genómicas, los cromosomas, los valores de significancia y el umbral de Bonferroni.
6.6.2. QQ plot
Evaluar la distribución de los valores p observados respecto a los esperados bajo la hipótesis nula.
Quantile–Quantile plot
Ejemplo ilustrativo de una distribución con desviación en los valores p más extremos.
6.6.3. Asociación entre genotipo y fenotipo
Seleccionar la variante con el menor valor p y representar la distribución fenotípica de acuerdo con su genotipo.
Phenotype by genotype
Ejemplo ilustrativo de un posible efecto genético.
6.7. Interpretación biológica
Seleccionar las diez variantes con los menores valores p.

Relacionarlas con sus anotaciones funcionales mediante un identificador único:
CHROM:POS:REF:ALT


Se podrá utilizar SnpEff para anotar los SNPs principales del GWAS poblacional, siempre que sus coordenadas y alelos sean compatibles con el genoma de referencia.

Generar una tabla como la siguiente:
Variant ID	Gene	Consequence	Beta	P-value
I:1050:A:G	Gene_A	Missense	0.21	0.00003
IV:8200:C:T	Gene_B	Synonymous	'-0.17	0.00012
V:9300:G:A	Gene_C	Upstream	0.32	0.00001

Los valores son ilustrativos.

Consultar la función biológica de hasta tres genes candidatos mediante SGD y discutir su posible relación con el fenotipo seleccionado.

No será necesario realizar análisis de enriquecimiento funcional.

Si ninguna variante supera el umbral de significancia, deberán describirse como variantes priorizadas o exploratorias, no como asociaciones confirmadas.
6.8. Módulos del día 3
N.º	Módulo	Función
10	prepare_published_genotypes	Preparar genotipos publicados
11	population_qc	Filtrado poblacional
12	pca	Estructura genética
13	match_samples	Integración y validación
14	gwas	Análisis de asociación
15	report_results	Visualización e interpretación

DAG acumulado — Día 3

Módulos anteriores

Módulos nuevos

La conexión discontinua representa la ejecución adicional del GWAS exploratorio con los genotipos generados desde FASTQ. Ambos conjuntos se procesan independientemente.
Módulos acumulados15


Validación del día 3
0 de 9 requisitos
0%


[ ] Genotipos publicados preparados
[ ] Filtrado poblacional realizado
[ ] PCA generado
[ ] Correspondencia genotipo-fenotipo validada
[ ] GWAS ejecutado
[ ] Corrección de Bonferroni aplicada
[ ] Manhattan plot y QQ plot generados
[ ] Variantes principales anotadas
[ ] DAG final generado


7. Evolución de la arquitectura del pipeline
Al finalizar cada día, los estudiantes deberán generar y conservar una versión actualizada del DAG.
Crecimiento acumulado del pipeline
Día 1. Datos y alineamiento

6

6


Día 2. Variantes y anotación

9

6

3


Día 3. GWAS

15

9

6



Módulos anteriores

Módulos nuevos


Día	Conceptos de ingeniería
1	Entradas, salidas, dependencias y paralelización por muestra
2	Procesos con múltiples entradas y ramas independientes
3	Integración de ramas, validación automática y reportes

7.1. Generación del DAG mediante Snakemake
snakemake --dag | dot -Tsvg > dag.svg


Simulación de la ejecución:
snakemake --dry-run


Ejecución:
snakemake --cores 4


7.2. Generación del DAG mediante Nextflow
nextflow run main.nf \
    -with-dag dag.html \
    -with-report report.html \
    -with-trace trace.tsv


Reanudación:
nextflow run main.nf -resume


Los comandos deberán adaptarse a la versión instalada y al entorno de dependencias seleccionado.
8. Estructura del proyecto
Se recomienda utilizar una estructura simplificada.
fastq-to-gwas/
│
├── README.md
├── .gitignore
│
├── main.nf / Snakefile
├── nextflow.config / config.yaml
│
├── config/
│   ├── samples.tsv
│   └── sample_id_mapping.tsv
│
├── modules/
│   ├── preprocessing/
│   ├── alignment/
│   ├── variants/
│   └── gwas/
│
├── scripts/
│   ├── prepare_samples.py
│   ├── match_samples.py
│   └── visualize_results.py
│
├── environments/
│
├── data/
│   ├── raw/
│   ├── reference/
│   ├── phenotypes/
│   ├── metadata/
│   └── published_variants/
│
├── results/
│   ├── qc/
│   ├── alignment/
│   ├── variants/
│   ├── annotation/
│   ├── population/
│   ├── gwas/
│   └── figures/
│
├── logs/
│
└── docs/
    ├── dag_day1.svg
    ├── dag_day2.svg
    └── dag_day3.svg


Los archivos FASTQ, BAM y VCF de gran tamaño no deberán subirse directamente a GitHub.
9. Cronograma de trabajo

Día 1
Día 2
Día 3

Selección de muestras



Descarga de datos



QC y trimming



Alineamiento



Variant calling



Filtrado



Anotación



Genotipos publicados



PCA y sample matching



GWAS



Reporte final



Distribución orientativa. Algunas descargas y procesos podrán ejecutarse en paralelo o durante la noche.
Día	Actividades	Trabajo activo estimado
1	Datos, workflow, QC y alineamiento	5–7 horas
2	Variant calling, filtrado y anotación	4–6 horas
3	PCA, integración, GWAS y reporte	5–7 horas
Total		14–20 horas

Los tiempos de descarga y procesamiento computacional son adicionales y dependerán del equipo.
10. Visualizaciones obligatorias
N.º	Visualización
1	Variantes antes y después del filtrado
2	Distribución de consecuencias funcionales
3	PCA
4	Manhattan plot
5	QQ plot
6	Genotipo vs. fenotipo

Adicionalmente, se deberán entregar los reportes generados por fastp y los tres DAGs acumulados.
11. Entregables
Entregable	Descripción
Repositorio GitHub	Código completo
Nextflow o Snakemake	Pipeline ejecutable
README	Instalación y ejecución
DAGs	Tres diagramas acumulados
Sample manifest	Muestras y archivos FASTQ
Sample ID mapping	Correspondencia de identificadores
Sample matching report	Integración genotipo-fenotipo
VCF filtrado	Variantes identificadas
VCF anotado	Consecuencias funcionales
Resultados GWAS	Tabla de asociaciones
Visualizaciones	Seis gráficos
Reporte científico	Metodología, resultados y discusión

12. Estructura del reporte científico
El reporte deberá tener una extensión sugerida de cuatro a seis páginas, sin contar anexos.
Sección	Contenido
Introducción	Contexto biológico
Objetivo	Propósito del proyecto
Datos	Origen y selección de muestras
Metodología	Pipeline y herramientas
Arquitectura	Evolución de los DAGs
Integración	Correspondencia genotipo-fenotipo
Resultados	Variantes, anotaciones y GWAS
Discusión	Interpretación y limitaciones
Conclusiones	Principales resultados
Referencias	Artículos y repositorios

13. Criterios de evaluación
Adquisición y preparación de datos



10%

Control de calidad y alineamiento



10%

Variant calling



10%

Filtrado de variantes



10%

Anotación funcional



10%

Integración genotipo-fenotipo



15%

PCA y GWAS



15%

Automatización y DAGs



15%

Reporte e interpretación



5%


Total

100%


Serán requisitos indispensables la implementación mediante Nextflow o Snakemake y la correcta correspondencia entre las muestras genómicas y fenotípicas.
14. Resultado esperado
Al finalizar los tres días, los estudiantes deberán haber desarrollado un sistema capaz de procesar datos crudos de secuenciación, identificar variantes genéticas, aplicar filtros de calidad, realizar anotaciones funcionales e integrar genotipos y fenotipos para ejecutar un GWAS.
Input data
FASTQ · FASTA · GFF3 · Phenotypes · Published genotypes


Nextflow / Snakemake
Workflow orchestrationData acquisition


Read QC


Alignment


Variant calling


Variant filtering


Functional annotation


Population genetics


Sample matching


GWAS


Visualization




Configuration · Dependencies · Logs · Reproducibility

Scientific results
Variants · Associations · Candidate genes · Reports



Consideraciones para que realmente pueda terminarse en tres días
Yo conservaría esta versión como proyecto final reducido, pero proporcionaría a los estudiantes desde el principio una tabla de correspondencia de muestras previamente verificada y un entorno con las herramientas instaladas.

La búsqueda de identificadores reales, las descargas y la configuración de SnpEff pueden consumir varias horas sin aportar necesariamente nuevos conocimientos a estas alturas del curso.

Tampoco exigiría que encontraran asociaciones estadísticamente significativas. El análisis de diez cepas desde FASTQ tendrá una potencia estadística muy limitada, y el ajuste por PCA no garantiza controlar completamente el parentesco entre cepas.

La duración propuesta es viable como objetivo de trabajo, pero no está comprobada mediante una ejecución real del dataset. Antes de asignarlo, sería conveniente verificar los enlaces, el tamaño de los archivos, la correspondencia de las muestras y la disponibilidad de los genotipos publicados.

La reducción debe estar en la complejidad del proyecto, no en la integridad del pipeline. Así los estudiantes podrán experimentar prácticamente todo el ciclo de un análisis bioinformático de genoma completo sin tener que desarrollar los 63 módulos del proyecto original.