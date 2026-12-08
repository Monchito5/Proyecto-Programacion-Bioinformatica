# Baseline Module Audit (Modules 1–15)

**Repository:** `Proyecto-Programacion-Bioinformatica`  
**Audit Date:** 2026-12-07  
**Baseline Branch / Commit:** `master` (`d879f4c`)  
**Standards:** `01`–`10_*.md`, `AGENTS.md`, `reglas_codigo.md`, `reglas_github.md`

---

## Summary Table

| # | Module | Rule / Script | Declared Outputs | RF / RNF / QG | Verdict | Key Defects Found | Target Task |
|---:|---|---|---|---|---|---|---|
| 1 | `prepare_samples` | `samples.smk` / `scripts/validate_manifest.py` | `results/samples/manifest.validado` | RF-01, RNF-05, RNF-06, QG-01 | **PARTIAL** | Missing `environments/workflow.yaml`; invokes `python scripts/validate_manifest.py` instead of `-m scripts.validate_manifest`; `samples.smk` hardcodes `config/samples.tsv`; `config/samples.tsv` has 1 row vs `pilot_n: 2`; `validate_manifest.py` allows ploidy 1–5 while calling needs 1–2. | T3 |
| 2 | `download_fastq` | `fastq.smk` / `scripts/download_ena_fastq.py` | `data/raw/fastq/{sample}_R1.fastq.gz`, `_R2.fastq.gz` | RF-02, RNF-01, RNF-05, QG-02 | **PARTIAL** | Missing `environments/workflow.yaml`; invokes `python scripts/...`; hardcodes paths; `process_sample()` calls `ena_metadata()` twice (once per mate); no offline simulation mode. | T3, T5, T7, T8 |
| 3 | `prepare_reference` | `reference.smk` / `scripts/download_reference.py` | `s288c.fa`, `.gff3`, `.fai`, `.bwt`, `.amb`, `.ann`, `.pac`, `.sa` | RF-03, RNF-01, RNF-05, QG-04 | **PARTIAL** | `alignment.yaml` lacks `python=3.11`; `.part.gz` temp file left behind after decompression; `index_fasta()` lacks `run_fn` injection; indexing coupled to download instead of shared indexing rule. | T3, T4, T7, T8 |
| 4 | `read_qc` | `read_qc.smk` / `scripts/run_fastp.py` | `results/qc/fastp/{sample}_R{1,2}.clean.fastq.gz`, `.html`, `.json` | RF-04, RNF-03, RNF-04, QG-03 | **FAIL** | `fastp.yaml` lacks `python=3.11`; `read_qc.smk` hardcodes `data/raw/fastq/` and passes literal `"{config[fastp][...]}"` strings; `--detect-adapter-for-pe` always passed ignoring config boolean; `run_fastp.py` hardcodes `--thread 1` and lacks `run_fn`. | T3, T8 |
| 5 | `alignment` | `alignment.smk` / `scripts/run_alignment.py` | `results/alignment/{sample}.aligned.bam`, `.bai` | RF-05, RNF-04, QG-05 | **FAIL** | `alignment.yaml` lacks `python=3.11`; `alignment.smk` hardcodes `data/reference/s288c.fa`, ignores index inputs (race risk), hardcodes RG `ID={sample}` and `PL=ILLUMINA` instead of manifest columns; unused `read_group_for` in `Snakefile`. | T3, T7, T8 |
| 6 | `bam_processing` | `bam_processing.smk` / `scripts/run_bam_processing.py` | `results/alignment/{sample}.sorted.bam`, `.bai`, `.flagstat.txt`, `.coverage.tsv` | RF-06, RNF-04, RNF-05, QG-05 | **FAIL** | Runs `samtools sort` (coordinate) instead of `sort -n` (queryname) before `fixmate -m`; omits coordinate sort after `fixmate` before `markdup`; uses `markdup -r` (deletes duplicates silently); omits `samtools quickcheck`; invokes `flagstat` and `coverage` twice each; `{threads}` not passed. | T3, T8 |
| 7 | `joint_variant_calling` | `variants.smk` / `scripts/run_variant_calling.py` | `results/variants/variants.raw.vcf.gz` (missing `.tbi`) | RF-07, RNF-06, QG-06 | **FAIL** | `variants.yaml` lacks `python=3.11`; `variants.smk` passes literal `"{config[variants][...]}"` strings and uses global `--ploidy 2` fallback; `run_variant_calling.py` runs `mpileup` twice (first with `text=True` on binary BCF output -> crash); omits `-a FORMAT/AD,FORMAT/DP` and `-f GQ`; ignores manifest per-sample ploidy (`--ploidy-file`/`--samples-file`); omits `bcftools index -t`; unused `--min-qual`. | T3, T8 |
| 8 | `filter_variants` | `filter_variants.smk` / `scripts/run_variant_filtering.py` | `results/variants/variants.filtered.vcf.gz`, `filtering_statistics.tsv` (missing `.tbi`) | RF-08, RNF-06, QG-07 | **FAIL** | `filter_variants.smk` passes literal `"{config[variants][...]}"` strings and hardcodes reference; uses site-level `MIN(DP)>=dp && MIN(GQ)>=gq` instead of `+setGT` to mark low-quality GTs as missing (`.`); `max_missing` (`F_MISSING`) filter never applied; lacks per-step before/after counts and output `.tbi` index. | T3, T8 |
| 9 | `annotate_variants` | `annotate_variants.smk` / `scripts/run_snpeff.py` | `results/annotation/variants.annotated.vcf.gz`, `variant_annotations.tsv` | RF-09, RNF-02, RNF-04, QG-08 | **FAIL** | `snpeff.yaml` lacks `python=3.11` and `htslib`; `genome_name="REPLACE_WITH_REAL_SNPEFF_GENOME"` placeholder; runs `snpEff ann` twice (writes `bytes` to text `open()` -> `TypeError`); writes plain text to `.vcf.gz` without `bgzip`/`tabix`; lacks `-Xmx512m` and `--config`; `extraer_ann()` parses only first comma-separated `ANN=` entry and uses non-standard columns. | T3, T7, T8 |
| 10 | `prepare_published_genotypes` | `population.smk` / `scripts/prepare_published_genotypes.py` | `data/published_variants/1011GWASMatrix.{bed,bim,fam}` | RF-10, RNF-12, QG-09 | **FAIL** | `plink.yaml` lacks `python=3.11`; `population.smk` declares raw matrix inputs as rule `output:` (Snakemake deletes inputs!); `prepare_published_genotypes.py` checks `.bim` col 2 assuming sample IDs, ignores `.fam` whitespace IIDs, and does not separate CNV/non-ACGT markers into SNP-only `genotypes.snps.*` + `published_genotypes_validation.tsv`. | T3, T8 |
| 11 | `population_qc` | `population.smk` / `scripts/run_plink_qc.py` | `results/population/1011GWASMatrix.qc.{bed,bim,fam}` | RF-11, RNF-07, QG-10 | **FAIL** | `population.smk` passes literal `"{config[population][...]}"` strings, depends on raw matrix instead of `genotypes.snps.*`, hardcodes `1011GWASMatrix`; `run_plink_qc.py` omits `--chr-set 16 no-xy`, `--threads`, `--memory`. | T3, T8 |
| 12 | `pca` | `population.smk` / `scripts/run_pca.py` | `results/population/1011GWASMatrix.qc.eigenvec`, `.eigenval` | RF-11, RNF-07, QG-10 | **FAIL** | Output mismatch: produces `.qc.eigenvec` while `rule all` & `match_samples` expect `.qc.pca.eigenvec`; literal `"{config[population][pca_components]}"`; LD params hardcoded in rule; `run_pca.py` passes invalid `"vars"` token to `plink2 --pca` and omits `--chr-set 16 no-xy`, `--threads`, `--memory`. | T3, T8 |
| 13 | `match_samples` | `population.smk` / `scripts/match_samples.py` | `matched_samples.tsv`, `excluded_samples.tsv`, `phenotypes.plink.tsv`, `covariates.plink.tsv`, `sample_matching_report.tsv` | RF-12, RNF-05, RNF-06, QG-11 | **FAIL** | Missing `environments/workflow.yaml`; literal `"{config[gwas][phenotype_column]}"`; hardcodes mapping & real pheno path; `match_samples.py` expects TSV `published_id` column when passed whitespace `.fam`, joins PCs on `canonical_id` instead of `published_id`, writes `FID=0, IID=canonical_id` instead of `.fam` FID/published_id, and omits `#FID IID <pheno>` header. | T3, T8 |
| 14 | `gwas` | `population.smk` / `scripts/run_gwas.py` | `results/gwas/{config[gwas][phenotype_column]}.glm.linear` | RF-13, RF-14, RNF-10, QG-12 | **FAIL** | `plink.yaml` lacks `python=3.11` & `pandas`; literal `{config[gwas][phenotype_column]}` in `output:` and `shell:`; PLINK 2 output naming (`<prefix>.<pheno>.glm.linear`) not modeled; typo `--glm hide-codar` instead of `hide-covar`; omits `--chr-set 16 no-xy`, `--covar-variance-standardize`, `--pheno-name`, `--threads`, `--memory`; omits RF-14 Bonferroni summary & significant hits TSV. | T3, T8 |
| 15 | `report_results` | `report.smk` / `scripts/plot_results.py` | `directory("results/figures")`, `results/report/final_summary.md` | RF-15, RF-16, RNF-10, QG-13 | **FAIL** | Literal `{config[gwas][phenotype_column]}` in `input:` and `params:`; uses `directory("results/figures")` instead of explicit 6 figure outputs; `plot_annotation` reads `ANN_Effect` instead of `impact`/`consequence`; Manhattan plot lacks cumulative chromosome offsets & Bonferroni line; `final_summary.md` lacks mode banner, GWAS metrics, and simulation truth recovery. | T3, T8 |

---

## Cross-Cutting Infrastructure & Repo Defects

1. **Packaging / Imports (`scripts/*.py`):** Scripts import `from scripts.lib.contracts import ...` while rules call `python scripts/<name>.py` (fails without `PYTHONPATH=.` or `-m`). Missing `scripts/__init__.py`, `scripts/lib/__init__.py`, and `pyproject.toml`.
2. **Conda Environments (`environments/*.yaml`):** Tool environments omit `python=3.11` (and `pandas`/`htslib` where needed), lack pinned versions, and include `defaults` channel. `environments/workflow.yaml` is missing.
3. **Snakemake Config Interpolation:** `"{config[...]}"` literal strings appear across `read_qc.smk`, `variants.smk`, `filter_variants.smk`, `population.smk`, `report.smk`, and `Snakefile`.
4. **Placeholder & Ad-hoc Files:** `config/bcftools_samples_ploidy.tsv` contains only comments; `config/samples.tsv` has only 1 sample while `pilot_n: 2`; `data/phenotypes/{pheno,pcs}_synthetic.tsv` are ad-hoc fixtures outside `tests/data_tiny/`.
5. **Repo Hygiene:** `.gitignore` omits `data/simulated/` and `.atl/`; `.gitattributes` is missing.

---

## Baseline Tool Outputs (Before Fixes)

Observed on 2026-12-07 in WSL2 `yeast-workflow` (`snakemake 9.27.2`, `python 3.11.18`, `pytest 9.2.0`):

1. `snakemake --lint` (exit code `1`):
   - `prepare_published_genotypes`: `Param prefix is a prefix of input or output file but hardcoded`
   - `gwas`: `Shell command directly uses variable config from outside of the rule`
2. `snakemake -n --cores 4` (exit code `1`):
   - `MissingInputException in rule match_samples` (`workflow/rules/population.smk` line 61): missing `results/population/1011GWASMatrix.qc.pca.eigenvec` (produced by `pca` as `.qc.eigenvec`) and `data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz`.
3. `python -m pytest -q tests/unit` (exit code `0`):
   - `52 passed in 7.47s` (unit tests pass only because they mock subprocesses and do not exercise real Snakemake rule wiring or real bio tool formats).

---

## Real-Mode Open Items (Deferred / Documented)

1. **Real phenotype matrix (`phenoMatrix_35ConditionsNormalizedByYPD.tab.gz`):** The published matrix uses strain/isolate names (wide matrix of 35 conditions), not `phenotype_id` long format; real mode requires downloading, inspecting headers, and extracting the selected trait into `phenotype_id\t<trait>` format as documented in `06_integracion_genotipo_fenotipo.md`.
2. **SnpEff database vs RefSeq S288C contigs (`GCF_000146045.2`):** RefSeq uses `NC_001133.9`..`NC_001148.9` contig names; SnpEff built-in `R64-1-1` or `EF4` databases typically use Ensembl names (`I`..`XVI`). Real mode must either build a custom SnpEff database from `s288c.fa` + `s288c.gff3` or verify exact contig compatibility (`QG-08`).
3. **Published genotype matrix (`1011GWASMatrix.tar.gz`):** Must be downloaded from the 1002 Yeast Genomes portal (`http://1002genomes.u-strasbg.fr/files/` or verified mirror) and placed at `config["population"]["plink_prefix"]` before running `--config mode=real`.
4. **Real pilot manifest (`config/samples.tsv`) & ID mapping (`config/sample_id_mapping.tsv`):** Currently hold placeholder/single-sample pilot entries; real mode requires validated ENA accessions (`ERP014555`), verified ploidies (`1` or `2`), and verified 1:1 `published_id` / `phenotype_id` mappings.
