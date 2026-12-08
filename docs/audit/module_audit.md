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

## Post-Fix Verification & Quality Gates (QG-01..QG-13)

**Verification Date:** 2026-12-07  
**Branch / Verification Environment:** `feature/simulation-mode-audit` in WSL2 Ubuntu 26.04.1 LTS (`~/yeast-run`, Snakemake `9.27.2`, `--cores 4 --resources mem_mb=1500 --use-conda`)  
**Key Fix Commits (following `d879f4c`):** `404c527`, `647b867`, `4dc3d19`, `ddafd85`, `1d16eee`, `c8b5848`, `375b689`, `96408c9`, `77906ce`, `466d24f`, `1b91f6e`, `4b35397`, `b073865`, `9fb0c6d`, `ac7680c`, `699c857`.

### Module Status Summary (Simulation Mode E2E — All 15 Modules PASS)

| # | Module | Quality Gate | Post-Fix Verdict (Simulation E2E) | Quantitative Evidence Observed in `~/yeast-run` |
|---:|---|---|---|---|
| 1 | `prepare_samples` | QG-01 | **PASS** | `manifest.validado` produced; `10` validated strains (`SIM_001..SIM_010`), `layout=PAIRED`, `ploidy=2`. |
| 2 | `download_fastq` / `simulate_fastq` | QG-02 | **PASS** | `20` gzipped paired FASTQs (`SIM_001..SIM_010`), `10,000` read pairs per sample, equal R1/R2 counts, deterministic MD5/mtime=0. |
| 3 | `prepare_reference` / `simulate_reference` + `index_reference` | QG-04 | **PASS** | `4` synthetic chromosomes (`chrI..chrIV`), valid `ATG..TAA` ORFs in `.gff3`, `.fai` and 5 BWA index files present. |
| 4 | `read_qc` | QG-03 | **PASS** | `10` `.fastp.html` and parseable `.fastp.json` reports + `20` non-empty clean FASTQs (`fastp 0.23.4`, underscore CLI flags). |
| 5 | `alignment` | QG-05 | **PASS** | `10` `.aligned.bam` + `.bai` produced by BWA-MEM (`0.7.18`) + `samtools sort -m 64M` with `@RG SM=SIM_001..SIM_010`. |
| 6 | `bam_processing` | QG-05 | **PASS** | `sort -n -> fixmate -m -> sort -m 64M -> markdup -> index`; all `10` `.sorted.bam` pass `samtools quickcheck`; `.flagstat.txt` and `.coverage.tsv` non-empty. |
| 7 | `joint_variant_calling` | QG-06 | **PASS** | `bcftools mpileup -a FORMAT/AD,FORMAT/DP -Ob` + `call -m -v -f GQ` + manifest `--ploidy-file`/`--samples-file` + `index -t`; `variants.raw.vcf.gz` (`300` variants) & `.tbi` verified. |
| 8 | `filter_variants` | QG-07 | **PASS** | `norm` -> `view -v snps -m2 -M2 -i QUAL>=30` -> `filter --set-GTs . -e "FMT/DP<5 | FMT/GQ<20"` -> `view -i F_MISSING<=0.10`; `298` biallelic SNPs pass all genotype & site invariants; Branch A recall `0.993` (`298/300`), precision `1.000`. |
| 9 | `annotate_variants` | QG-08 | **PASS** | Synthetic SnpEff DB built (`snpEff 5.4c` / OpenJDK `27`); `variants.annotated.vcf.gz` + `.tbi` + `variant_annotations.tsv` (`716` ANN rows, `13` columns). |
| 10 | `prepare_published_genotypes` | QG-09 | **PASS** | `2,940` biallelic ACGT SNPs retained in `genotypes.snps.{bed,bim,fam}`; all `60` `CNV_*` markers excluded (`0` remaining in `.bim`). |
| 11 | `population_qc` | QG-10 | **PASS** | `300` QC samples and `2,938` SNPs retained in `genotypes.qc.{bed,bim,fam}` (`--chr-set 16 no-xy --memory 640`). |
| 12 | `pca` | QG-10 | **PASS** | LD pruning (`genotypes.qc.pca.ld.prune.in`) + PCA (`10` PCs); `genotypes.qc.pca.eigenvec` IIDs match `.qc.fam` `1:1`. |
| 13 | `match_samples` | QG-11 | **PASS** | Strict `1:1` matching yields `290` matched samples and `10` documented exclusions (`5` unmapped + `5` NA phenotype); `#FID\tIID` PLINK tables generated. |
| 14 | `gwas` | QG-12 | **PASS** | `plink2 --glm hide-covar` (`M=2,938` valid ADD tests, `OBS_CT=290`, Bonferroni threshold `1.701838e-05`); all `3` simulated causal SNPs (`SIMSNP_02821` `P=6.234e-15`, `SIMSNP_02343` `P=1.262e-11`, `SIMSNP_02630` `P=2.060e-08`) recovered at GWAS ranks `#1`, `#2`, and `#3`. |
| 15 | `report_results` | QG-13 | **PASS** | All `6` PNGs valid (`fig1`..`fig6`); `results/report/final_summary.md` includes `MODE: SIMULATION` banner, Bonferroni summary, and Branch A/B truth recovery tables. |

### Workflow & Test Suite Verification

- `python -m pytest -q tests/unit tests/integration`: **82 passed in 14.21s** (`79` unit tests + `3` Snakemake dry-run/mode integration tests, `0` skipped).
- `snakemake --lint`: **exit code 0** (`Congratulations, your workflow is in a good condition!`).
- **Idempotency (RF-18):** Second `snakemake --use-conda --cores 4 --resources mem_mb=1500` run in `~/yeast-run` exited `0` with `Nothing to be done (all requested files are present and up to date).`
- **DAG artifact (RF-16):** Rendered at `docs/dag_simulation.svg` (`83 KB`).

---

## Real-Mode Open Items (Deferred / Documented)

1. **Real phenotype matrix (`phenoMatrix_35ConditionsNormalizedByYPD.tab.gz`):** The published matrix uses strain/isolate names (wide matrix of 35 conditions), not `phenotype_id` long format; real mode requires downloading, inspecting headers, and extracting the selected trait into `phenotype_id\t<trait>` format as documented in `06_integracion_genotipo_fenotipo.md`.
2. **SnpEff database vs RefSeq S288C contigs (`GCF_000146045.2`):** RefSeq uses `NC_001133.9`..`NC_001148.9` contig names; SnpEff built-in `R64-1-1` or `EF4` databases typically use Ensembl names (`I`..`XVI`). Real mode must either build a custom SnpEff database from `s288c.fa` + `s288c.gff3` or verify exact contig compatibility (`QG-08`).
3. **Published genotype matrix (`1011GWASMatrix.tar.gz`):** Must be downloaded from the 1002 Yeast Genomes portal (`http://1002genomes.u-strasbg.fr/files/` or verified mirror) and placed at `config["population"]["plink_prefix"]` before running `--config mode=real`.
4. **Real pilot manifest (`config/samples.tsv`) & ID mapping (`config/sample_id_mapping.tsv`):** Currently hold placeholder/single-sample pilot entries; real mode requires validated ENA accessions (`ERP014555`), verified ploidies (`1` or `2`), and verified 1:1 `published_id` / `phenotype_id` mappings.
