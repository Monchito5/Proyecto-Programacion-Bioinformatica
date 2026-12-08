Objective: Initialize project skills, Engram persistent memory, and ODD workflow; audit all 15 bioinformatics pipeline modules; and implement a fully offline simulation mode with synthetic data generators and end-to-end WSL2 validation.
Branch: feature/simulation-mode-audit | Delivery strategy: ask-on-risk | Chain strategy: feature-branch-chain
Test runner: python -m pytest -q tests/unit (in WSL conda env yeast-workflow)

## Specs

- **S1** (Project skills initialization): "Inicializa el proyecto con las skills correspondientes de acuerdo a buenas prácticas de desarrollo de software"
  - Assumption (from plan): Refresh `.atl/skill-registry.md` via `gentle-ai skill-registry refresh`, ignore `.atl/` in `.gitignore`, and author `.agents/skills/yeast-pipeline-module/SKILL.md` following `skill-creator`.
- **S2** (Documentation reading & 15-module audit): "lee todos los archivos de acuerdo a la documentación inicial, estructura del proyecto, auditar cada módulo y que cumpla con su objetivo particular"
  - Assumption (from plan): Read `01`–`10_*.md`, `proyecto_general.md`, `reglas_codigo.md`, `reglas_github.md`, rules, scripts, and tests; produce `docs/audit/module_audit.md` covering modules 1–15, RF/RNF/QG gates; fix all identified defects across Branch A, Branch B, and reporting.
- **S3** (Engram & ODD workflow): "Utiliza engram para la memoria persistente y ODD para continuar desarrollando"
  - Assumption (from plan): Install `engram` CLI via `go install`, resolve project key, persist decisions/discoveries/bugfixes and mirror this document under topic `odd/simulation-mode-and-module-audit/tasks`, and write a session summary on close.
- **S4** (Offline simulation mode & WSL2 verification): "Así como también tienes permitido acceder a wsl2 ubuntu para los pasos que lo requieran, en el caso particular de descarga de archivos fastq, favor de crear modalidad de simulación del pipeline para generar sintéticos y probar con esos."
  - Assumption (from plan): Add `mode: simulation` (`simulation | real`, default `simulation`) in `config/config.yaml`; implement deterministic Python+NumPy simulators (`simulate_reference.py`, `simulate_fastq.py`, `simulate_population.py`); wire `workflow/rules/simulation.smk`; pass unit tests, `snakemake --lint`, dry-run in both modes, and full E2E execution in WSL2 Ubuntu (`~/yeast-run`) with idempotent rerun and QG-01..QG-13 verification.

## Tasks

- [x] **T0** | S1, S3 | route: inline | Bootstrap branch, Engram CLI, skill registry, `.gitattributes`, ODD doc | 404c527
- [x] **T1** | S4 | route: inline | Set up WSL2 Miniforge, `environments/workflow.yaml`, and `docs/software_versions.txt` | done (yeast-workflow conda env created)
- [x] **T2** | S2 | route: inline | Read all docs/code, run baseline checks, write `docs/audit/module_audit.md` | 647b867 (baseline lint=1, dry-run=1, pytest=52 passed)
- [x] **T3** | S2, S4 | route: inline | Fix packaging, conda envs, config-driven params, and mode skeleton | 4dc3d19 (66 unit tests passed)
- [x] **T4** | S4 | route: inline | Implement `scripts/simulate_reference.py` and unit tests (RED->GREEN) | ddafd85 (69 unit tests passed)
- [x] **T5** | S4 | route: inline | Implement `scripts/simulate_fastq.py` and unit tests (RED->GREEN) | 1d16eee (72 unit tests passed)
- [x] **T6** | S4 | route: inline | Implement `scripts/simulate_population.py` and unit tests (RED->GREEN) | c8b5848 (74 unit tests passed)
- [x] **T7** | S4 | route: inline | Add `workflow/rules/simulation.smk` and wire simulation/real mode into DAG | 375b689 (lint=0, dry-run sim=0 56 jobs, real parses cleanly)
- [x] **T8** | S2, S4 | route: inline | Fix Branch A (M4-9), Branch B (M10-14), and Module 15 reporting (RED->GREEN) | 96408c9, 77906ce, 466d24f (79 unit tests, lint=0, dry-run=0)
- [x] **T9** | S2, S3, S4 | route: inline | Run pilot & full E2E simulation in WSL2, verify QG-01..QG-13, update docs, close | b073865, 9fb0c6d, ac7680c, 699c857, 7759c7f (82/82 tests, lint=0, QG-01..QG-13 PASS)

## Delivery Slices (feature-branch-chain)

- **Tracker (Draft PR -> `master`)**: `feature/sim-tracker` (`404c527`, 92 lines, Do-Not-Merge tracker)
- **Child PR #1 -> `feature/sim-tracker`**: `feature/sim-01-foundation` (`647b867..4dc3d19`, 794 lines, `size:exception`: baseline audit, conda envs, packaging, config/DAG skeleton)
- **Child PR #2 -> `feature/sim-01-foundation`**: `feature/sim-02-simulators` (`ddafd85..375b689`, 1,354 lines, `size:exception`: synthetic reference/FASTQ/population simulators + `simulation.smk`)
- **Child PR #3 -> `feature/sim-02-simulators`**: `feature/sim-03-branch-a` (`96408c9`, 1,265 lines, `size:exception`: Branch A calling/filtering/annotation fixes + tests)
- **Child PR #4 -> `feature/sim-03-branch-a`**: `feature/sim-04-branch-b` (`77906ce`, 1,011 lines, `size:exception`: Branch B genotypes/PCA/matching/GWAS fixes + tests)
- **Child PR #5 -> `feature/sim-04-branch-b`**: `feature/sim-05-report` (`466d24f`, 724 lines, `size:exception`: Module 15 Bonferroni report & 6 plots + tests)
- **Child PR #6 -> `feature/sim-05-report`**: `feature/sim-06-e2e-fixes-docs` (`1b91f6e..b67fe30`, ~268 authored lines + generated `docs/dag_simulation.svg`: WSL2 E2E fixes, integration tests, QG-01..QG-13 audit & docs)
- **Child PR #7 -> `feature/sim-06-e2e-fixes-docs`**: `feature/sim-07-local-refs-gitignore` (`bbe9286`, ~69 authored lines + 14 removed local-only files: move 14 root reference files to ignored `_local_reference/` + harden `.gitignore`)
- **Child PR #8 -> `feature/sim-07-local-refs-gitignore`**: `feature/sim-08-readme-and-vcf-pheno-sync` (head commit: align simulated phenotype/mapping IDs with Branch A VCF `SIM_001..SIM_010` via `--manifest`, copy 6 simulation PNGs, add DAG/figures/interpretation to `README.md`)

## Log

- **L1 (2026-12-07)**: "Inicializa el proyecto con las skills correspondientes de acuerdo a buenas prácticas de desarrollo de software, lee todos los archivos de acuerdo a la documentación inicial, estructura del proyecto, auditar cada módulo y que cumpla con su objetivo particular. Utiliza engram para la memoria persistente y ODD para continuar desarrollando. Así como también tienes permitido acceder a wsl2 ubuntu para los pasos que lo requieran, en el caso particular de descarga de archivos fastq, favor de crear modalidad de simulación del pipeline para generar sintéticos y probar con esos.@[plugin:gentle-ai-engram]."
- **L2 (2026-12-07)**: Created `odd/tasks/simulation-mode-and-module-audit.md` with 10 tasks (T0–T9). Strategy: `ask-on-risk`. All tasks routed inline due to sequential dependencies.
- **L3 (2026-12-07)**: "Cambio de agente, continúa con el trabajo desde donde lo dejaste."
- **L4 (2026-12-07)**: Completed full 15-module offline simulation E2E run in WSL2 (`~/yeast-run`) after fixing SnpEff OpenJDK 21 / codon table config (`b073865`), PLINK 2 minimum `--memory 640` (`9fb0c6d`), BCFtools `-v snps -m2 -M2` (`ac7680c`), and dotted PLINK prefix handling in `run_pca.py` and `plot_results.py` (`699c857`). Verified idempotency (`Nothing to be done`), rendered `docs/dag_simulation.svg`, confirmed QG-01..QG-13 PASS (Branch A precision `1.000` / recall `0.993`; Branch B causal SNPs recovered at ranks `#1..#3` with `P <= 2.060e-08`), passed `pytest -q tests/unit tests/integration` (`82 passed in 14.21s`) and `snakemake --lint` (`exit 0`), and documented tool versions, audit results, and usage in `docs/software_versions.txt`, `docs/audit/module_audit.md`, `README.md`, and `AGENTS.md`.
- **L5 (2026-12-07)**: "Si, puedes hacer git push y también pull request a la rama principal. Es necesario que apartes en otra ubicación del proyecto los archivos que solo son referencia para su construcción (tales como los archivos markdown y el script de powershell), es decir no son necesarios que estén en el repositorio remoto, únicamente en el repositorio local, aprovecha ese cambio para verificar que no se suban archivos pesados o no necesarios al repositorio en gitignore. Al final responde con lo que haga falta por realizar para concluir con el proyecto." User selected `feature-branch-chain`. Moved the 14 root build-reference files into ignored `_local_reference/` and hardened `.gitignore`.
- **L6 (2026-12-08)**: "De acuerdo, actualmente ya se tiene acceso a Github como se requería para los pull request, verifica dos cosas para continuar con el modo real, primero que el archivo README incluya una breve descripción del proyecto, instrucciones de ejecución, diagramas DAG, figuras generadas y una breve interpretación de los datos, no es necesario que en ese orden pero si incluya lo anterior. También que se compruebe que el modo simulación genera datos sinteticos de fenotipo con indices que sean compatibles con los vcf." Added `--manifest` anchoring to `scripts/simulate_population.py` + `workflow/rules/simulation.smk` (10/10 VCF `SIM_001..SIM_010` match in mapping, non-NA phenotypes, and `matched_samples.tsv`; 83/83 tests passing), added DAG + 6 simulation figures + data interpretation to `README.md`.
