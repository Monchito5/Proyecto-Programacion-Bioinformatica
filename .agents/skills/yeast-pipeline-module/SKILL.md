---
name: yeast-pipeline-module
description: "Trigger: Snakemake module, rule audit, add module, pipeline script. Author and audit Snakemake 9 modules, Python CLI scripts, tests, and QG gates."
license: MIT
metadata:
  author: "Monchito5"
  version: "1.0"
---

## Activation Contract

Use this skill when adding, refactoring, or auditing any of the 15 Snakemake pipeline modules, their Python CLI scripts, conda environments, or unit tests.

## Hard Rules

- Declare `input`, `output`, `log`, `threads`, and `conda` in every Snakemake rule; never hardcode thresholds or magic paths.
- Pass configuration values via Python indexing (`config["section"]["key"]`) or input/params functions, never unformatted `"{config[...]}"` strings.
- Invoke every module script from the repository root as `python -m scripts.<module_name>`.
- Write Python 3.11+ scripts with `pathlib.Path`, `argparse`, `dtype=str` for sample IDs, Google-style docstrings, type hints, lines <= 100 chars, diagnostics to `stderr`, and non-zero exit on error.
- Use `run_fn` injection in subprocess-wrapping scripts so unit tests mock external bio tools without running binaries.
- Never mix Snakemake and Nextflow in one run, never commit large data (`data/raw/`, `data/simulated/`, `results/`), and never concatenate Branch A VCFs with Branch B PLINK matrices.

## Decision Gates

| Situation | Action |
|---|---|
| Script reads/writes tabular IDs | Use `scripts.lib.contracts` (`require_columns`, `normalize_id`, `require_unique`) and `validate="one_to_one"` |
| Rule wraps external bio tool | Create pinned `environments/<tool>.yaml` (`conda-forge` + `bioconda` only, include `python=3.11`) |
| Behavior changes in script | Write RED unit test first in `tests/unit/`, implement fix, verify GREEN |
| Branch A vs Branch B data | Keep outputs separate; validate against QG-01..QG-13 before advancing |

## Execution Steps

1. Audit the module against `01`–`10_*.md` for RF/RNF coverage and its QG gate.
2. Verify `Snakefile` mode paths (`simulation` vs `real`) and `workflow/rules/*.smk` bindings.
3. Implement or fix `scripts/<name>.py` with input validation at startup (include file, field, and cause in error messages).
4. Add or update deterministic unit tests in `tests/unit/` and simulation fixtures when applicable.
5. Run `python -m pytest -q tests/unit`, `snakemake --lint`, and `snakemake -n --cores 4`.

## Output Contract

Return:
- Rule and script files modified, plus conda environment changes.
- RF/RNF requirements and QG gate verified.
- Observed test, lint, and dry-run results.

## References

- `AGENTS.md` — repository conventions, module list, and audit checklist.
- `01_workflow_arquitectura_y_arranque.md` — architecture and DAG design.
- `10_estandares_ingenieria_requisitos_y_pruebas.md` — RF/RNF and QG-01..QG-13 specifications.
