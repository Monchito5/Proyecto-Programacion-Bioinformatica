"""Integration tests for Snakemake DAG resolution in simulation and real modes."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SNAKEMAKE_BIN = shutil.which("snakemake")

pytestmark = [
    pytest.mark.integration,
    pytest.mark.skipif(SNAKEMAKE_BIN is None, reason="snakemake not found on PATH"),
]


def test_simulation_mode_dryrun_succeeds() -> None:
    res = subprocess.run(
        [SNAKEMAKE_BIN, "-n", "--cores", "1"],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0, res.stderr


def test_real_mode_dryrun_parses_cleanly() -> None:
    res = subprocess.run(
        [SNAKEMAKE_BIN, "-n", "--cores", "1", "--config", "mode=real"],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
    )
    combined = res.stdout + "\n" + res.stderr
    assert "SyntaxError" not in combined
    assert "WildcardError" not in combined
    if res.returncode != 0:
        assert "MissingInputException" in combined


def test_invalid_mode_fails_explicitly() -> None:
    res = subprocess.run(
        [SNAKEMAKE_BIN, "-n", "--cores", "1", "--config", "mode=bogus"],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
    )
    assert res.returncode != 0
    assert "Invalid config['mode']" in (res.stdout + res.stderr)
