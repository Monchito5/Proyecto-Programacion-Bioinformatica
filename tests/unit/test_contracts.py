"""Unit tests for reusable data-contract validators."""

from __future__ import annotations

import pytest

from scripts.lib.contracts import normalize_id, require_columns, require_unique


def test_require_columns_accepts_complete_header() -> None:
    require_columns(
        ["sample_id", "fastq_1", "fastq_2"],
        {"sample_id", "fastq_1", "fastq_2"},
    )


def test_require_columns_reports_missing_fields() -> None:
    with pytest.raises(ValueError, match="fastq_2"):
        require_columns(
            ["sample_id", "fastq_1"],
            {"sample_id", "fastq_1", "fastq_2"},
        )


def test_normalize_id_strips_outer_whitespace() -> None:
    assert normalize_id("  YEAST_001  ") == "YEAST_001"


@pytest.mark.parametrize("value", [None, "", "   ", "NA", "nan", "None"])
def test_normalize_id_rejects_missing(value: object) -> None:
    with pytest.raises(ValueError):
        normalize_id(value)


def test_require_unique_accepts_distinct_ids() -> None:
    require_unique(["YEAST_001", "YEAST_002"], "sample_id")


def test_require_unique_rejects_duplicates() -> None:
    with pytest.raises(ValueError, match="sample_id"):
        require_unique(["YEAST_001", "YEAST_001"], "sample_id")
