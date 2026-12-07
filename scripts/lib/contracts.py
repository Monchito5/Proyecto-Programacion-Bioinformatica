"""Validadores importables reutilizables para contratos de datos."""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable


def require_columns(columns: Iterable[str], required: set[str]) -> None:
    """Falla si el conjunto de columnas no incluye las obligatorias."""
    missing = required - set(columns)
    if missing:
        raise ValueError(f"Faltan columnas obligatorias: {sorted(missing)}")


def normalize_id(value: object) -> str:
    """Convierte un ID a texto y elimina espacios externos; rechaza vacío/NA."""
    if value is None:
        raise ValueError("Identificador vacío")
    normalized = str(value).strip()
    if not normalized or normalized.lower() in {"nan", "none", "na"}:
        raise ValueError("Identificador vacío o missing")
    return normalized


def require_unique(values: Iterable[str], field_name: str) -> None:
    """Comprueba que todos los valores sean únicos y no vacíos."""
    normalized = [normalize_id(value) for value in values]
    duplicates = sorted(
        value for value, count in Counter(normalized).items() if count > 1
    )
    if duplicates:
        raise ValueError(
            f"{field_name} contiene duplicados: {duplicates[:10]}"
        )
