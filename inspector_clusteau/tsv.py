"""Reading and writing the delimited files this tool consumes and produces."""

from __future__ import annotations

import csv
import gzip
from collections.abc import Iterable, Iterator, Mapping, Sequence
from pathlib import Path
from typing import IO, Any

#: How Pathogen Detection writes "no data".
_NULLS = frozenset({"", "NULL", "null", "-", "NA", "N/A"})

# PD genotype fields pack many values into one cell, so rows can be long.
csv.field_size_limit(10 * 1024 * 1024)


def is_null(value: str | None) -> bool:
    """True when a PD field carries no data."""
    return value is None or value.strip() in _NULLS


def clean(value: str | None) -> str:
    """A field's value, or '' when it is one of PD's null markers."""
    return "" if is_null(value) else str(value).strip()


def open_text(path: Path) -> IO[str]:
    """Open a plain or gzipped text file for reading."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", newline="")
    return open(path, newline="")


def read_rows(path: Path) -> Iterator[dict[str, str]]:
    """Stream a (optionally gzipped) TSV as dicts."""
    with open_text(path) as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_tsv(path: Path, fieldnames: Sequence[str],
              rows: Iterable[Mapping[str, Any]]) -> Path:
    """Write rows as a TSV, creating parent directories as needed."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(fieldnames),
                                delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return path
