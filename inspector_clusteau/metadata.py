"""Parsing and scanning PD's isolate metadata table.

The run's amr.metadata.tsv is the single source for isolate metadata, AMR /
stress / virulence genotypes and AST phenotypes. It is large, so it is read in
one streaming pass that serves every consumer at once.
"""

from __future__ import annotations

import logging
from collections.abc import Iterable
from dataclasses import dataclass, field
from pathlib import Path

from inspector_clusteau.tsv import is_null, read_rows

log = logging.getLogger(__name__)


def parse_genotypes(value: str | None) -> dict[str, str]:
    """``blaSHV-11,gyrA_S83I=POINT`` -> ``{symbol: qualifier}``.

    PD appends a qualifier to some calls: POINT, PARTIAL,
    PARTIAL_END_OF_CONTIG, MISTRANSLATION or HMM. The bare symbol is what
    matches AMRFinderPlus's element symbol.
    """
    if is_null(value):
        return {}
    out: dict[str, str] = {}
    for raw in str(value).strip().strip('"').split(","):
        token = raw.strip()
        if token:
            symbol, _, qualifier = token.partition("=")
            out[symbol.strip()] = qualifier.strip()
    return out


def parse_ast(value: str | None) -> dict[str, str]:
    """``"amikacin=I,polymyxin B=R"`` -> ``{'amikacin': 'I', ...}``.

    Antibiotic names may contain spaces and hyphens, so the phenotype is split
    from the right.
    """
    if is_null(value):
        return {}
    out: dict[str, str] = {}
    for token in str(value).strip().strip('"').split(","):
        drug, sep, phenotype = token.strip().rpartition("=")
        if sep and drug.strip():
            out[drug.strip()] = phenotype.strip().upper()
    return out


@dataclass
class ScanResult:
    """What one pass over the metadata table produced."""

    #: Full rows for the requested target_accs.
    rows: dict[str, dict[str, str]] = field(default_factory=dict)
    #: Isolates in the whole group that have any AST data.
    ast_isolates: int = 0


def scan(path: Path, *, collect: Iterable[str] = ()) -> ScanResult:
    """Read the metadata table once, serving every consumer at the same time.

    collect  -- keep the full rows for these target_accs
    """
    wanted = set(collect)
    result = ScanResult()

    total = 0
    for row in read_rows(path):
        total += 1
        target = (row.get("target_acc") or "").strip()
        if target in wanted:
            result.rows[target] = row

        if not is_null(row.get("AST_phenotypes")):
            result.ast_isolates += 1

    log.info("scanned %d isolate records in the PD metadata table", total)
    return result
