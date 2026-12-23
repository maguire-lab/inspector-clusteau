"""Parsing and scanning PD's isolate metadata table.

The run's amr.metadata.tsv is the single source for isolate metadata, AMR /
stress / virulence genotypes and AST phenotypes. It is large, so it is read in
one streaming pass that serves every consumer at once.
"""

from __future__ import annotations

import logging
from collections import Counter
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
    #: How many isolates in the whole group carry each AMR element, and how
    #: many isolates were counted. Together these give the group-wide
    #: prevalence that marks an element as core rather than acquired.
    gene_isolates: Counter[str] = field(default_factory=Counter)
    isolates: int = 0

    def core_elements(self, threshold: float) -> set[str]:
        """Elements carried by at least `threshold` of the whole group.

        Near-universal in an organism group means intrinsic, or near enough:
        the species' own chromosomal beta-lactamase, efflux pumps and the
        like. Their presence says nothing about this isolate, so they are
        noise in a comparison against relatives of the same species.
        """
        if not self.isolates or threshold > 1:
            return set()
        floor = threshold * self.isolates
        return {symbol for symbol, n in self.gene_isolates.items()
                if n >= floor}


def scan(path: Path, *, collect: Iterable[str] = (),
         count_genes: bool = False) -> ScanResult:
    """Read the metadata table once, serving every consumer at the same time.

    collect      -- keep the full rows for these target_accs
    count_genes  -- also tally how many isolates in the group carry each
                    AMR element, for the group-wide prevalence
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

        if count_genes:
            # Keys only: the values are PD's qualifiers, and Counter would
            # take them for counts.
            result.gene_isolates.update(
                parse_genotypes(row.get("AMR_genotypes")).keys())

    result.isolates = total
    log.info("metadata: scanned %d isolate records in the PD table", total)
    return result
