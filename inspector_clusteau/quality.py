"""Assembly quality, and which conclusions it supports.

A fragmented draft is the main source of false findings here. A gene can be
missing from the assembly rather than from the genome, and a recombinase
can sit just past a contig break. Either looks like a real gain, loss or
context change, so a finding that rests on an absence is marked
inconclusive when the assembly cannot carry it.
"""

from __future__ import annotations

import gzip
import logging
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

log = logging.getLogger(__name__)

#: Below this contig N50 an assembly is treated as fragmented, and so
#: unable to support an argument from absence.
#:
#: From validation/, which cuts 45 closed genomes to a ladder of target
#: N50 and asks how often the AMR-MGE association call still matches the
#: closed-genome answer:
#:
#:     N50      500k    250k    150k    100k     60k     30k     15k
#:     agree   1.000   0.998   0.995   0.996   0.983   0.946   0.929
#:
#: Agreement holds above 98% down to 60 kb and falls away below. An
#: earlier 100 kb floor came from the distribution of PD's assemblies
#: instead of from error, and flagged about 41% of Campylobacter as
#: unusable for 1.3 points of agreement.
#:
#: Erring here means reporting a loss or context change that is only a
#: gap, so the bar stays cautious. --show-all overrides it.
DEFAULT_MIN_N50 = 60_000

#: And above this many contigs, whatever the N50.
#:
#: Measured the same way, binning every genome-by-level observation by its
#: actual contig count rather than inferring a figure from the N50 result:
#:
#:     contigs   0-25   25-50  50-75  75-100  100-150  150-200  200-300
#:     agree    1.000   0.999  0.996   0.999    0.985    0.968    0.979
#:     worst    1.000   0.941  0.941   0.974    0.846    0.615    0.870
#:
#: Mean agreement holds at or above 0.985 to 150 contigs; past that both
#: the mean and the worst case drop sharply. 150 also sits right for the
#: 60 kb floor, where the median assembly has 108 contigs -- a cap of 100
#: would make the contig rule bind before the N50 rule ever did.
DEFAULT_MAX_CONTIGS = 150


@dataclass(frozen=True)
class Quality:
    """Assembly statistics, from the FASTA or from PD's own columns."""

    accession: str
    contigs: int = 0
    n50: int = 0
    length: int = 0

    @property
    def known(self) -> bool:
        return self.contigs > 0 or self.n50 > 0

    def fragmented(self, *, min_n50: int = DEFAULT_MIN_N50,
                   max_contigs: int = DEFAULT_MAX_CONTIGS) -> str:
        """Why this assembly cannot support an argument from absence."""
        if not self.known:
            return ""
        if 0 < self.n50 < min_n50:
            return f"N50 {self.n50:,} < {min_n50:,}"
        if self.contigs > max_contigs:
            return f"{self.contigs:,} contigs > {max_contigs:,}"
        return ""


def _n50(lengths: list[int]) -> int:
    half = sum(lengths) / 2
    running = 0
    for length in sorted(lengths, reverse=True):
        running += length
        if running >= half:
            return length
    return 0


def from_fasta(accession: str, path: Path) -> Quality:
    """Contig count, N50 and total length, read straight from the FASTA."""
    lengths: list[int] = []
    current = 0
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:  # type: ignore[operator]
        for line in handle:
            if line.startswith(">"):
                if current:
                    lengths.append(current)
                current = 0
            else:
                current += len(line.strip())
    if current:
        lengths.append(current)
    return Quality(accession=accession, contigs=len(lengths),
                   n50=_n50(lengths), length=sum(lengths))


def _int(value: str | None) -> int:
    try:
        return int(str(value).strip())
    except (TypeError, ValueError):
        return 0


def from_metadata(accession: str, row: Mapping[str, str]) -> Quality:
    """The same statistics from PD's `asm_stats_*` columns, when present."""
    return Quality(accession=accession,
                   contigs=_int(row.get("asm_stats_n_contig")),
                   n50=_int(row.get("asm_stats_contig_n50")),
                   length=_int(row.get("asm_stats_length_bp")))
