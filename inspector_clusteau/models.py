"""Shared data model.

Replaces the stringly-typed dicts that the original script passed around, so
that field names are checked rather than spelled out at every use site.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field


@dataclass(frozen=True)
class Isolate:
    """One row of a PD run's cluster_list.tsv."""

    pds_acc: str
    target_acc: str
    biosample_acc: str
    asm_acc: str

    @classmethod
    def from_row(cls, row: Mapping[str, str]) -> Isolate:
        return cls(
            pds_acc=(row.get("PDS_acc") or "").strip(),
            target_acc=(row.get("target_acc") or "").strip(),
            biosample_acc=(row.get("biosample_acc") or "").strip(),
            # cluster_list.tsv calls the assembly accession gencoll_acc.
            asm_acc=(row.get("gencoll_acc") or "").strip(),
        )


@dataclass(frozen=True)
class AniHit:
    """One skani query/reference comparison."""

    asm_acc: str
    ani: float
    af_ref: float
    af_query: float
    ref_name: str = ""


@dataclass(frozen=True)
class Relative:
    """A PD isolate ranked as a relative of the query."""

    isolate: Isolate
    ani: float
    af_ref: float
    af_query: float
    stage: str  # "screen" (stage 1) or "expand" (stage 2)
    ref_name: str = ""

    @property
    def asm_acc(self) -> str:
        return self.isolate.asm_acc

    @property
    def target_acc(self) -> str:
        return self.isolate.target_acc

    @property
    def pds_acc(self) -> str:
        return self.isolate.pds_acc


@dataclass(frozen=True)
class AmrElement:
    """One AMRFinderPlus result row, normalised across output versions."""

    symbol: str
    name: str = ""
    type: str = ""
    subtype: str = ""
    drug_class: str = ""
    subclass: str = ""
    pct_identity: str = ""
    pct_coverage: str = ""
    method: str = ""
    #: Where AMRFinderPlus found it. Present for nucleotide input, which is
    #: what this tool always gives it, and needed to place a gene against the
    #: mobile elements on the same contig.
    contig: str = ""
    start: int = 0
    stop: int = 0
    strand: str = ""


@dataclass(frozen=True)
class Recombinase:
    """One proMGE recombinase profile hit on a called protein."""

    protein: str
    contig: str
    start: int
    stop: int
    model: str
    subfamily: str
    mge_class: str
    score: float


@dataclass(frozen=True)
class Replicon:
    """One contig, with whatever can be said about it being a plasmid."""

    name: str
    length: int
    kind: str
    #: What the call rests on: "defline", "mobility gene" or "".
    basis: str = ""


@dataclass(frozen=True)
class GenomeMge:
    """Recombinase and replicon annotation of one assembly."""

    accession: str
    replicons: Mapping[str, Replicon]
    recombinases: tuple[Recombinase, ...]


@dataclass(frozen=True)
class MgeContext:
    """What sits next to one AMR gene in one genome."""

    genome: str
    symbol: str
    contig: str
    replicon: str
    mge_class: str
    subfamily: str
    distance: int
    #: The nearest recombinase's protein id, so genes sharing one element
    #: can be grouped. Empty when no recombinase is in range.
    recombinase: str = ""
    #: Where the gene starts on its contig, for ordering co-located genes.
    start: int = 0
    #: No recombinase was found, but the gene lies close enough to a contig
    #: end that one could sit just past the break. Makes "none" unreliable.
    near_edge: bool = False

    @property
    def label(self) -> str:
        """The context as one comparable string."""
        return f"{self.replicon}/{self.mge_class}"


@dataclass(frozen=True)
class Coverage:
    """How much of the organism group the stage 1 screen actually covered."""

    clusters_available: int
    clusters_screened: int
    isolates_available: int
    isolates_in_screened_clusters: int

    @property
    def pct_clusters(self) -> float:
        return 100.0 * self.clusters_screened / max(self.clusters_available, 1)

    @property
    def pct_isolates(self) -> float:
        return (100.0 * self.isolates_in_screened_clusters
                / max(self.isolates_available, 1))


@dataclass(frozen=True)
class PhenotypeCount:
    """R/I/S tally for one antibiotic."""

    antibiotic: str
    resistant: int = 0
    intermediate: int = 0
    susceptible: int = 0
    other: Mapping[str, int] = field(default_factory=dict)

    @property
    def tested(self) -> int:
        return (self.resistant + self.intermediate + self.susceptible
                + sum(self.other.values()))

    @property
    def pct_resistant(self) -> float:
        return 100.0 * self.resistant / self.tested if self.tested else 0.0

    @property
    def other_str(self) -> str:
        return ";".join(f"{k}={v}" for k, v in sorted(self.other.items()))
