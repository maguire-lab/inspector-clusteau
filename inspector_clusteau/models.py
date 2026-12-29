"""Shared data model: the records passed between modules."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field

#: The name the query's own annotation goes under, wherever genomes are
#: keyed by name. Relatives go under theirs: PD's target accession, ATB's
#: sample accession, a local genome's file name.
QUERY = "query"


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
    """A genome ranked as a relative of the query."""

    isolate: Isolate
    ani: float
    af_ref: float
    af_query: float
    #: How it was found: "screen" or "expand" in PD's two stages,
    #: "sketch" for AllTheBacteria, "local" for a file on this machine.
    stage: str
    ref_name: str = ""
    #: Which source offered it, as spelled in --source. Reported, because
    #: a mixed run compares relatives that different databases describe
    #: in different detail.
    source: str = ""

    @property
    def asm_acc(self) -> str:
        return self.isolate.asm_acc

    @property
    def target_acc(self) -> str:
        return self.isolate.target_acc

    @property
    def biosample_acc(self) -> str:
        return self.isolate.biosample_acc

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
    """One recombinase or transposase profile hit on a called protein."""

    protein: str
    contig: str
    start: int
    stop: int
    model: str
    subfamily: str
    mge_class: str
    score: float
    #: How `mge_class` was decided: the enzyme class settled it, context
    #: markers named it, or nothing in range did and the type is
    #: unresolved. Carried into the report so a reader can weigh the call
    #: rather than take the element type on trust.
    basis: str = ""


@dataclass(frozen=True)
class Marker:
    """One context-marker hit: a phage structural or conjugation gene.

    Not a mobility gene itself. These say what kind of element a nearby
    recombinase belongs to, which its subfamily alone cannot.
    """

    protein: str
    contig: str
    start: int
    stop: int
    model: str
    #: "phage" or "conjugation".
    kind: str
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
    """Recombinase, marker and replicon annotation of one assembly."""

    accession: str
    replicons: Mapping[str, Replicon]
    recombinases: tuple[Recombinase, ...]
    #: Phage and conjugation genes found, which is what lets an element be
    #: typed. Empty on an annotation made before markers were searched.
    markers: tuple[Marker, ...] = ()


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
