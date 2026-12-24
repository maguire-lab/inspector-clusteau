"""Candidate selection, ranking and comparison.

Pure functions over the data model: no network, no subprocesses, so this is
the part that unit tests exercise directly.
"""

from __future__ import annotations

import random
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass

from inspector_clusteau.constants import INTERMEDIATE, RESISTANT, SUSCEPTIBLE
from inspector_clusteau.models import (
    AniHit,
    Coverage,
    Isolate,
    PhenotypeCount,
    Relative,
)
from inspector_clusteau.tsv import is_null

REP_STRATEGIES = ("largest", "random")

#: ANI/aligned-fraction above which a hit cannot be told apart from the query.
IDENTICAL_ANI = 99.999
IDENTICAL_AF = 99.0


def group_by_cluster(isolates: Iterable[Isolate]) -> dict[str, list[Isolate]]:
    """Index assembly-bearing isolates by SNP cluster."""
    by_cluster: dict[str, list[Isolate]] = defaultdict(list)
    for isolate in isolates:
        if not is_null(isolate.asm_acc):
            by_cluster[isolate.pds_acc].append(isolate)
    return dict(by_cluster)


def pick_representatives(by_cluster: Mapping[str, list[Isolate]], *,
                         limit: int | None = None,
                         strategy: str = "largest",
                         seed: int = 0) -> tuple[list[Isolate], Coverage]:
    """One isolate per SNP cluster; every cluster unless `limit` subsamples.

    `limit` of None (the default) screens every cluster in the group, so the
    search is exhaustive at cluster level. When subsampling, "largest" takes
    the biggest clusters first, maximising the share of isolates represented
    but biasing towards well-sampled lineages; "random" samples clusters
    evenly, which keeps rare lineages in proportion.
    """
    clusters = list(by_cluster.items())
    if strategy == "largest":
        clusters.sort(key=lambda kv: (-len(kv[1]), kv[0]))
    else:
        random.Random(seed).shuffle(clusters)

    chosen = clusters if limit is None else clusters[:limit]
    representatives = [min(members, key=lambda i: i.asm_acc)
                       for _, members in chosen]
    return representatives, Coverage(
        clusters_available=len(by_cluster),
        clusters_screened=len(representatives),
        isolates_available=sum(len(m) for m in by_cluster.values()),
        isolates_in_screened_clusters=sum(len(m) for _, m in chosen),
    )


def best_clusters(hits: Sequence[AniHit], isolates: Mapping[str, Isolate], *,
                  limit: int) -> list[str]:
    """SNP clusters of the top hits, best first, de-duplicated."""
    ordered: list[str] = []
    for hit in hits:
        isolate = isolates.get(hit.asm_acc)
        if isolate and isolate.pds_acc and isolate.pds_acc not in ordered:
            ordered.append(isolate.pds_acc)
            if len(ordered) >= limit:
                break
    return ordered


def rank(hit_sets: Sequence[Sequence[AniHit]],
         isolates: Mapping[str, Isolate],
         expanded: Iterable[str] = (), *,
         exclude: Iterable[str] = (), min_ani: float = 0.0,
         ) -> list[Relative]:
    """Merge stage 1 and stage 2 hits into one ranking, best ANI first."""
    dropped = set(exclude)
    from_stage2 = set(expanded)
    best: dict[str, Relative] = {}
    for hits in hit_sets:
        for hit in hits:
            if hit.asm_acc in dropped or hit.ani < min_ani:
                continue
            previous = best.get(hit.asm_acc)
            if previous is not None and previous.ani >= hit.ani:
                continue
            isolate = isolates.get(hit.asm_acc)
            if isolate is None:
                continue
            best[hit.asm_acc] = Relative(
                isolate=isolate, ani=hit.ani, af_ref=hit.af_ref,
                af_query=hit.af_query,
                stage="expand" if hit.asm_acc in from_stage2 else "screen",
                ref_name=hit.ref_name,
            )
    # Accession last, so an exact tie always resolves the same way,
    # independently of the order skani happened to report hits in.
    return sorted(best.values(),
                  key=lambda r: (-r.ani, -r.af_query, r.asm_acc))


def indistinguishable(relatives: Iterable[Relative]) -> list[Relative]:
    """Relatives that ANI cannot separate from the query (possible self-match)."""
    return [r for r in relatives
            if r.ani >= IDENTICAL_ANI and r.af_query >= IDENTICAL_AF]


# --------------------------------------------------------------------------
# AMR gene content
# --------------------------------------------------------------------------

@dataclass(frozen=True)
class ElementVerdict:
    """How one AMR element is distributed between the query and the relatives."""

    symbol: str
    in_query: bool
    n_relatives_with: int
    n_relatives: int
    #: Why a gain or loss here may be an assembly artefact; empty if not.
    caveat: str = ""

    @property
    def confident(self) -> bool:
        """A gain or loss rests on an absence; sharing does not."""
        return not self.caveat or self.verdict in ("shared_all", "shared_some")

    @property
    def verdict(self) -> str:
        everywhere = self.n_relatives and self.n_relatives_with == self.n_relatives
        if self.in_query:
            if everywhere:
                return "shared_all"
            return "shared_some" if self.n_relatives_with else "query_unique"
        if everywhere:
            return "absent_from_query_universal_in_relatives"
        return "relative_only"

    @property
    def pct_relatives(self) -> float:
        return (100.0 * self.n_relatives_with / self.n_relatives
                if self.n_relatives else 0.0)


def jaccard(left: set[str], right: set[str]) -> float:
    """Jaccard similarity; two empty sets count as identical."""
    union = left | right
    return len(left & right) / len(union) if union else 1.0


def verdicts(query_symbols: set[str],
             relative_elements: Mapping[str, Mapping[str, str]],
             n_relatives: int,
             fragmented: Mapping[str, str] | None = None,
             query_caveat: str = "") -> list[ElementVerdict]:
    """A verdict per element across the query and the relatives, sorted.

    `fragmented` maps a relative to why its assembly is too fragmented to
    argue from absence; `query_caveat` says the same of the query. A gene
    called unique to the query, or absent from it, is then recorded with
    that caveat, because the gene may simply be missing from an assembly.
    """
    fragmented = fragmented or {}
    symbols = set(query_symbols)
    for elements in relative_elements.values():
        symbols |= set(elements)

    def caveat_for(symbol: str) -> str:
        if symbol in query_symbols:
            # A gain is only doubtful if a relative could have lost it to
            # assembly: list the fragmented relatives that lack it.
            lacking = [fragmented.get(g, "") for g, e in
                       relative_elements.items() if symbol not in e]
            reasons = sorted({r for r in lacking if r})
            return (f"{len(reasons)} fragmented relative(s) lack it, "
                    f"e.g. {reasons[0]}") if reasons else ""
        # The gene is in a relative and not in the query, so the doubtful
        # half of that is the query's own absence: only the query's
        # assembly can undermine it. A fragmented relative cannot --
        # seeing the gene there is positive evidence, and fragmentation
        # hides genes rather than inventing them.
        return query_caveat

    result = [
        ElementVerdict(
            symbol=symbol,
            in_query=symbol in query_symbols,
            n_relatives_with=sum(1 for e in relative_elements.values()
                                 if symbol in e),
            n_relatives=n_relatives,
            caveat=caveat_for(symbol),
        )
        for symbol in sorted(symbols)
    ]
    result.sort(key=lambda v: (v.verdict, v.symbol))
    return result


# --------------------------------------------------------------------------
# Phenotypes
# --------------------------------------------------------------------------

def _tally(counts: Mapping[str, int]) -> tuple[int, int, int, dict[str, int]]:
    resistant = sum(n for p, n in counts.items() if p in RESISTANT)
    intermediate = sum(n for p, n in counts.items() if p in INTERMEDIATE)
    susceptible = sum(n for p, n in counts.items() if p in SUSCEPTIBLE)
    known = RESISTANT | INTERMEDIATE | SUSCEPTIBLE
    other = {p: n for p, n in counts.items() if p not in known}
    return resistant, intermediate, susceptible, other


def summarise_ast(ast: Mapping[str, Mapping[str, str]]) -> list[PhenotypeCount]:
    """R/I/S per antibiotic across a set of isolates' AST results."""
    per_drug: dict[str, Counter] = defaultdict(Counter)
    for phenotypes in ast.values():
        for drug, phenotype in phenotypes.items():
            per_drug[drug][phenotype] += 1
    return [
        PhenotypeCount(antibiotic=drug, resistant=r, intermediate=i,
                       susceptible=s, other=other)
        for drug, counts in sorted(per_drug.items())
        for r, i, s, other in [_tally(counts)]
    ]

