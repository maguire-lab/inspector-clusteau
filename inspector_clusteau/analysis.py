"""Candidate selection, ranking and comparison.

Pure functions over the data model: no network, no subprocesses.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass

from inspector_clusteau import rng
from inspector_clusteau.models import (
    AniHit,
    Coverage,
    Isolate,
    PhenotypeCount,
    Relative,
)
from inspector_clusteau.tsv import is_null

REP_STRATEGIES = ("largest", "random")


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
                         seed: int = rng.DEFAULT,
                         ) -> tuple[list[Isolate], Coverage]:
    """One isolate per SNP cluster; every cluster unless `limit` subsamples.

    With no `limit` the whole group is screened. Subsampling by "largest"
    takes the biggest clusters first, covering the most isolates but
    favouring well-sampled lineages. "random" keeps rare lineages in
    proportion, and one `seed` always draws the same sample.
    """
    clusters = list(by_cluster.items())
    if strategy == "largest":
        clusters.sort(key=lambda kv: (-len(kv[1]), kv[0]))
    else:
        rng.stream(seed, "pd-representatives").shuffle(clusters)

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
    # Accession last: an exact tie then resolves the same way whatever
    # order skani reported the hits in.
    return sorted(best.values(),
                  key=lambda r: (-r.ani, -r.af_query, r.asm_acc))


def indistinguishable(relatives: Iterable[Relative], *,
                      min_ani: float = 99.999,
                      min_af: float = 99.0) -> list[Relative]:
    """Relatives that ANI cannot separate from the query (possible self-match)."""
    return [r for r in relatives
            if r.ani >= min_ani and r.af_query >= min_af]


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
             fragmented: Mapping[str, str] | None = None,
             query_caveat: str = "") -> list[ElementVerdict]:
    """A verdict per element across the query and the relatives, sorted.

    `relative_elements` holds every relative compared, one with no element
    at all included: it is what the counts are out of. `fragmented` maps a
    relative to why its assembly is too poor to argue from absence, and
    `query_caveat` says the same of the query. A gene called unique to the
    query, or absent from it, carries that caveat: it may just be missing
    from an assembly.
    """
    fragmented = fragmented or {}
    symbols = set(query_symbols)
    for elements in relative_elements.values():
        symbols |= set(elements)

    def caveat_for(symbol: str) -> str:
        if symbol in query_symbols:
            # A gain is doubtful only if a relative could have lost it to
            # assembly, so list the fragmented relatives that lack it.
            lacking = [fragmented.get(g, "") for g, e in
                       relative_elements.items() if symbol not in e]
            reasons = sorted({r for r in lacking if r})
            return (f"{len(reasons)} fragmented relative(s) lack it, "
                    f"e.g. {reasons[0]}") if reasons else ""
        # The gene is in a relative and not in the query, so only the
        # query's own assembly can undermine the call. Seeing the gene in
        # a fragmented relative is still positive evidence: fragmentation
        # hides genes, it does not invent them.
        return query_caveat

    result = [
        ElementVerdict(
            symbol=symbol,
            in_query=symbol in query_symbols,
            n_relatives_with=sum(1 for e in relative_elements.values()
                                 if symbol in e),
            n_relatives=len(relative_elements),
            caveat=caveat_for(symbol),
        )
        for symbol in sorted(symbols)
    ]
    result.sort(key=lambda v: (v.verdict, v.symbol))
    return result


# --------------------------------------------------------------------------
# Phenotypes
# --------------------------------------------------------------------------

#: PD's AST vocabulary, under the three calls the report counts. Anything
#: else PD reports (ND, NS, ...) is tallied by its own name.
_AST_CALLS = {"R": "resistant", "I": "intermediate", "SSD": "intermediate",
              "S": "susceptible"}


def summarise_ast(ast: Mapping[str, Mapping[str, str]]) -> list[PhenotypeCount]:
    """R/I/S per antibiotic across a set of isolates' AST results."""
    per_drug: dict[str, Counter[str]] = defaultdict(Counter)
    for phenotypes in ast.values():
        for drug, phenotype in phenotypes.items():
            per_drug[drug][phenotype] += 1

    tallies = []
    for drug, counts in sorted(per_drug.items()):
        called: Counter[str] = Counter()
        for phenotype, n in counts.items():
            called[_AST_CALLS.get(phenotype, "")] += n
        tallies.append(PhenotypeCount(
            antibiotic=drug, resistant=called["resistant"],
            intermediate=called["intermediate"],
            susceptible=called["susceptible"],
            other={p: n for p, n in counts.items() if p not in _AST_CALLS}))
    return tallies
