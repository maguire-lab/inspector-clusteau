"""Figures that put several queries of one batch on the same tree.

A batch is usually isolates from one place -- an outbreak, a ward, a
sequencing run -- and read one directory at a time they are hard to see as
a group. Once every query has been analysed the batch is split into groups
that share relatives, and each group gets one figure: every query in it,
every relative any of them found, one element panel over the lot. A query
that shares nothing with the rest gets no figure here.
"""

from __future__ import annotations

import logging
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from inspector_clusteau import ani, figure, mge, models, phylo
from inspector_clusteau.errors import ExternalToolError
from inspector_clusteau.sources import Neighbour

log = logging.getLogger(__name__)

#: Where the figures go, under the batch's own directory.
DIRNAME = "shared"


@dataclass(frozen=True)
class QueryResult:
    """What one query leaves behind for the batch to draw with."""

    name: str
    fasta: Path
    outdir: Path
    #: The query's comparable elements, intrinsic ones already dropped.
    elements: frozenset[str]
    relatives: Sequence[Neighbour]
    #: Per relative name, its comparable elements.
    relative_elements: Mapping[str, Mapping[str, str]]
    #: Per relative name, its isolate metadata.
    rows: Mapping[str, Mapping[str, str]] = field(default_factory=dict)
    #: Per relative name, why its assembly cannot be argued from.
    fragmented: Mapping[str, str] = field(default_factory=dict)
    #: The same for the query itself.
    caveat: str = ""
    #: Mobile-element context per genome, the query's under "query".
    contexts: Mapping[str, Mapping[str, models.MgeContext]] = field(
        default_factory=dict)

    @property
    def relative_names(self) -> set[str]:
        return {n.name for n in self.relatives}


def groups(results: Sequence[QueryResult]) -> list[list[QueryResult]]:
    """Split a batch into sets of queries connected by shared relatives.

    Connected, not pairwise: if A and B share a relative and B and C share
    a different one, all three belong on one figure, being neighbours of
    the same piece of the tree.

    Singletons are dropped, since a group of one is the per-query figure
    already drawn.
    """
    parent: dict[int, int] = {i: i for i in range(len(results))}

    def root(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    holder: dict[str, int] = {}
    for index, result in enumerate(results):
        for name in sorted(result.relative_names):
            first = holder.setdefault(name, index)
            parent[root(index)] = root(first)

    found: dict[int, list[QueryResult]] = {}
    for index, result in enumerate(results):
        found.setdefault(root(index), []).append(result)
    # In the order the queries were given, so a rerun names them the same.
    return [members for _, members in sorted(found.items())
            if len(members) > 1]


def write(results: Sequence[QueryResult], outdir: Path, workdir: Path, *,
          label: str, threads: int, show_all: bool) -> list[Path]:
    """Draw one figure per group of queries that share relatives."""
    batches = groups(results)
    if not batches:
        log.info("batch: no two queries share a relative, so there is no "
                 "shared figure to draw")
        return []

    shared_dir = outdir / DIRNAME
    written: list[Path] = []
    index = []
    for number, members in enumerate(batches, start=1):
        common = _common(members)
        log.info("batch: group %d is %s, sharing %d relative(s)", number,
                 ", ".join(q.name for q in members), len(common))
        path = _draw(members, shared_dir, workdir / f"group{number}",
                     stem=f"group{number}", label=label, threads=threads,
                     show_all=show_all)
        if path:
            written.append(path)
        index.append((number, members, common))

    if written:
        _index(shared_dir / "groups.tsv", index)
        log.info("batch: wrote %d shared figure(s) to %s", len(written),
                 shared_dir)
    return written


def _common(members: Sequence[QueryResult]) -> set[str]:
    """Relatives that more than one query in the group found."""
    seen: dict[str, int] = {}
    for member in members:
        for name in member.relative_names:
            seen[name] = seen.get(name, 0) + 1
    return {name for name, count in seen.items() if count > 1}


def _index(path: Path, rows: Iterable[tuple[int, Sequence[QueryResult],
                                            set[str]]]) -> None:
    """A table of who ended up with whom, and over which relatives."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["group\tqueries\tshared_relatives\tfigure"]
    for number, members, common in rows:
        lines.append("\t".join((
            f"group{number}", ",".join(q.name for q in members),
            ",".join(sorted(common)) or "-", f"group{number}.png")))
    path.write_text("\n".join(lines) + "\n")


def _draw(members: Sequence[QueryResult], outdir: Path, workdir: Path, *,
          stem: str, label: str, threads: int, show_all: bool) -> Path | None:
    """One figure: every query of the group, and all their relatives."""
    queries = {member.name: member for member in members}
    relatives: dict[str, Neighbour] = {}
    elements: dict[str, Mapping[str, str]] = {}
    rows: dict[str, Mapping[str, str]] = {}
    fragmented: dict[str, str] = {}
    contexts: dict[str, Mapping[str, models.MgeContext]] = {}

    for member in members:
        # Only genomes that really were annotated: an empty entry would
        # make the figure mark every relative as "not annotated".
        if member.contexts.get("query"):
            contexts[member.name] = member.contexts["query"]
        for neighbour in member.relatives:
            # A query of this batch can also be somebody's relative, when
            # the batch is itself the local collection. The query row
            # already carries that genome, so it is not repeated.
            if neighbour.name in queries or neighbour.name in relatives:
                continue
            relatives[neighbour.name] = neighbour
            elements[neighbour.name] = member.relative_elements.get(
                neighbour.name, {})
            rows[neighbour.name] = member.rows.get(neighbour.name, {})
            fragmented[neighbour.name] = member.fragmented.get(
                neighbour.name, "")
            if member.contexts.get(neighbour.name):
                contexts[neighbour.name] = member.contexts[neighbour.name]

    genomes = {name: member.fasta for name, member in queries.items()}
    genomes.update({name: n.fasta for name, n in relatives.items()})
    try:
        names, matrix = ani.triangle(genomes, workdir, threads=threads)
        tree = phylo.neighbour_joining(names, matrix)
    except (ExternalToolError, ValueError) as exc:
        log.warning("batch: no shared figure for %s: the tree could not be "
                    "built: %s", stem, exc)
        return None

    carried = {name: set(member.elements)
               for name, member in queries.items()}
    carried.update({name: set(found) for name, found in elements.items()})
    columns = _columns(carried, contexts)

    context = figure.best_context(list(rows.values()))
    annotations = {
        name: figure.TipAnnotation(label=name, elements=carried[name],
                                   is_query=True)
        for name in queries}
    annotations.update({
        name: figure.TipAnnotation(
            label=neighbour.relative.asm_acc or name,
            detail=figure.tip_detail(rows.get(name, {}), context),
            elements=carried[name])
        for name, neighbour in relatives.items()})

    hedge = {} if show_all else {
        **fragmented, **{name: member.caveat
                         for name, member in queries.items()}}
    verdicts = _verdicts(set(queries), carried)
    unsure = _unsure(columns, carried, hedge)

    outdir.mkdir(parents=True, exist_ok=True)
    title = f"{len(queries)} queries sharing relatives"
    if label:
        title = f"{title} \u2014 {label}"
    mobile = {name: {symbol for symbol, found in per.items()
                     if found.mge_class != "none"}
              for name, per in contexts.items()}
    links = {name: joined for name, per in contexts.items()
             if (joined := mge.shared_contigs(per))}

    figure.render(tree, annotations, columns, verdicts,
                  outdir / f"{stem}.svg", png=outdir / f"{stem}.png",
                  title=title, scale_unit="ANI distance (100 - ANI)",
                  mobile=mobile or None, contigs=links or None,
                  fragmented=hedge, inconclusive=unsure)
    phylo.write_newick(tree, outdir / f"{stem}.nwk")

    # The same cut as the per-query figure: an element every genome in the
    # group carries separates none of them.
    differing = [s for s in columns
                 if any(s not in found for found in carried.values())]
    if differing and len(differing) < len(columns):
        figure.render(tree, annotations, differing, verdicts,
                      outdir / f"{stem}_changes.svg",
                      png=outdir / f"{stem}_changes.png",
                      title=f"{title} \u2014 differences only",
                      scale_unit="ANI distance (100 - ANI)",
                      mobile=mobile or None, contigs=links or None,
                      fragmented=hedge, inconclusive=unsure)
    return outdir / f"{stem}.png"


def _columns(carried: Mapping[str, set[str]],
             contexts: Mapping[str, Mapping[str, models.MgeContext]],
             ) -> list[str]:
    """Every element on the figure, genes of one element kept together."""
    everything = sorted(set().union(*carried.values(), set()))
    if not contexts:
        return everything
    order = mge.order_columns(everything, contexts)
    ranked = set(order)
    return [s for s in order if s in set(everything)] + [
        s for s in everything if s not in ranked]


def _verdicts(queries: set[str],
              carried: Mapping[str, set[str]]) -> dict[str, str]:
    """How a column's name is coloured when several queries share a figure.

    With one query a column is read against it. With several there is no
    single reference, so only the unambiguous cases are coloured: an
    element every query carries and no relative does, and one no query
    carries at all. Anything between stays neutral.
    """
    relatives = [found for name, found in carried.items()
                 if name not in queries]
    in_queries = [found for name, found in carried.items() if name in queries]
    verdicts: dict[str, str] = {}
    for symbol in set().union(*carried.values(), set()):
        held = sum(1 for found in in_queries if symbol in found)
        if held == len(in_queries) and not any(symbol in f for f in relatives):
            verdicts[symbol] = "query_unique"
        elif held == 0:
            verdicts[symbol] = "relative_only"
    return verdicts


def _unsure(columns: Sequence[str], carried: Mapping[str, set[str]],
            hedge: Mapping[str, str]) -> set[str]:
    """Elements whose absence somewhere may be a gap in an assembly."""
    return {symbol for symbol in columns
            for name, caveat in hedge.items()
            if caveat and symbol not in carried.get(name, set())}
