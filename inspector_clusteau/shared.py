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
from pathlib import Path

from inspector_clusteau import figure, mge, phylo
from inspector_clusteau.errors import ExternalToolError
from inspector_clusteau.models import QUERY, MgeContext
from inspector_clusteau.report import Results
from inspector_clusteau.sources import Neighbour

log = logging.getLogger(__name__)

#: Where the figures go, under the batch's own directory.
DIRNAME = "shared"


def _relatives(result: Results) -> set[str]:
    return {n.name for n in result.neighbours}


def groups(results: Sequence[Results]) -> list[list[Results]]:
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
        for name in sorted(_relatives(result)):
            first = holder.setdefault(name, index)
            parent[root(index)] = root(first)

    found: dict[int, list[Results]] = {}
    for index, result in enumerate(results):
        found.setdefault(root(index), []).append(result)
    # In the order the queries were given, so a rerun names them the same.
    return [members for _, members in sorted(found.items())
            if len(members) > 1]


def write(results: Sequence[Results], outdir: Path, workdir: Path, *,
          label: str, threads: int) -> list[Path]:
    """Draw one figure per group of queries that share relatives.

    Everything goes under `outdir`/shared, with a `groups.tsv` saying which
    queries ended up together. `label` names the sources in each title.
    """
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
                     stem=f"group{number}", label=label, threads=threads)
        if path:
            written.append(path)
        index.append((number, members, common))

    if written:
        _index(shared_dir / "groups.tsv", index)
        log.info("batch: wrote %d shared figure(s) to %s", len(written),
                 shared_dir)
    return written


def _common(members: Sequence[Results]) -> set[str]:
    """Relatives that more than one query in the group found."""
    seen: dict[str, int] = {}
    for member in members:
        for name in _relatives(member):
            seen[name] = seen.get(name, 0) + 1
    return {name for name, count in seen.items() if count > 1}


def _index(path: Path, rows: Iterable[tuple[int, Sequence[Results],
                                            set[str]]]) -> None:
    """A table of who ended up with whom, and over which relatives."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["group\tqueries\tshared_relatives\tfigure"]
    for number, members, common in rows:
        lines.append("\t".join((
            f"group{number}", ",".join(q.name for q in members),
            ",".join(sorted(common)) or "-", f"group{number}.png")))
    path.write_text("\n".join(lines) + "\n")


def _draw(members: Sequence[Results], outdir: Path, workdir: Path, *,
          stem: str, label: str, threads: int) -> Path | None:
    """One figure: every query of the group, and all their relatives."""
    queries = {member.name: member for member in members}
    relatives: dict[str, Neighbour] = {}
    carried = {name: set(member.query_elements)
               for name, member in queries.items()}
    fragmented: dict[str, str] = {}
    contexts: dict[str, Mapping[str, MgeContext]] = {}

    for member in members:
        hedges = member.hedges
        fragmented[member.name] = hedges.get(QUERY, "")
        # Only genomes that really were annotated get a context: an empty
        # entry would hide that one was not.
        if member.mge.contexts.get(QUERY):
            contexts[member.name] = member.mge.contexts[QUERY]
        for neighbour in member.neighbours:
            name = neighbour.name
            # A query of this batch can also be somebody's relative, when
            # the batch is itself the local collection. The query row
            # already carries that genome, so it is not repeated.
            if name in queries or name in relatives:
                continue
            relatives[name] = neighbour
            carried[name] = set(member.relative_elements.get(name, {}))
            fragmented[name] = hedges.get(name, "")
            if member.mge.contexts.get(name):
                contexts[name] = member.mge.contexts[name]

    genomes = {name: member.query for name, member in queries.items()}
    genomes.update({name: n.fasta for name, n in relatives.items()})
    try:
        tree = phylo.from_ani(genomes, workdir, threads=threads)
    except (ExternalToolError, ValueError) as exc:
        log.warning("batch: no shared figure for %s: the tree could not be "
                    "built: %s", stem, exc)
        return None

    context = figure.best_context([n.row for n in relatives.values()])
    tips = {name: figure.TipAnnotation(label=name, elements=carried[name],
                                       is_query=True)
            for name in queries}
    tips.update({
        name: figure.TipAnnotation(
            label=neighbour.relative.asm_acc or name,
            detail=figure.tip_detail(neighbour.row, context),
            elements=carried[name])
        for name, neighbour in relatives.items()})

    columns = mge.order_columns(sorted(set().union(*carried.values())),
                                contexts)
    panel = figure.Panel(
        tips=tips, columns=columns,
        verdicts=_verdicts(set(queries), carried),
        inconclusive=_unsure(columns, carried, fragmented),
        fragmented=fragmented, contexts=contexts)
    # The same cut as the per-query figure: an element every genome in the
    # group carries separates none of them.
    differing = [s for s in columns
                 if any(s not in found for found in carried.values())]
    title = f"{len(queries)} queries sharing relatives"
    if label:
        title = f"{title} \u2014 {label}"
    return figure.write(tree, panel, differing, stem=stem, png_dir=outdir,
                        vector_dir=outdir, title=title,
                        scale_unit="ANI distance (100 - ANI)")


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
