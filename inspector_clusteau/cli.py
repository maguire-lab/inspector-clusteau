"""Command-line interface and pipeline orchestration.

One pipeline whatever the relatives are: find them, call their AMR genes,
place those genes against the mobile elements around them, draw a tree,
write it up. `sources` settles where they come from and returns a list of
`Neighbour`, so nothing here needs to know which database was searched.
"""

from __future__ import annotations

import argparse
import logging
import os
import shutil
import sys
import tempfile
from collections.abc import Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import TypeVar

import requests
from Bio.Phylo.BaseTree import Tree

from inspector_clusteau import (
    __version__,
    amr,
    analysis,
    ani,
    artifacts,
    figure,
    local,
    mge,
    models,
    pdftp,
    phylo,
    quality,
    report,
    rng,
    shared,
    sources,
)
from inspector_clusteau.constants import DEFAULT_ELEMENT_TYPES, ELEMENT_TYPES
from inspector_clusteau.errors import ClusteauError, ExternalToolError
from inspector_clusteau.fetch import make_session
from inspector_clusteau.sources import Neighbour

_T = TypeVar("_T")

log = logging.getLogger("inspector_clusteau")

EPILOG = """\
examples:
  # list the organism groups available in Pathogen Detection
  inspector-clusteau --list-groups

  # typical run
  inspector-clusteau --query assembly.fna --pd-group Klebsiella \\
      --afp-organism Klebsiella_pneumoniae --outdir results

  # against your own assemblies instead of a public database
  inspector-clusteau --query assembly.fna --source local \\
      --genomes ~/isolates --outdir results

  # against both, ranked together on one ANI scale
  inspector-clusteau --query assembly.fna --source pd,local \\
      --pd-group Klebsiella --genomes ~/isolates --outdir results
"""


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="inspector-clusteau",
        description="Find the closest relatives of a local genome in NCBI "
                    "Pathogen Detection, AllTheBacteria or your own "
                    "assemblies, and compare metadata, AMRFinderPlus "
                    "results, AST phenotypes and mobile-element context.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=EPILOG)
    parser.add_argument("--version", action="version",
                        version=f"%(prog)s {__version__}")
    parser.add_argument("--query", type=Path, nargs="+", metavar="FASTA",
                        help="query genome FASTA (nucleotide); give several "
                             "to compare a batch against one group")
    parser.add_argument("--query-list", type=Path, metavar="FILE",
                        help="file of query FASTA paths, one per line; "
                             "blank lines and # comments are ignored")
    parser.add_argument("--outdir", type=Path, default=None,
                       help="results directory (default: a timestamped "
                            "directory named after the query, e.g. "
                            "20260131-140522_my_assembly)")
    parser.add_argument(
        "--cache", type=Path,
        default=Path(os.environ.get(
            "INSPECTOR_CLUSTEAU_CACHE", Path.home() / ".cache" / "inspector_clusteau")),
        help="persistent cache for PD tables and assemblies")
    parser.add_argument("--seed", type=int, default=rng.DEFAULT,
                        metavar="N",
                        help=f"seed for every random choice in the run, so "
                             f"one seed repeats a run exactly (default: "
                             f"{rng.DEFAULT})")
    parser.add_argument("-v", "--verbose", action="store_true",
                        help="debug logging")
    parser.add_argument("-q", "--quiet", action="store_true",
                        help="warnings and errors only")

    group = parser.add_argument_group(
        "search breadth", "Obeyed by every source.")
    group.add_argument("--top", type=int, default=10,
                       help="relatives carried into the comparison "
                            "(default: 10). With several --source values "
                            "this is the total, taken from whichever "
                            "sources offer the closest genomes")
    group.add_argument("--min-ani", type=float, default=0.0,
                       help="discard hits below this ANI")
    group.add_argument("--min-af", type=float, default=15.0,
                       help="skani --min-af (default: 15)")
    group.add_argument("--skani-preset", choices=ani.SKANI_PRESETS, default=None,
                       help="use medium or slow for fragmented assemblies")
    group.add_argument("--exclude", default=None,
                       help="comma-separated accessions or local genome "
                            "names to drop, e.g. the query's own")

    group = parser.add_argument_group(
        "Pathogen Detection",
        "Read only when pd is among the --source values, and ignored "
        "otherwise. PD is the only source with SNP clusters and a view of "
        "a whole organism group, so these have no counterpart elsewhere.")
    group.add_argument("--pd-group", metavar="NAME",
                       help="PD organism group, i.e. the directory name "
                            "under pathogen/Results (e.g. Klebsiella). "
                            "Required by --source pd")
    group.add_argument("--pd-max-candidates", type=int, default=None,
                       metavar="N",
                       help="subsample to N clusters in stage 1; the "
                            "default screens every cluster in the group")
    group.add_argument("--pd-rep-strategy",
                       choices=analysis.REP_STRATEGIES, default="largest",
                       help="which clusters to keep when "
                            "--pd-max-candidates subsamples: largest "
                            "maximises the share of isolates represented; "
                            "random is unbiased and draws on --seed. No "
                            "effect when screening every cluster")
    group.add_argument("--pd-expand-clusters", type=int, default=3,
                       metavar="N",
                       help="best-matching clusters expanded to full "
                            "membership in stage 2 (default: 3)")
    group.add_argument("--pd-max-expand", type=int, default=600,
                       metavar="N",
                       help="cap on assemblies fetched during stage 2")
    group.add_argument("--pd-core-threshold", type=float, default=0.90,
                       metavar="F",
                       help="elements carried by at least this fraction of "
                            "the organism group's isolates are intrinsic, "
                            "and are hidden unless --show-all "
                            "(default: 0.90). No other source sees a whole "
                            "group, so no other source can judge this")

    group = parser.add_argument_group("mobile elements")
    group.add_argument("--mge", action="store_true",
                       help="annotate mobile-element context with the proMGE "
                            "recombinase HMMs and flag query AMR genes whose "
                            "context differs from the relatives'. Every "
                            "relative kept by --top is annotated, which "
                            "adds a gene call, a profile search and an "
                            "AMRFinderPlus run apiece. How near a "
                            "recombinase has to be depends on the element: "
                            "8 kb for an IS or Tn, 60 kb for an integron or "
                            "conjugative element, "
                            f"{mge.DEFAULT_WINDOW // 1000} kb otherwise, "
                            "measured per type in validation/")

    group = parser.add_argument_group("confidence")
    group.add_argument("--show-all", action="store_true",
                       help="report every gain, loss and context change as a "
                            "firm finding. By default one that rests on an "
                            "absence in a fragmented assembly is marked "
                            "inconclusive instead")
    group.add_argument("--min-n50", type=int, default=quality.DEFAULT_MIN_N50,
                       metavar="BP",
                       help="assemblies below this contig N50 cannot support "
                            f"an argument from absence (default: "
                            f"{quality.DEFAULT_MIN_N50})")
    group.add_argument("--max-contigs", type=int,
                       default=quality.DEFAULT_MAX_CONTIGS, metavar="N",
                       help="nor can assemblies above this many contigs "
                            f"(default: {quality.DEFAULT_MAX_CONTIGS})")

    group = parser.add_argument_group(
        "AMRFinderPlus",
        "The query and every relative are annotated with the same "
        "settings, whichever source the relative came from.")
    group.add_argument("--afp-db", metavar="DIR",
                       default=os.environ.get("AMRFINDER_DB"),
                       help="AMRFinderPlus database directory (default: "
                            "$AMRFINDER_DB, else the installed default)")
    group.add_argument("--afp-organism", default=None, metavar="NAME",
                       help="passed to AMRFinderPlus as --organism, which "
                            "enables point mutations (e.g. "
                            "Klebsiella_pneumoniae). This is a species, not "
                            "the PD group of --pd-group")
    group.add_argument("--afp-arg", action="append", default=[],
                       metavar="ARG",
                       help="extra argument passed through to "
                            "AMRFinderPlus; repeatable")

    group = parser.add_argument_group("resources")
    group.add_argument("--threads", type=int, default=8,
                       help="CPU budget for the whole run, spent by "
                            "whichever step is working: skani, "
                            "AMRFinderPlus, the profile search and the "
                            "parallel assembly downloads (default: 8). "
                            "Genomes are annotated several at a time out of "
                            "this budget rather than one at a time with all "
                            "of it, since AMRFinderPlus scales poorly past "
                            "a few threads")
    group.add_argument("--skani-memory", type=float,
                       default=ani.DEFAULT_MEMORY_GB,
                       help="approximate memory ceiling in GB for one skani "
                            "call; references are batched to stay under it "
                            f"(default: {ani.DEFAULT_MEMORY_GB:g})")

    group = parser.add_argument_group("modes")
    group.add_argument("--list-groups", action="store_true",
                       help="print the PD organism groups and exit")
    group.add_argument("--source", default="pd", metavar="LIST",
                       help="where the relatives come from, comma-separated: "
                            "pd, NCBI Pathogen Detection (needs --group); "
                            "atb, AllTheBacteria via its sketch index "
                            "(searches every species at once, needs the atb "
                            "CLI); local, assemblies on this machine (needs "
                            "--genomes). Give several -- pd,local -- to pool "
                            "them: candidates are then re-measured with "
                            "skani so one scale ranks them, and a genome "
                            "found twice is kept once. Default: pd")
    group.add_argument("--genomes", type=Path, nargs="+", metavar="PATH",
                       help="FASTA files, or directories searched for them, "
                            "holding the assemblies --source local compares "
                            "against. The query is skipped if it is one of "
                            "them")
    group.add_argument("--element-types",
                       default=",".join(DEFAULT_ELEMENT_TYPES),
                       help=f"element types compared: comma-separated subset "
                            f"of {','.join(ELEMENT_TYPES)} (default: "
                            f"{','.join(DEFAULT_ELEMENT_TYPES)})")
    return parser


def _element_types(value: str) -> list[str]:
    types = [t.strip().upper() for t in value.split(",") if t.strip()]
    unknown = sorted(set(types) - set(ELEMENT_TYPES))
    if unknown:
        raise ClusteauError(
            f"unknown --element-types: {', '.join(unknown)}. "
            f"Choose from {', '.join(ELEMENT_TYPES)}.")
    return types


def source_names(value: str) -> list[str]:
    """`--source pd,local` as a canonical, deduplicated list."""
    names = {n.strip().lower() for n in value.split(",") if n.strip()}
    unknown = sorted(names - set(sources.NAMES))
    if unknown:
        raise ClusteauError(
            f"unknown --source: {', '.join(unknown)}. "
            f"Choose from {', '.join(sources.NAMES)}.")
    if not names:
        raise ClusteauError(
            f"--source needs at least one of {', '.join(sources.NAMES)}")
    return [name for name in sources.NAMES if name in names]


def differing_columns(columns: Sequence[str],
                      verdicts: Mapping[str, str],
                      context_changed: set[str] | None = None) -> list[str]:
    """The elements that say something about this query, in column order.

    Everything but `shared_all`: a gene the query and every relative carry
    is background. One whose mobile-element context differs is kept even
    then, since the query has changed.
    """
    changed = context_changed or set()
    return [s for s in columns
            if verdicts.get(s) != "shared_all" or s in changed]


# --------------------------------------------------------------------------
# The figure
#
# Two kinds of tree can carry the same annotation. PD publishes a SNP tree
# per cluster, which is the better one when every relative is in it;
# otherwise the tree is built here from ANI, which works for any mixture of
# sources. Both end up in `_draw`, so the panel is drawn once.
# --------------------------------------------------------------------------

@dataclass
class _Phylogeny:
    """A tree, who is on it, and how to label the picture."""

    tree: Tree
    placed: list[Neighbour]
    title: str
    scale_unit: str


def _snp_tree(bundle: Path, neighbours: Sequence[Neighbour], *,
              group: str) -> _Phylogeny | None:
    """PD's published cluster tree, pruned to the relatives and grafted."""
    text = phylo.read_bundle_newick(bundle)
    if not text:
        return None
    try:
        tree = phylo.load_tree(text)
    except (ValueError, RuntimeError) as exc:
        log.warning("could not parse the PD tree: %s", exc)
        return None

    in_tree = phylo.tip_names(tree)
    placed = [n for n in neighbours if n.name in in_tree]
    if len(placed) < 2:
        log.info("figure: only %d of %d relatives are in the cluster tree",
                 len(placed), len(neighbours))
        return None

    pruned = phylo.prune_to(tree, {n.name for n in placed})
    if not phylo.graft_sister(pruned, placed[0].name, figure.QUERY_LABEL):
        return None
    phylo.ladderize(pruned)
    missing = len(neighbours) - len(placed)
    if missing:
        log.info("figure: %d of %d relatives sit outside cluster %s and are "
                 "omitted", missing, len(neighbours),
                 placed[0].relative.pds_acc)
    return _Phylogeny(pruned, placed,
                      f"{group} cluster {placed[0].relative.pds_acc}", "SNPs")


def _ani_tree(query: Path, neighbours: Sequence[Neighbour], workdir: Path, *,
              threads: int, label: str) -> _Phylogeny | None:
    """A neighbour-joining tree from all-against-all ANI distances."""
    genomes = {figure.QUERY_LABEL: query}
    genomes.update({n.name: n.fasta for n in neighbours})
    try:
        names, matrix = ani.triangle(genomes, workdir, threads=threads)
        tree = phylo.neighbour_joining(names, matrix)
    except (ExternalToolError, ValueError) as exc:
        log.warning("figure skipped: could not build a tree from ANI: %s",
                    exc)
        return None
    return _Phylogeny(tree, list(neighbours), label,
                      "ANI distance (100 - ANI)")


def _draw(shape: _Phylogeny, outdir: Path, *,
          query_elements: Mapping[str, object],
          relative_elements: Mapping[str, Mapping[str, str]],
          rows: Mapping[str, Mapping[str, str]],
          fragmented: Mapping[str, str], query_caveat: str,
          mge_contexts: Mapping[str, Mapping[str, models.MgeContext]],
          mge_diffs: Sequence[mge.ContextDiff]) -> Path:
    """Annotate the tree with the element panel and write both figures.

    `fragmented` and `query_caveat` arrive already hedged. Under --show-all
    they are empty, so the figure marks nothing doubtful and agrees with the
    report.
    """
    placed = shape.placed
    query_symbols = set(query_elements)
    everything = sorted(query_symbols.union(
        *(set(e) for e in relative_elements.values()))
        if relative_elements else query_symbols)
    columns = sorted(query_symbols.union(
        *(set(relative_elements.get(n.name, {})) for n in placed))
        if placed else query_symbols)
    if mge_contexts:
        # Genes sharing an element sit together, over the whole element
        # set so that both figures order their columns the same way.
        order = mge.order_columns(everything, mge_contexts)
        wanted = set(columns)
        columns = ([s for s in order if s in wanted]
                   + [s for s in columns if s not in set(order)])

    called = analysis.verdicts(
        query_symbols,
        {n.name: relative_elements.get(n.name, {}) for n in placed},
        len(placed), fragmented=fragmented, query_caveat=query_caveat)
    verdict_of = {v.symbol: v.verdict for v in called}
    unsure_of = {v.symbol for v in called if not v.confident}

    context = figure.best_context([rows.get(n.name, {}) for n in placed])
    if context:
        log.info("figure: labelling tips with year, location and %s", context)
    annotations = {figure.QUERY_LABEL: figure.TipAnnotation(
        label="QUERY", elements=query_symbols, is_query=True)}
    for neighbour in placed:
        annotations[neighbour.name] = figure.TipAnnotation(
            label=neighbour.relative.asm_acc,
            detail=figure.tip_detail(rows.get(neighbour.name, {}), context),
            elements=set(relative_elements.get(neighbour.name, {})))

    nested = outdir / report.PHYLO_DIR
    hedge = {figure.QUERY_LABEL: query_caveat,
             **{n.name: fragmented.get(n.name, "") for n in placed}}

    def render(cols: Sequence[str], stem: str, suffix: str = "") -> None:
        figure.render(
            shape.tree, annotations, cols, verdict_of,
            nested / f"{stem}.svg", png=outdir / f"{stem}.png",
            title=f"{shape.title}{suffix}", scale_unit=shape.scale_unit,
            mobile=_mobile_marks(mge_contexts) or None,
            contigs=_contig_links(mge_contexts) or None,
            fragmented=hedge, inconclusive=unsure_of)

    render(columns, "phylogeny")
    phylo.write_newick(shape.tree, nested / "phylogeny.nwk")

    # A second figure with only what differs from the query. Elements
    # every genome shares say nothing about this isolate and, on a wide
    # panel, crowd out the columns that do.
    differing = differing_columns(columns, verdict_of,
                                  {d.symbol for d in mge_diffs
                                   if d.verdict != "same"})
    if not differing:
        log.info("figure: no element differs from the query, so there is no "
                 "differences-only figure")
    elif len(differing) == len(columns):
        log.info("figure: every element differs from the query, so the "
                 "differences-only figure would repeat phylogeny.png")
    else:
        render(differing, "phylogeny_changes", " \u2014 differences only")
        log.info("figure: wrote a differences-only figure with %d of %d "
                 "element(s)", len(differing), len(columns))
    return outdir / "phylogeny.png"


def _mobile_marks(
    contexts: Mapping[str, Mapping[str, models.MgeContext]],
) -> dict[str, set[str]]:
    """Per figure tip, the AMR genes sitting within a recombinase's window.

    Those cells get a dot. Replicon stays off the figure and is reported in
    the tables, where there is room to read it.
    """
    return {_tip(genome): {symbol for symbol, context in found.items()
                           if context.mge_class != "none"}
            for genome, found in contexts.items()}


def _contig_links(
    contexts: Mapping[str, Mapping[str, models.MgeContext]],
) -> dict[str, dict[str, list[str]]]:
    """Per figure tip, the contigs carrying more than one AMR gene."""
    return {_tip(genome): shared
            for genome, found in contexts.items()
            if (shared := mge.shared_contigs(found))}


def _tip(genome: str) -> str:
    """The MGE annotation's name for a genome, as the figure labels it."""
    return figure.QUERY_LABEL if genome == "query" else genome


# --------------------------------------------------------------------------
# Annotating the relatives
# --------------------------------------------------------------------------

#: Threads per concurrent annotation, at least. AMRFinderPlus on a single
#: thread is markedly slower than on two, so --threads is not spread one
#: apiece; concurrency is capped to leave each job a pair.
MIN_THREADS_PER_JOB = 2

#: Most genomes to annotate at once, whatever --threads says. Each job holds
#: its own AMRFinderPlus and the BLAST databases it opens, so this is a
#: memory bound rather than a CPU one.
MAX_ANNOTATION_JOBS = 4


def _annotation_jobs(threads: int, targets: int) -> tuple[int, int]:
    """How many genomes to annotate at once, and the threads each may use.

    AMRFinderPlus is nearly all the work (about 39 s of the 42 s a genome
    takes), so --threads is a budget to divide rather than a count to hand
    to every job.

    Timings over 8 genomes on 16 cores with a budget of 8 threads:

        4 jobs x 2 threads   184 s
        2 jobs x 4 threads   191 s
        1 job  x 8 threads   201 s
        8 jobs x 1 thread    240 s

    Splitting helps, but only by 9% between best and unsplit, because
    AMRFinderPlus overlaps its serial phases rather than its search; one
    thread apiece is worse than not splitting. Hence the floor on threads
    per job and the ceiling on jobs, which land on 4x2.
    """
    budget = max(1, threads)
    jobs = max(1, min(targets, MAX_ANNOTATION_JOBS,
                      budget // MIN_THREADS_PER_JOB))
    return jobs, max(1, budget // jobs)


def _call_amr(neighbours: Sequence[Neighbour], workdir: Path, *,
              args: argparse.Namespace, cache: Path,
              ) -> dict[str, list[models.AmrElement]]:
    """Run AMRFinderPlus over the relatives, several at a time.

    A relative whose annotation fails is dropped rather than returned
    empty: no genes called is not the same as no genes present.
    """
    jobs, per_job = _annotation_jobs(args.threads, len(neighbours))
    log.info("amrfinder: annotating %d relatives, %d at a time on %d "
             "thread(s) each", len(neighbours), jobs, per_job)
    # Every cache key carries the AMRFinderPlus version; ask for it once
    # here, not from whichever thread misses first.
    artifacts.tool_version("amrfinder", "-V")

    def call(neighbour: Neighbour) -> list[models.AmrElement]:
        return amr.run(neighbour.fasta, workdir / neighbour.name,
                       threads=per_job, organism=args.afp_organism,
                       database=args.afp_db,
                       extra_args=args.afp_arg, label=neighbour.name,
                       cache=cache)

    with ThreadPoolExecutor(jobs) as pool:
        # Kept in the caller's order, not completion order.
        running = [pool.submit(call, n) for n in neighbours]

    found: dict[str, list[models.AmrElement]] = {}
    for neighbour, future in zip(neighbours, running, strict=True):
        try:
            found[neighbour.name] = future.result()
        except ExternalToolError as exc:
            log.warning("amrfinder: %s failed, dropping it: %s",
                        neighbour.name, exc)
    return found


def _relative_elements(
    neighbours: Sequence[Neighbour], workdir: Path, *,
    types: Sequence[str], core: Mapping[str, int],
    args: argparse.Namespace, cache: Path,
) -> tuple[dict[str, dict[str, str]], dict[str, list[models.AmrElement]]]:
    """Each relative's comparable genes, and the annotation behind them.

    A source that publishes genotypes is taken at its word, as PD runs have
    always read their relatives; calling 10 genomes again to repeat it
    would cost minutes. Nobody publishes coordinates, so --mge calls the
    genes locally whatever the source said, and the context is built from
    those calls.
    """
    needed = [n for n in neighbours if n.elements is None or args.mge]
    called = (_call_amr(needed, workdir, args=args, cache=cache)
              if needed else {})

    elements: dict[str, dict[str, str]] = {}
    for neighbour in neighbours:
        published = neighbour.elements
        if published is None:
            if neighbour.name not in called:
                continue
            published = {e.symbol: e.subtype or e.type
                         for e in called[neighbour.name]
                         if e.symbol and amr.wanted(e, types)}
        elements[neighbour.name] = {symbol: qualifier
                                    for symbol, qualifier in published.items()
                                    if symbol not in core}
    total = sum(len(v) for v in elements.values())
    log.info("elements: %d across %d relatives", total, len(elements))
    return elements, called


def _mobile_context(
    query: Path, query_elements: Sequence[models.AmrElement],
    neighbours: Sequence[Neighbour],
    called: Mapping[str, Sequence[models.AmrElement]], workdir: Path, *,
    args: argparse.Namespace, session: requests.Session, cache: Path,
    fragmented: Mapping[str, str], core: Mapping[str, int],
    types: Sequence[str],
) -> tuple[list[mge.ContextDiff], dict[str, dict[str, models.MgeContext]],
           dict[str, models.GenomeMge]]:
    """Annotate the query and its relatives, then compare AMR gene contexts.

    `called` is each relative's AMRFinderPlus output, already in hand from
    the step before, so this does the gene calling and profile search only.
    """
    profiles = mge.profiles(session, cache)
    targets = [("query", query)] + [(n.name, n.fasta) for n in neighbours]
    elements_of: dict[str, Sequence[models.AmrElement]] = {
        "query": query_elements,
        **{n.name: called.get(n.name, ()) for n in neighbours}}

    jobs, per_job = _annotation_jobs(args.threads, len(targets))
    log.info("mge: annotating the query and %d relatives (pyrodigal and "
             "pyhmmer per genome; %d at a time on %d thread(s) each)",
             len(neighbours), jobs, per_job)
    with ThreadPoolExecutor(jobs) as pool:
        running = [pool.submit(mge.annotate, name, path, profiles,
                               workdir / name, cache, threads=per_job)
                   for name, path in targets]

    genomes: dict[str, models.GenomeMge] = {}
    contexts: dict[str, dict[str, models.MgeContext]] = {}
    # Listed order, not completion order: concurrency must not reorder
    # the report.
    for (name, _), future in zip(targets, running, strict=True):
        try:
            genome = future.result()
        except ExternalToolError as exc:
            log.warning("mge: annotation failed for %s, skipping it: %s",
                        name, exc)
            continue
        genomes[name] = genome
        # The same elements the rest of the report compares: the chosen
        # types, minus the group's intrinsic ones.
        contexts[name] = mge.per_symbol(mge.contexts(
            genome, [e for e in elements_of[name]
                     if e.symbol not in core and amr.wanted(e, types)]))

    diffs = mge.compare(contexts.get("query", {}),
                        {k: v for k, v in contexts.items() if k != "query"},
                        fragmented, show_all=args.show_all)
    if artifacts.summary():
        log.info("cache: reused earlier annotation (%s); --cache holds it",
                 artifacts.summary())
    differing = sum(1 for d in diffs if d.verdict == "different")
    unsure = sum(1 for d in diffs if d.verdict == "inconclusive")
    log.info("mge: %d query element(s) placed, %d differ from the relatives, "
             "%d inconclusive", len(diffs), differing, unsure)
    return diffs, contexts, genomes


def _export_contigs(query: Path, outdir: Path, *,
                    genomes: Mapping[str, models.GenomeMge],
                    contexts: Mapping[str, Mapping[str, models.MgeContext]],
                    query_symbols: Mapping[str, object],
                    relative_elements: Mapping[str, Mapping[str, str]],
                    ) -> None:
    """Pull out the query contigs worth looking at by hand.

    Gained AMR genes and newly seen recombinases go to separate files. One
    asks what the query picked up, the other what might have carried it.
    """
    whole = genomes["query"]
    carried = {s for elements in relative_elements.values() for s in elements}
    gained = [s for s in query_symbols if s not in carried]
    novel = mge.novel_subfamilies(
        whole, [g for name, g in genomes.items() if name != "query"])

    with_gained, with_novel = mge.contigs_of_interest(
        whole, gained, contexts.get("query", {}), novel)
    nested = outdir / report.CONTIG_DIR
    mge.write_contigs(query, with_gained, nested / "gained_amr.fna",
                      "gained_amr")
    mge.write_contigs(query, with_novel, nested / "new_recombinase.fna",
                      "recombinase")


# --------------------------------------------------------------------------
# One query, end to end
# --------------------------------------------------------------------------

def _relatives_for(query: Path, workdir: Path, *,
                   finders: Sequence[sources.Source],
                   args: argparse.Namespace,
                   ) -> tuple[list[Neighbour], sources.PdContext]:
    """Ask every source, pool the answers and keep the closest --top.

    The PD context comes back empty when PD was not among the sources, so
    the caller reads the same fields either way.
    """
    found = [finder.find(query, workdir / finder.name) for finder in finders]
    pooled = sources.merge(found)
    if len(finders) > 1:
        pooled = sources.rerank(query, pooled, workdir / "rerank", args=args)
    neighbours = pooled[:args.top]
    if not neighbours:
        raise ClusteauError("no relative passed the ANI/AF thresholds")

    closest = neighbours[0]
    share = ", ".join(f"{sum(1 for n in neighbours if n.source == name)} "
                      f"from {name}"
                      for name in sources.NAMES
                      if any(n.source == name for n in neighbours))
    log.info("relatives: %d of %d candidates kept (%s); closest %s at "
             "ANI %.3f", len(neighbours), len(pooled), share, closest.name,
             closest.relative.ani)
    if len(neighbours) == 1:
        log.warning("relatives: only one relative is comparable, so there is "
                    "nothing to see a pattern in and no tree to draw")
    return neighbours, next((f.pd for f in found if f.pd is not None),
                           sources.PdContext())


def _phylogeny(query: Path, neighbours: Sequence[Neighbour], *,
               bundle: Path | None, finders: Sequence[sources.Source],
               args: argparse.Namespace,
               workdir: Path) -> _Phylogeny | None:
    """The published SNP tree where this run can use one, else ANI.

    PD's tree is real phylogeny rather than a distance summary, but it
    holds PD isolates alone, so a pooled run has to measure its own. So
    does a run whose relatives spread past the one cluster PD published a
    tree for.
    """
    if bundle is not None and len(finders) == 1:
        shape = _snp_tree(bundle, neighbours, group=args.pd_group)
        if shape is not None:
            return shape
    if len(neighbours) < 2:
        return None
    return _ani_tree(query, neighbours, workdir, threads=args.threads,
                     label=f"{_where(finders)} neighbours of {query.name}")


def analyse_query(query: Path, outdir: Path, *,
                  finders: Sequence[sources.Source],
                  args: argparse.Namespace, session: requests.Session,
                  cache: Path, types: list[str],
                  ) -> tuple[str, shared.QueryResult]:
    """Compare one query genome against the relatives the sources offer.

    Returns the report and, for a batch, what a shared figure needs from
    this query. The relatives come back themselves rather than by name:
    their assemblies are in the cache and can go on a second tree without
    being fetched again.
    """
    outdir.mkdir(parents=True, exist_ok=True)
    log.info("%s -> %s", query.name, outdir)
    # Scratch for skani, AMRFinderPlus and the MGE annotation. None of
    # it belongs in the results directory.
    with tempfile.TemporaryDirectory(prefix=".work-", dir=outdir) as scratch:
        work = Path(scratch)

        elements = amr.run(query, outdir / report.AMR_DIR,
                           threads=args.threads, organism=args.afp_organism,
                           database=args.afp_db,
                           extra_args=args.afp_arg, cache=cache)
        query_elements = amr.by_symbol(elements, types)
        log.info("query: %d elements found, %d of type %s compared",
                 len(elements), len(query_elements), "/".join(types))

        neighbours, pd = _relatives_for(query, work, finders=finders,
                                        args=args)
        core = pd.core
        query_elements = {s: e for s, e in query_elements.items()
                          if s not in core}

        limits = {"min_n50": args.min_n50, "max_contigs": args.max_contigs}
        query_caveat = quality.from_fasta("query", query).fragmented(**limits)
        if query_caveat:
            log.warning("quality: the query assembly is fragmented (%s), so "
                        "findings that rest on an absence will be marked "
                        "inconclusive", query_caveat)
        fragmented = {n.name: n.fragmented(**limits) for n in neighbours}
        poor = sum(1 for v in fragmented.values() if v)
        if poor:
            log.info("quality: %d of %d relatives are too fragmented to "
                     "argue from absence", poor, len(fragmented))

        relative_elements, called = _relative_elements(
            neighbours, work / "amr", types=types, core=core, args=args,
            cache=cache)
        # A relative whose genes could not be called is not comparable.
        # Drop it; counting it as a genome with none would be a lie.
        neighbours = [n for n in neighbours if n.name in relative_elements]

        mge_diffs: list[mge.ContextDiff] = []
        mge_contexts: dict[str, dict[str, models.MgeContext]] = {}
        mge_genomes: dict[str, models.GenomeMge] = {}
        if args.mge:
            mge_diffs, mge_contexts, mge_genomes = _mobile_context(
                query, elements, neighbours, called, work / "mge",
                args=args, session=session, cache=cache,
                fragmented={**fragmented, "query": query_caveat},
                core=core, types=types)
            if mge_genomes.get("query"):
                _export_contigs(query, outdir, genomes=mge_genomes,
                                contexts=mge_contexts,
                                query_symbols=query_elements,
                                relative_elements=relative_elements)

        tree = (_place(pd.tree_bundle, outdir / report.PHYLO_DIR)
                if pd.tree_bundle else None)
        shape = _phylogeny(query, neighbours, bundle=tree, finders=finders,
                           args=args, workdir=work / "tree")
        figure_path = None
        if shape is not None:
            figure_path = _draw(
                shape, outdir, query_elements=query_elements,
                relative_elements=relative_elements,
                rows={n.name: n.row for n in neighbours},
                # --show-all asserts every finding, so nothing on the
                # figure is hedged either.
                fragmented={} if args.show_all else fragmented,
                query_caveat="" if args.show_all else query_caveat,
                mge_contexts=mge_contexts, mge_diffs=mge_diffs)

        results = report.Results(
            query=query, group=_group_label(finders, args),
            source=" + ".join(f.label for f in finders),
            relatives=[n.relative for n in neighbours],
            metadata={**pd.rows, **{n.name: n.row for n in neighbours}},
            query_elements=query_elements,
            relative_elements=relative_elements, element_types=types,
            tree=tree, figure=figure_path,
            ani_note=("ANI re-measured with skani for every candidate, so "
                      "one scale ranks the sources"
                      if len(finders) > 1 else ""),
            mge_diffs=mge_diffs, mge_contexts=mge_contexts,
            mge_genomes=mge_genomes,
            mge_fragmented={} if args.show_all
            else {**fragmented, "query": query_caveat},
            fragmented=fragmented, query_caveat=query_caveat,
            show_all=args.show_all, outdir=outdir,
            # Empty for every source but PD, which is the only one with a
            # SNP cluster, an AST column or a view of a whole group.
            run=pd.run, coverage=pd.coverage, ranked=pd.ranked,
            expanded_clusters=pd.expanded_clusters,
            ast_known=pd.searched, relative_ast=pd.relative_ast,
            cluster_ast=pd.cluster_ast, cluster_of=pd.cluster_of,
            cluster_isolates=len(pd.cluster_of),
            ast_isolates=pd.ast_isolates, core_elements=core,
            core_threshold=pd.core_threshold,
            group_isolates=pd.group_isolates)
        return report.write(results, outdir), shared.QueryResult(
            name=query_stem(query), fasta=query, outdir=outdir,
            elements=frozenset(query_elements),
            relatives=neighbours,
            relative_elements=relative_elements,
            rows={n.name: n.row for n in neighbours},
            fragmented=fragmented, caveat=query_caveat,
            contexts=mge_contexts)


def _where(finders: Sequence[sources.Source]) -> str:
    """How the figure names the places the relatives came from."""
    titles = {"pd": "Pathogen Detection", "atb": "AllTheBacteria",
              "local": "Local"}
    return " + ".join(titles[f.name] for f in finders)


def _group_label(finders: Sequence[sources.Source],
                 args: argparse.Namespace) -> str:
    """What the report calls the population the query was compared against."""
    names = {f.name for f in finders}
    if "pd" in names:
        return args.pd_group
    return "all bacteria" if "atb" in names else "a local collection"


# --------------------------------------------------------------------------
# Queries, directories and the run itself
# --------------------------------------------------------------------------

def query_stem(query: Path) -> str:
    """`isolate42.fna.gz` -> `isolate42`, compression suffixes included."""
    return local.genome_name(query)


def resolve_queries(args: argparse.Namespace) -> list[Path]:
    """Every query genome named on the command line or in --query-list."""
    paths: list[Path] = list(args.query or [])
    if args.query_list:
        if not args.query_list.exists():
            raise ClusteauError(f"query list not found: {args.query_list}")
        paths += [Path(line.strip())
                  for line in args.query_list.read_text().splitlines()
                  if line.strip() and not line.lstrip().startswith("#")]
    if not paths:
        raise ClusteauError("--query or --query-list is required")

    missing = [str(path) for path in paths if not path.exists()]
    if missing:
        raise ClusteauError("query genome not found: " + ", ".join(missing))

    seen, unique = set(), []
    for path in paths:
        key = path.resolve()
        if key not in seen:
            seen.add(key)
            unique.append(path)
    return unique


def default_outdir(query: Path, now: datetime | None = None) -> Path:
    """Timestamped directory named after the query genome.

    `isolate42.fna.gz` -> `20260131-140522_isolate42`, so repeat runs on one
    genome sit side by side in time order.
    """
    stamp = (now or datetime.now()).strftime("%Y%m%d-%H%M%S")
    return Path(f"{stamp}_{query_stem(query)}")


def _place(source: Path, destdir: Path) -> Path:
    """Put a cached file in the results without a second copy on disk.

    A hard link, falling back to a copy when cache and results are on
    different filesystems.
    """
    destdir.mkdir(parents=True, exist_ok=True)
    dest = destdir / source.name
    if dest.exists():
        return dest
    try:
        os.link(source, dest)
    except OSError:
        shutil.copy2(source, dest)
    return dest


def _outdir_for(args: argparse.Namespace, query: Path, batch: bool) -> Path:
    """Where one query's results go.

    With an explicit --outdir a batch gets a subdirectory per query, named
    after it; a single query uses --outdir as given.
    """
    if args.outdir is None:
        return default_outdir(query)
    return args.outdir / query_stem(query) if batch else args.outdir


def check_arguments(args: argparse.Namespace) -> list[str]:
    """Whether these options make a run, and which sources it will ask."""
    names = source_names(args.source)
    if "pd" not in names and args.pd_group:
        log.info("--pd-group is ignored unless --source includes pd")
    if "pd" in names and not args.pd_group:
        raise ClusteauError(
            "--pd-group is required with --source pd (or choose another "
            "source: " + ", ".join(n for n in sources.NAMES if n != "pd")
            + ")")
    if "local" in names and not args.genomes:
        raise ClusteauError("--genomes is required with --source local")
    if "local" not in names and args.genomes:
        log.info("--genomes is ignored unless --source includes local")
    return names


def run(args: argparse.Namespace) -> str:
    """Execute the pipeline for every query and return the reports."""
    rng.use(args.seed)                  # before anything can draw on it
    names = check_arguments(args)
    queries = resolve_queries(args)
    types = _element_types(args.element_types)
    session = make_session()
    cache = args.cache
    cache.mkdir(parents=True, exist_ok=True)

    finders = sources.build(names, args, session, cache, types)
    batch = len(queries) > 1
    if batch:
        log.info("%d query genomes; what every query shares is prepared once",
                 len(queries))
    for finder in finders:
        finder.prepare()
    # After preparing, not before: a source only knows how much it holds
    # once it has looked.
    log.info("sources: %s", " + ".join(f.label for f in finders))

    reports: list[str] = []
    analysed: list[shared.QueryResult] = []
    failed: list[str] = []
    for index, query in enumerate(queries, start=1):
        if batch:
            log.info("[%d/%d] %s", index, len(queries), query.name)
        try:
            text, summary = analyse_query(
                query, _outdir_for(args, query, batch), finders=finders,
                args=args, session=session, cache=cache, types=types)
            reports.append(text)
            analysed.append(summary)
        except ClusteauError as exc:
            # One unusable genome must not lose the rest of the batch.
            if not batch:
                raise
            log.error("%s: %s", query.name, exc)
            failed.append(query.name)

    if failed:
        log.warning("%d of %d queries failed: %s", len(failed), len(queries),
                    ", ".join(failed))
    if not reports:
        raise ClusteauError("no query produced a result")
    if len(analysed) > 1:
        _shared_figures(analysed, args, finders)
    return ("\n" + "-" * 76 + "\n\n").join(reports)


def _shared_figures(analysed: Sequence[shared.QueryResult],
                    args: argparse.Namespace,
                    finders: Sequence[sources.Source]) -> None:
    """Draw one figure per set of queries that found the same relatives."""
    parent = args.outdir or Path(default_outdir(analysed[0].fasta))
    with tempfile.TemporaryDirectory(prefix=".shared-", dir=parent) as scratch:
        shared.write(analysed, parent, Path(scratch),
                     label=_where(finders), threads=args.threads,
                     show_all=args.show_all)


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    logging.basicConfig(
        level=(logging.DEBUG if args.verbose
               else logging.WARNING if args.quiet else logging.INFO),
        format="[clusteau] %(message)s", stream=sys.stderr)

    try:
        if args.list_groups:
            print("\n".join(pdftp.list_groups(make_session())))
            return 0
        if not (args.query or args.query_list):
            parser.print_usage(sys.stderr)
            raise ClusteauError("one of --query / --query-list is required")
        print(run(args))
        return 0
    except ClusteauError as exc:
        log.error("%s", exc)
        return 1
    except KeyboardInterrupt:
        log.error("interrupted")
        return 130


if __name__ == "__main__":
    sys.exit(main())
