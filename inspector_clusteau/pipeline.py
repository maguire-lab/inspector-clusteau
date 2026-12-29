"""The pipeline: what happens to each query, in order.

One flow whatever the relatives are:

1. call the query's AMR genes with AMRFinderPlus;
2. ask every source for relatives, pool them and keep the closest --top;
3. judge which assemblies are too fragmented to argue from absence;
4. get each relative's genes: called here where it is annotated here (a
   source with no genotypes, or --mge), else as its source published them;
5. with --mge, place those genes against the mobile elements around them;
6. put the query on a tree with its relatives and draw the figure;
7. write the tables and the report.

`sources` settles where relatives come from and returns a list of
`Neighbour`, so nothing here needs to know which database was searched.
Everything learned about one query accumulates in one `report.Results`,
which the figure, the report and a batch's shared figures are written from.
"""

from __future__ import annotations

import argparse
import logging
import os
import shutil
import tempfile
from collections.abc import Callable, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import TypeVar

import requests
from Bio.Phylo.BaseTree import Tree

from inspector_clusteau import (
    amr,
    analysis,
    artifacts,
    figure,
    local,
    mge,
    models,
    phylo,
    quality,
    report,
    shared,
    sources,
)
from inspector_clusteau.errors import ClusteauError, ExternalToolError
from inspector_clusteau.fetch import make_session
from inspector_clusteau.models import QUERY
from inspector_clusteau.sources import Neighbour

_T = TypeVar("_T")

log = logging.getLogger("inspector_clusteau")

#: Threads per concurrent annotation, at least. AMRFinderPlus on a single
#: thread is markedly slower than on two, so --threads is not spread one
#: apiece; concurrency is capped to leave each job a pair.
MIN_THREADS_PER_JOB = 2

#: Most genomes to annotate at once, whatever --threads says. Each job holds
#: its own AMRFinderPlus and the BLAST databases it opens, so this is a
#: memory bound rather than a CPU one.
MAX_ANNOTATION_JOBS = 4


@dataclass
class Run:
    """What every query of one invocation shares."""

    #: The parsed command line: the run's one settings object.
    args: argparse.Namespace
    session: requests.Session
    #: The sources asked, prepared once for the whole batch.
    finders: Sequence[sources.Source]
    #: Annotation output reused across genomes and runs.
    store: artifacts.Store

    @property
    def where(self) -> str:
        """How a figure names the places the relatives came from."""
        return " + ".join(f.title for f in self.finders)


# --------------------------------------------------------------------------
# The run: every query, then what they share
# --------------------------------------------------------------------------

def run(queries: Sequence[Path], args: argparse.Namespace) -> str:
    """Execute the pipeline for every query and return the reports."""
    session = make_session()
    args.cache.mkdir(parents=True, exist_ok=True)
    this = Run(args=args, session=session,
               finders=sources.build(args, session),
               store=artifacts.Store(args.cache))

    batch = len(queries) > 1
    if batch:
        log.info("%d query genomes; what every query shares is prepared once",
                 len(queries))
    for finder in this.finders:
        finder.prepare()
    # After preparing, not before: a source only knows how much it holds
    # once it has looked.
    log.info("sources: %s", " + ".join(f.label for f in this.finders))

    analysed: list[tuple[str, report.Results]] = []
    failed: list[str] = []
    for index, query in enumerate(queries, start=1):
        if batch:
            log.info("[%d/%d] %s", index, len(queries), query.name)
        try:
            analysed.append(analyse_query(
                query, _outdir_for(args, query, batch), this))
        except ClusteauError as exc:
            # One unusable genome must not lose the rest of the batch.
            if not batch:
                raise
            log.error("%s: %s", query.name, exc)
            failed.append(query.name)

    if failed:
        log.warning("%d of %d queries failed: %s", len(failed), len(queries),
                    ", ".join(failed))
    if not analysed:
        raise ClusteauError("no query produced a result")
    if len(analysed) > 1:
        _shared_figures([results for _, results in analysed], this)
    return ("\n" + "-" * 76 + "\n\n").join(text for text, _ in analysed)


def default_outdir(query: Path, now: datetime | None = None) -> Path:
    """Timestamped directory named after the query genome.

    `isolate42.fna.gz` -> `20260131-140522_isolate42`, so repeat runs on one
    genome sit side by side in time order.
    """
    stamp = (now or datetime.now()).strftime("%Y%m%d-%H%M%S")
    return Path(f"{stamp}_{local.genome_name(query)}")


def _outdir_for(args: argparse.Namespace, query: Path, batch: bool) -> Path:
    """Where one query's results go.

    With an explicit --outdir a batch gets a subdirectory per query, named
    after it; a single query uses --outdir as given.
    """
    if args.outdir is None:
        return default_outdir(query)
    return args.outdir / local.genome_name(query) if batch else args.outdir


def _shared_figures(analysed: Sequence[report.Results], this: Run) -> None:
    """Draw one figure per set of queries that found the same relatives.

    Under --outdir when there is one. Without it every query has its own
    timestamped directory and nothing holds them all, so the shared
    figures go into the first query's.
    """
    parent = this.args.outdir or analysed[0].outdir
    with tempfile.TemporaryDirectory(prefix=".shared-", dir=parent) as scratch:
        shared.write(analysed, parent, Path(scratch), label=this.where,
                     threads=this.args.threads)


# --------------------------------------------------------------------------
# One query, end to end
# --------------------------------------------------------------------------

def analyse_query(query: Path, outdir: Path,
                  this: Run) -> tuple[str, report.Results]:
    """Compare one query genome against the relatives the sources offer.

    Returns the report's text and the results it was written from, which
    is what a batch draws its shared figures with.
    """
    args = this.args
    outdir.mkdir(parents=True, exist_ok=True)
    log.info("%s -> %s", query.name, outdir)
    # Scratch for skani, AMRFinderPlus and the MGE annotation. None of
    # it belongs in the results directory.
    with tempfile.TemporaryDirectory(prefix=".work-", dir=outdir) as scratch:
        work = Path(scratch)

        elements = _amrfinder(query, outdir / report.AMR_DIR, this,
                              threads=args.threads)
        compared = amr.by_symbol(elements, args.element_types)
        log.info("query: %d elements found, %d of type %s compared",
                 len(elements), len(compared), "/".join(args.element_types))

        neighbours, pd = _relatives_for(query, work, this)
        query_caveat, fragmented = _fragmented(query, neighbours, args)
        relative_elements, called = _relative_elements(
            neighbours, work / "amr", this, core=pd.core)

        results = report.Results(
            query=query, outdir=outdir,
            group=this.finders[0].population,
            source=" + ".join(f.label for f in this.finders),
            element_types=args.element_types,
            query_elements={s: e for s, e in compared.items()
                            if s not in pd.core},
            # A relative whose genes could not be called is not comparable.
            # Drop it; counting it as a genome with none would be a lie.
            neighbours=[n for n in neighbours if n.name in relative_elements],
            relative_elements=relative_elements,
            fragmented=fragmented, query_caveat=query_caveat,
            show_all=args.show_all, pooled=len(this.finders) > 1, pd=pd)

        if args.mge:
            results.mge = _mobile_context(results, elements, called,
                                          work / "mge", this)
            _export_contigs(results)
        if pd.tree_bundle:
            results.tree = _place(pd.tree_bundle, outdir / report.PHYLO_DIR)
        results.figure = _figure(results, work / "tree", this)
        return report.write(results), results


def _relatives_for(query: Path, workdir: Path,
                   this: Run) -> tuple[list[Neighbour], sources.PdContext]:
    """Ask every source, pool the answers and keep the closest --top.

    The PD context comes back empty when PD was not among the sources, so
    the caller reads the same fields either way.
    """
    args = this.args
    found = [finder.find(query, workdir / finder.name)
             for finder in this.finders]
    pooled = sources.merge(found)
    if len(found) > 1:
        pooled = sources.rerank(query, pooled, workdir / "rerank", args)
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


def _fragmented(query: Path, neighbours: Sequence[Neighbour],
                args: argparse.Namespace) -> tuple[str, dict[str, str]]:
    """Why the query, and each relative, cannot be argued from by absence.

    An empty string for an assembly that can.
    """
    limits = {"min_n50": args.min_n50, "max_contigs": args.max_contigs}
    query_caveat = quality.from_fasta(QUERY, query).fragmented(**limits)
    if query_caveat:
        log.warning("quality: the query assembly is fragmented (%s), so "
                    "findings that rest on an absence will be marked "
                    "inconclusive", query_caveat)
    fragmented = {n.name: n.fragmented(**limits) for n in neighbours}
    poor = sum(1 for v in fragmented.values() if v)
    if poor:
        log.info("quality: %d of %d relatives are too fragmented to "
                 "argue from absence", poor, len(fragmented))
    return query_caveat, fragmented


# --------------------------------------------------------------------------
# Annotating genomes
# --------------------------------------------------------------------------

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


def _annotate_each(genomes: Mapping[str, Path],
                   annotate: Callable[[str, Path, int], _T], *,
                   threads: int, tool: str) -> dict[str, _T]:
    """Annotate several genomes at a time out of one thread budget.

    `annotate` is given a genome's name, its FASTA and the threads it may
    use. A genome whose annotation fails is left out rather than returned
    empty: nothing called is not the same as nothing present.
    """
    jobs, per_job = _annotation_jobs(threads, len(genomes))
    log.info("%s: annotating %d genome(s), %d at a time on %d thread(s) "
             "each", tool, len(genomes), jobs, per_job)
    with ThreadPoolExecutor(jobs) as pool:
        running = {name: pool.submit(annotate, name, path, per_job)
                   for name, path in genomes.items()}

    done: dict[str, _T] = {}
    # In the order given, not the order finished: concurrency must not
    # reorder the report.
    for name, future in running.items():
        try:
            done[name] = future.result()
        except ExternalToolError as exc:
            log.warning("%s: %s failed, leaving it out: %s", tool, name, exc)
    return done


def _amrfinder(fasta: Path, outdir: Path, this: Run, *, threads: int,
               label: str = "the query") -> list[models.AmrElement]:
    """AMRFinderPlus on one genome, under the run's --afp options."""
    args = this.args
    return amr.run(fasta, outdir, threads=threads, organism=args.afp_organism,
                   database=args.afp_db, extra_args=args.afp_arg,
                   label=label, store=this.store)


def _relative_elements(
    neighbours: Sequence[Neighbour], workdir: Path, this: Run, *,
    core: Mapping[str, int],
) -> tuple[dict[str, dict[str, str]], dict[str, list[models.AmrElement]]]:
    """Each relative's comparable genes, and the annotation behind them.

    A relative annotated here is compared on those calls: they come from
    the same AMRFinderPlus, database and options as the query's, so a
    difference between them is a difference between the genomes. That is
    every relative whose source publishes no genotypes and, under --mge,
    every relative there is, since the context needs coordinates nobody
    publishes.

    Otherwise a source that publishes genotypes is taken at its word, as
    PD's are: calling ten genomes again would cost minutes. The same goes
    for a relative whose annotation failed here but whose source published
    its genes. One with neither is left out of the first mapping, which is
    how the caller knows to drop it.
    """
    args = this.args
    needed = {n.name: n.fasta for n in neighbours
              if n.elements is None or args.mge}
    called: dict[str, list[models.AmrElement]] = {}
    if needed:
        # Every cache key carries the AMRFinderPlus version; ask for it
        # once here, not from whichever thread misses first.
        artifacts.tool_version("amrfinder", "-V")
        called = _annotate_each(
            needed,
            lambda name, fasta, threads: _amrfinder(
                fasta, workdir / name, this, threads=threads, label=name),
            threads=args.threads, tool="amrfinder")

    elements: dict[str, dict[str, str]] = {}
    for neighbour in neighbours:
        if neighbour.name in called:
            found = {e.symbol: e.subtype or e.type
                     for e in called[neighbour.name]
                     if e.symbol and amr.wanted(e, args.element_types)}
        elif neighbour.elements is not None:
            found = dict(neighbour.elements)
        else:
            continue
        elements[neighbour.name] = {symbol: qualifier
                                    for symbol, qualifier in found.items()
                                    if symbol not in core}

    fell_back = [name for name in needed
                 if name in elements and name not in called]
    if fell_back:
        log.warning("elements: %d relative(s) could not be annotated here "
                    "and are compared on their published genotypes "
                    "instead: %s", len(fell_back), ", ".join(fell_back))
    total = sum(len(v) for v in elements.values())
    log.info("elements: %d across %d relatives (%d annotated here, %d as "
             "published)", total, len(elements),
             sum(1 for name in elements if name in called),
             sum(1 for name in elements if name not in called))
    return elements, called


def _mobile_context(results: report.Results,
                    query_elements: Sequence[models.AmrElement],
                    called: Mapping[str, Sequence[models.AmrElement]],
                    workdir: Path, this: Run) -> mge.Findings:
    """Annotate the query and its relatives, then compare AMR gene contexts.

    `query_elements` and `called` are AMRFinderPlus's output for the query
    and for each relative, already in hand from the steps before, so this
    does the gene calling and profile search only.
    """
    profiles = mge.profiles(this.session, this.args.cache)
    targets = {QUERY: results.query,
               **{n.name: n.fasta for n in results.neighbours}}
    genomes = _annotate_each(
        targets,
        lambda name, fasta, threads: mge.annotate(
            name, fasta, profiles, workdir / name, this.store,
            threads=threads),
        threads=this.args.threads, tool="mge")

    # The same elements the rest of the report compares: the chosen types,
    # minus the group's intrinsic ones.
    elements_of = {QUERY: query_elements, **called}
    contexts = {
        name: mge.per_symbol(mge.contexts(genome, [
            e for e in elements_of.get(name, ())
            if e.symbol not in results.pd.core
            and amr.wanted(e, results.element_types)]))
        for name, genome in genomes.items()}

    diffs = mge.compare(contexts.get(QUERY, {}),
                        {k: v for k, v in contexts.items() if k != QUERY},
                        results.caveats, show_all=results.show_all)
    if this.store.summary():
        log.info("cache: reused earlier annotation (%s); --cache holds it",
                 this.store.summary())
    log.info("mge: %d query element(s) placed, %d differ from the relatives, "
             "%d inconclusive", len(diffs),
             sum(1 for d in diffs if d.verdict == "different"),
             sum(1 for d in diffs if d.verdict == "inconclusive"))
    return mge.Findings(genomes=genomes, contexts=contexts, diffs=diffs)


def _export_contigs(results: report.Results) -> None:
    """Pull out the query contigs worth looking at by hand.

    Gained AMR genes and newly seen recombinases go to separate files. One
    asks what the query picked up, the other what might have carried it.
    """
    genomes = results.mge.genomes
    whole = genomes.get(QUERY)
    if whole is None:
        return
    carried = {s for elements in results.relative_elements.values()
               for s in elements}
    gained = [s for s in results.query_elements if s not in carried]
    novel = mge.novel_subfamilies(
        whole, [g for name, g in genomes.items() if name != QUERY])

    with_gained, with_novel = mge.contigs_of_interest(
        whole, gained, results.mge.contexts.get(QUERY, {}), novel)
    nested = results.outdir / report.CONTIG_DIR
    mge.write_contigs(results.query, with_gained,
                      nested / "gained_amr.fna", "gained_amr")
    mge.write_contigs(results.query, with_novel,
                      nested / "new_recombinase.fna", "recombinase")


# --------------------------------------------------------------------------
# The figure
#
# Two kinds of tree can carry the same annotation. PD publishes a SNP tree
# per cluster, which is the better one when every relative is in it;
# otherwise the tree is built here from ANI, which works for any mixture of
# sources.
# --------------------------------------------------------------------------

@dataclass
class _Phylogeny:
    """A tree, who is on it, and how to label the picture."""

    tree: Tree
    placed: list[Neighbour]
    title: str
    scale_unit: str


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


def _ani_tree(results: report.Results, workdir: Path,
              this: Run) -> _Phylogeny | None:
    """A neighbour-joining tree from all-against-all ANI distances."""
    genomes = {figure.QUERY_LABEL: results.query,
               **{n.name: n.fasta for n in results.neighbours}}
    try:
        tree = phylo.from_ani(genomes, workdir, threads=this.args.threads)
    except (ExternalToolError, ValueError) as exc:
        log.warning("figure skipped: could not build a tree from ANI: %s",
                    exc)
        return None
    return _Phylogeny(tree, list(results.neighbours),
                      f"{this.where} neighbours of {results.query.name}",
                      "ANI distance (100 - ANI)")


def _figure(results: report.Results, workdir: Path,
            this: Run) -> Path | None:
    """Draw the query among its relatives, on the best tree available.

    The published SNP tree where this run can use one, else ANI. PD's tree
    is real phylogeny rather than a distance summary, but it holds PD
    isolates alone, so a pooled run has to measure its own. So does a run
    whose relatives spread past the one cluster PD published a tree for.
    """
    shape = None
    if results.tree is not None and not results.pooled:
        shape = _snp_tree(results.tree, results.neighbours,
                          group=this.args.pd_group)
    if shape is None and len(results.neighbours) >= 2:
        shape = _ani_tree(results, workdir, this)
    if shape is None:
        return None
    return _draw(results, shape)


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


def _draw(results: report.Results, shape: _Phylogeny) -> Path:
    """Annotate the tree with the element panel and write both figures.

    The hedges arrive empty under --show-all, so the figure then marks
    nothing doubtful and agrees with the report.
    """
    hedges = results.hedges
    query_symbols = results.query_symbols
    on_figure = {n.name: results.relative_elements.get(n.name, {})
                 for n in shape.placed}

    # Ordered over every relative's elements, on the figure or not, so
    # that genes sharing a contig sit together and the columns keep one
    # order whichever tree is drawn.
    everything = query_symbols.union(*results.relative_elements.values())
    shown = query_symbols.union(*on_figure.values())
    columns = [s for s in mge.order_columns(sorted(everything),
                                            results.mge.contexts)
               if s in shown]

    context = figure.best_context([n.row for n in shape.placed])
    if context:
        log.info("figure: labelling tips with year, location and %s", context)
    tips = {figure.QUERY_LABEL: figure.TipAnnotation(
        label="QUERY", elements=query_symbols, is_query=True)}
    for neighbour in shape.placed:
        tips[neighbour.name] = figure.TipAnnotation(
            label=neighbour.relative.asm_acc,
            detail=figure.tip_detail(neighbour.row, context),
            elements=set(on_figure[neighbour.name]))

    called = analysis.verdicts(query_symbols, on_figure, hedges,
                               hedges.get(QUERY, ""))
    panel = figure.Panel(
        tips=tips, columns=columns,
        verdicts={v.symbol: v.verdict for v in called},
        inconclusive={v.symbol for v in called if not v.confident},
        fragmented={figure.QUERY_LABEL: hedges.get(QUERY, ""),
                    **{n.name: hedges.get(n.name, "") for n in shape.placed}},
        # The figure names the query's tip differently from the tables.
        contexts={figure.QUERY_LABEL if name == QUERY else name: found
                  for name, found in results.mge.contexts.items()})
    return figure.write(
        shape.tree, panel,
        differing_columns(columns, panel.verdicts, results.mge.changed),
        stem="phylogeny", png_dir=results.outdir,
        vector_dir=results.outdir / report.PHYLO_DIR,
        title=shape.title, scale_unit=shape.scale_unit)
