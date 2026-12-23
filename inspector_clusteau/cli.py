"""Command-line interface and pipeline orchestration."""

from __future__ import annotations

import argparse
import logging
import os
import shutil
import sys
import tempfile
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import TypeVar

import requests

from inspector_clusteau import (
    __version__,
    amr,
    analysis,
    ani,
    artifacts,
    atb,
    catalog,
    constants,
    figure,
    metadata,
    mge,
    models,
    pdftp,
    phylo,
    quality,
    report,
)
from inspector_clusteau.assemblies import AssemblyCache
from inspector_clusteau.constants import DEFAULT_ELEMENT_TYPES, ELEMENT_TYPES
from inspector_clusteau.errors import ClusteauError, ExternalToolError
from inspector_clusteau.fetch import make_session
from inspector_clusteau.tsv import clean

_T = TypeVar("_T")

log = logging.getLogger("inspector_clusteau")

EPILOG = """\
examples:
  # list the organism groups available in Pathogen Detection
  inspector-clusteau --list-groups

  # typical run
  inspector-clusteau --query assembly.fna --group Klebsiella \\
      --organism Klebsiella_pneumoniae --outdir results

  # subsample clusters instead of screening every one
  inspector-clusteau --query assembly.fna --group Klebsiella \\
      --organism Klebsiella_pneumoniae \\
      --max-candidates 400 --rep-strategy random
"""


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="inspector-clusteau",
        description="Find the closest NCBI Pathogen Detection relatives of a "
                    "local genome and compare metadata, AMRFinderPlus results "
                    "and AST phenotypes. Uses NCBI FTP only.",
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
    parser.add_argument("--group",
                        help="PD organism group, i.e. the directory name under "
                             "pathogen/Results (e.g. Klebsiella)")
    parser.add_argument("--outdir", type=Path, default=None,
                       help="results directory (default: a timestamped "
                            "directory named after the query, e.g. "
                            "20260131-140522_my_assembly)")
    parser.add_argument(
        "--cache", type=Path,
        default=Path(os.environ.get(
            "INSPECTOR_CLUSTEAU_CACHE", Path.home() / ".cache" / "inspector_clusteau")),
        help="persistent cache for PD tables and assemblies")
    parser.add_argument("-v", "--verbose", action="store_true",
                        help="debug logging")
    parser.add_argument("-q", "--quiet", action="store_true",
                        help="warnings and errors only")

    group = parser.add_argument_group("search breadth")
    group.add_argument("--max-candidates", type=int, default=None,
                       metavar="N",
                       help="subsample to N SNP clusters in stage 1; the "
                            "default screens every cluster in the group")
    group.add_argument("--rep-strategy", choices=analysis.REP_STRATEGIES,
                       default="largest",
                       help="which clusters to keep when --max-candidates "
                            "subsamples: largest maximises the share of "
                            "isolates represented; random is unbiased. "
                            "No effect when screening every cluster")
    group.add_argument("--seed", type=int, default=0)
    group.add_argument("--expand-clusters", type=int, default=3,
                       help="best-matching clusters expanded to full "
                            "membership in stage 2 (default: 3)")
    group.add_argument("--max-expand", type=int, default=600,
                       help="cap on assemblies fetched during stage 2")
    group.add_argument("--top", type=int, default=10,
                       help="relatives carried into the comparison (default: 10)")
    group.add_argument("--min-ani", type=float, default=0.0,
                       help="discard hits below this ANI")
    group.add_argument("--min-af", type=float, default=15.0,
                       help="skani --min-af (default: 15)")
    group.add_argument("--skani-preset", choices=ani.SKANI_PRESETS, default=None,
                       help="use medium or slow for fragmented assemblies")
    group.add_argument("--exclude", default=None,
                       help="comma-separated assembly accessions to drop, "
                            "e.g. the query's own")

    group = parser.add_argument_group("mobile elements")
    group.add_argument("--mge", action="store_true",
                       help="annotate mobile-element context with the proMGE "
                            "recombinase HMMs and flag query AMR genes whose "
                            "context differs from the relatives'. Adds a "
                            "Prodigal, HMMER and AMRFinderPlus run per "
                            "relative")
    group.add_argument("--mge-window", type=int, default=mge.DEFAULT_WINDOW,
                       metavar="BP",
                       help="how far from an AMR gene a recombinase still "
                            f"counts as its context (default: "
                            f"{mge.DEFAULT_WINDOW})")
    group.add_argument("--mge-relatives", type=int, default=10, metavar="N",
                       help="how many of the top relatives to annotate "
                            "(default: 10)")

    group = parser.add_argument_group("confidence")
    group.add_argument("--core-threshold", type=float, default=0.90,
                       metavar="F",
                       help="elements carried by at least this fraction of "
                            "the organism group's isolates are intrinsic, "
                            "and are hidden unless --show-all "
                            "(default: 0.90)")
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

    group = parser.add_argument_group("external tools")
    group.add_argument("--amrfinder-db", default=os.environ.get("AMRFINDER_DB"))
    group.add_argument("--organism", default=None,
                       help="AMRFinderPlus --organism, for point mutations")
    group.add_argument("--amrfinder-arg", action="append", default=[],
                       help="extra argument passed through to AMRFinderPlus")
    group.add_argument("--threads", type=int, default=8)
    group.add_argument("--skani-memory", type=float,
                       default=ani.DEFAULT_MEMORY_GB,
                       help="approximate memory ceiling in GB for one skani "
                            "call; references are batched to stay under it "
                            f"(default: {ani.DEFAULT_MEMORY_GB:g})")
    group.add_argument("--download-threads", type=int, default=8)

    group = parser.add_argument_group("modes")
    group.add_argument("--list-groups", action="store_true",
                       help="print the PD organism groups and exit")
    group.add_argument("--source", choices=("pd", "atb"), default="pd",
                       help="which database the relatives come from: pd, "
                            "NCBI Pathogen Detection (needs --group), or "
                            "atb, AllTheBacteria via its sketch index "
                            "(searches every species at once, needs the "
                            "atb CLI). Default: pd")
    group.add_argument("--element-types",
                       default=",".join(DEFAULT_ELEMENT_TYPES),
                       help=f"element types compared: comma-separated subset "
                            f"of {','.join(ELEMENT_TYPES)} (default: "
                            f"{','.join(DEFAULT_ELEMENT_TYPES)})")
    return parser


def _csv_set(value: str | None) -> set[str]:
    return {item.strip() for item in (value or "").split(",") if item.strip()}


def _element_types(value: str) -> list[str]:
    types = [t.strip().upper() for t in value.split(",") if t.strip()]
    unknown = sorted(set(types) - set(ELEMENT_TYPES))
    if unknown:
        raise ClusteauError(
            f"unknown --element-types: {', '.join(unknown)}. "
            f"Choose from {', '.join(ELEMENT_TYPES)}.")
    return types


def _relative_genotypes(row, types: list[str],
                        subtype_of: Mapping[str, str] | None = None,
                        ) -> dict[str, str]:
    """PD genotype summaries for one isolate, limited to the wanted types.

    PD gives one undifferentiated `stress_genotypes` column, so asking for a
    single stress subtype means classifying its symbols against
    AMRFinderPlus's own catalogue. Without the catalogue the subtype cannot
    be told, and the symbols are left out rather than guessed at.
    """
    columns = {"AMR": "AMR_genotypes", "STRESS": "stress_genotypes",
               "VIRULENCE": "virulence_genotypes"}
    known = dict(subtype_of or {})
    found: dict[str, str] = {}
    for element_type in types:
        if element_type in columns:
            found.update(
                metadata.parse_genotypes(row.get(columns[element_type])))
            continue
        # A STRESS subtype: take the column, then keep only its members.
        stress = metadata.parse_genotypes(row.get("stress_genotypes"))
        found.update({
            symbol: qualifier for symbol, qualifier in stress.items()
            if known and catalog.classify(symbol, known) == element_type})
    return found



#: Candidates for the one context field shown beside year and location.
#: PD populates these unevenly by organism group, so the figure picks
#: whichever is filled in for most of the isolates actually plotted rather
#: than showing three mostly-empty columns. Ties prefer the earlier field.
_TIP_CONTEXT = ("epi_type", "isolation_source", "host_disease")

#: Keeps one long free-text field from stretching the whole figure.
_TIP_FIELD_CHARS = 26


def _best_context(rows: Sequence[Mapping[str, str]]) -> str | None:
    """The most complete of the context fields across these isolates."""
    filled = {name: sum(1 for row in rows if clean(row.get(name)))
              for name in _TIP_CONTEXT}
    best = max(_TIP_CONTEXT,
               key=lambda name: (filled[name], -_TIP_CONTEXT.index(name)))
    return best if filled[best] else None


def _tip_detail(row: Mapping[str, str], context: str | None) -> str:
    """Year, place and the chosen context field, as one line."""
    parts = []
    year = clean(row.get("collection_date"))[:4]
    if year.isdigit():
        parts.append(year)
    location = clean(row.get("geo_loc_name"))
    if location:
        parts.append(location)
    value = clean(row.get(context)) if context else ""
    if value:
        if len(value) > _TIP_FIELD_CHARS:
            value = value[:_TIP_FIELD_CHARS - 1] + "\u2026"
        parts.append(value)
    return " \u00b7 ".join(parts)


def differing_columns(columns: Sequence[str],
                      verdicts: Mapping[str, str],
                      context_changed: set[str] | None = None) -> list[str]:
    """The elements that say something about this query, in column order.

    Everything but `shared_all`: an element the query and every relative
    carry is part of the background, not a finding. An element whose
    mobile-element context differs is kept even when every genome carries
    it, since that is a change in the query too.
    """
    changed = context_changed or set()
    return [s for s in columns
            if verdicts.get(s) != "shared_all" or s in changed]


def build_figure(
        relatives: Sequence[models.Relative],
        query_elements: Mapping[str, object],
        relative_elements: Mapping[str, Mapping[str, str]],
        bundle: Path | None,
        outdir: Path,
        *,
        group: str,
        metadata: Mapping[str, Mapping[str, str]] | None = None,
        mobile: Mapping[str, set[str]] | None = None,
        mobile_window: int = 0,
        contigs: Mapping[str, Mapping[str, Sequence[str]]] | None = None,
        column_order: Sequence[str] | None = None,
        fragmented: Mapping[str, str] | None = None,
        query_caveat: str = "",
        context_changed: set[str] | None = None,
) -> Path | None:
    """Prune the cluster SNP tree to the relatives, graft the query, annotate.

    Returns None when PD published no tree for the cluster, or when fewer
    than two relatives appear in it - a figure of one tip says nothing.
    """
    if bundle is None:
        return None
    text = phylo.read_bundle_newick(bundle)
    if not text:
        return None
    try:
        tree = phylo.load_tree(text)
    except (ValueError, RuntimeError) as exc:
        log.warning("could not parse the PD tree: %s", exc)
        return None

    in_tree = phylo.tip_names(tree)
    placed = [r for r in relatives if r.target_acc in in_tree]
    missing = [r for r in relatives if r.target_acc not in in_tree]
    if len(placed) < 2:
        log.info("figure skipped: only %d of %d relatives are in the "
                 "cluster tree", len(placed), len(relatives))
        return None

    pruned = phylo.prune_to(tree, {r.target_acc for r in placed})
    anchor = placed[0].target_acc
    if not phylo.graft_sister(pruned, anchor, figure.QUERY_LABEL):
        return None
    phylo.ladderize(pruned)

    query_symbols = set(query_elements)
    columns = sorted(
        query_symbols.union(*(set(relative_elements.get(r.target_acc, {}))
                              for r in placed)) if placed else query_symbols)
    if column_order:
        # Keep the contig-aware order, restricted to what is on this figure.
        wanted = set(columns)
        columns = ([s for s in column_order if s in wanted]
                   + [s for s in columns if s not in set(column_order)])
    called = analysis.verdicts(
        query_symbols, {r.target_acc: relative_elements.get(r.target_acc, {})
                        for r in placed}, len(placed),
        fragmented=fragmented, query_caveat=query_caveat)
    verdict_of = {v.symbol: v.verdict for v in called}
    unsure_of = {v.symbol for v in called if not v.confident}

    rows = metadata or {}
    plotted = [rows.get(r.target_acc, {}) for r in placed]
    context = _best_context(plotted)
    if context:
        log.info("figure: labelling tips with year, location and %s", context)
    annotations = {figure.QUERY_LABEL: figure.TipAnnotation(
        label="QUERY", elements=query_symbols, is_query=True)}
    for r in placed:
        annotations[r.target_acc] = figure.TipAnnotation(
            label=r.asm_acc,
            detail=_tip_detail(rows.get(r.target_acc, {}), context),
            elements=set(relative_elements.get(r.target_acc, {})))

    if missing:
        log.info("figure: %d of %d relatives sit outside cluster %s and are "
                 "omitted", len(missing), len(relatives), placed[0].pds_acc)

    nested = outdir / report.PHYLO_DIR
    frag_of = {figure.QUERY_LABEL: query_caveat,
               **{r.target_acc: (fragmented or {}).get(r.target_acc, "")
                  for r in placed}}

    def draw(cols: Sequence[str], stem: str, suffix: str = "") -> Path:
        figure.render(
            pruned, annotations, cols, verdict_of, nested / f"{stem}.svg",
            png=outdir / f"{stem}.png",
            title=f"{group} cluster {placed[0].pds_acc}{suffix}",
            mobile=mobile or None, mobile_window=mobile_window,
            contigs=contigs or None, fragmented=frag_of,
            inconclusive=unsure_of)
        return outdir / f"{stem}.png"

    draw(columns, "phylogeny")
    phylo.write_newick(pruned, nested / "phylogeny.nwk")

    # A second figure holding only what differs from the query: elements the
    # query and every relative share say nothing about this isolate, and on
    # a wide panel they crowd out the few columns that do.
    differing = differing_columns(columns, verdict_of, context_changed)
    if not differing:
        log.info("figure: no element differs from the query, so there is no "
                 "differences-only figure")
    elif len(differing) == len(columns):
        log.info("figure: every element differs from the query, so the "
                 "differences-only figure would repeat phylogeny.png")
    else:
        draw(differing, "phylogeny_changes", " \u2014 differences only")
        log.info("figure: wrote a differences-only figure with %d of %d "
                 "element(s)", len(differing), len(columns))
    return outdir / "phylogeny.png"

# --- AllTheBacteria -------------------------------------------------------
#
# PD and ATB answer the same question from different material. PD has SNP
# clusters, a tree per cluster and AST; ATB has 2.76M assemblies and a
# sketch index. What follows is the ATB path: no two-stage screen (the
# sketch index covers everything), a tree built here from ANI because ATB
# publishes none per cluster, and no AST section because ATB holds none.


def _atb_quality(hit: atb.Hit, row: Mapping[str, str]) -> quality.Quality:
    """ATB's own assembly statistics, as the quality check wants them."""
    def whole(name: str) -> int:
        try:
            return int(float(row.get(name) or 0))
        except (TypeError, ValueError):
            return 0
    return quality.Quality(
        accession=hit.sample, contigs=whole("number"),
        n50=whole("N50") or hit.n50, length=whole("total_length"))


def _atb_relative(hit: atb.Hit, row: Mapping[str, str]) -> models.Relative:
    """One ATB hit in the shape the report and figure already understand."""
    sample = hit.sample
    return models.Relative(
        isolate=models.Isolate(pds_acc="", target_acc=sample,
                               biosample_acc=sample, asm_acc=sample),
        ani=hit.ani, af_ref=0.0, af_query=0.0, stage="sketch",
        ref_name=row.get("sylph_species", "") or hit.species)


def _atb_meta(row: Mapping[str, str]) -> dict[str, str]:
    """ATB metadata under the field names the report and figure read."""
    date = row.get("collection_date", "")
    return {
        "collection_date": date,
        "geo_loc_name": row.get("country", ""),
        "scientific_name": (row.get("sylph_species", "")
                            or row.get("scientific_name", "")),
        "epi_type": "",
        "isolation_source": "",
        "host_disease": "",
        "platform": row.get("instrument_platform", ""),
        "mlst_st": row.get("mlst_st", ""),
        "target_acc": row.get("sample_accession", ""),
    }


def _atb_elements(fasta: Mapping[str, Path], types: Sequence[str],
                  outdir: Path, *, args: argparse.Namespace,
                  cache: Path) -> dict[str, dict[str, str]]:
    """AMR genotypes for the relatives, called here rather than looked up.

    ATB publishes its own AMRFinderPlus table, but using it would mean
    downloading 1.2 GB that expands to ~35 GB of per-genus indexes, and it
    carries no coordinates, so --mge would have to call the genes again
    anyway. The assemblies are already on disk, a run costs about a second
    each and is cached, and calling them here means the query and its
    relatives go through one AMRFinderPlus version and database.
    """
    kept: dict[str, dict[str, str]] = {}
    with tempfile.TemporaryDirectory(prefix=".atb-amr-", dir=outdir) as tmp:
        for sample, path in sorted(fasta.items()):
            try:
                found = amr.run(path, Path(tmp) / sample,
                                threads=args.threads, organism=args.organism,
                                database=args.amrfinder_db,
                                extra_args=args.amrfinder_arg,
                                label=sample, cache=cache)
            except ExternalToolError as exc:
                log.warning("amrfinder: %s failed, skipping it: %s",
                            sample, exc)
                continue
            kept[sample] = {e.symbol: e.subtype or e.type
                            for e in found
                            if e.symbol and amr.wanted(e, types)}
    total = sum(len(v) for v in kept.values())
    log.info("atb: %d AMR element(s) across %d relatives", total, len(kept))
    return kept


def _atb_figure(query: Path, placed: Sequence[atb.Hit],
                rows: Mapping[str, Mapping[str, str]], *,
                fasta: Mapping[str, Path],
                query_symbols: set[str],
                relative_elements: Mapping[str, Mapping[str, str]],
                outdir: Path, work: Path, args: argparse.Namespace,
                fragmented: Mapping[str, str], query_caveat: str,
                mge_contexts: Mapping[str, Mapping[str, models.MgeContext]],
                mge_diffs: Sequence[mge.ContextDiff]) -> Path | None:
    """The same figure, on a tree built from ANI rather than from SNPs."""
    genomes = {figure.QUERY_LABEL: query}
    genomes.update({h.sample: fasta[h.sample] for h in placed})
    try:
        names, matrix = ani.triangle(genomes, work, threads=args.threads)
        tree = phylo.neighbour_joining(names, matrix)
    except (ExternalToolError, ValueError) as exc:
        log.warning("figure skipped: could not build a tree from ANI: %s",
                    exc)
        return None

    annotations = {figure.QUERY_LABEL: figure.TipAnnotation(
        label="QUERY", elements=query_symbols, is_query=True)}
    context = _best_context([_atb_meta(rows.get(h.sample, {}))
                             for h in placed])
    for hit in placed:
        meta = _atb_meta(rows.get(hit.sample, {}))
        annotations[hit.sample] = figure.TipAnnotation(
            label=hit.sample, detail=_tip_detail(meta, context),
            elements=set(relative_elements.get(hit.sample, {})))

    columns = sorted(query_symbols.union(
        *(set(relative_elements.get(h.sample, {})) for h in placed))
        if placed else query_symbols)
    if mge_contexts:
        order = mge.order_columns(columns, mge_contexts)
        columns = [s for s in order if s in set(columns)]

    called = analysis.verdicts(
        query_symbols,
        {h.sample: relative_elements.get(h.sample, {}) for h in placed},
        len(placed), fragmented=fragmented, query_caveat=query_caveat)
    verdict_of = {v.symbol: v.verdict for v in called}
    unsure_of = {v.symbol for v in called if not v.confident}
    frag_of = {figure.QUERY_LABEL: query_caveat,
               **{h.sample: fragmented.get(h.sample, "") for h in placed}}

    nested = outdir / report.PHYLO_DIR
    hedge = {} if args.show_all else frag_of

    def draw(cols: Sequence[str], stem: str, suffix: str = "") -> None:
        figure.render(
            tree, annotations, cols, verdict_of, nested / f"{stem}.svg",
            png=outdir / f"{stem}.png",
            title=f"AllTheBacteria neighbours of {query.name}{suffix}",
            scale_unit="ANI distance (100 - ANI)",
            mobile=_mobile_marks(
                [_atb_relative(h, rows.get(h.sample, {})) for h in placed],
                mge_contexts) or None,
            mobile_window=args.mge_window if args.mge else 0,
            contigs=_contig_links(
                [_atb_relative(h, rows.get(h.sample, {})) for h in placed],
                mge_contexts) or None,
            fragmented=hedge, inconclusive=unsure_of)

    draw(columns, "phylogeny")
    phylo.write_newick(tree, nested / "phylogeny.nwk")
    differing = differing_columns(
        columns, verdict_of, {d.symbol for d in mge_diffs
                              if d.verdict != "same"})
    if differing and len(differing) < len(columns):
        draw(differing, "phylogeny_changes", " \u2014 differences only")
        log.info("figure: wrote a differences-only figure with %d of %d "
                 "element(s)", len(differing), len(columns))
    return outdir / "phylogeny.png"


def analyse_query_atb(query: Path, outdir: Path, *,
                      args: argparse.Namespace, cache: Path,
                      types: list[str]) -> str:
    """Run one query against AllTheBacteria instead of Pathogen Detection.

    The answer has the same shape: closest relatives, what AMR elements
    they share with the query, where those sit relative to mobile elements,
    and a tree with the lot annotated on it. What differs is what the
    source can support. ATB has no SNP clusters, no per-cluster tree and no
    AST, so the tree is built here from ANI and the phenotype section is
    absent; in exchange the sketch index covers every assembly, so there is
    no representative set to screen and no cluster to expand.
    """
    outdir.mkdir(parents=True, exist_ok=True)
    log.info("%s -> %s", query.name, outdir)
    work = cache / "atb" / "work"
    work.mkdir(parents=True, exist_ok=True)

    elements = amr.run(query, outdir / report.AMR_DIR, threads=args.threads,
                       organism=args.organism, database=args.amrfinder_db,
                       extra_args=args.amrfinder_arg, cache=cache)
    query_elements = amr.by_symbol(elements, types)
    log.info("query: %d elements found, %d of type %s compared",
             len(elements), len(query_elements), "/".join(types))

    atb.ensure_ready(cache)
    hits = atb.sketch_query(query, cache, knn=args.top,
                            threads=args.threads)
    hits = [h for h in hits if h.sample not in set(args.exclude or ())]
    if not hits:
        raise ClusteauError(
            "no AllTheBacteria genome matched the query; check that the "
            "sketch index is downloaded (`atb sketch fetch`)")
    rows = atb.metadata([h.sample for h in hits], cache)
    fasta = atb.download(rows, cache / "atb" / "assemblies", cache,
                         parallel=args.download_threads)
    placed = [h for h in hits if h.sample in fasta]
    if len(placed) < 2:
        raise ClusteauError(
            f"only {len(placed)} relative assembly downloaded; at least two "
            f"are needed to compare against")
    log.info("ranking: %d relatives kept; closest %s at ANI %.3f",
             len(placed), placed[0].sample, placed[0].ani)

    limits = {"min_n50": args.min_n50, "max_contigs": args.max_contigs}
    query_caveat = quality.from_fasta("query", query).fragmented(**limits)
    if query_caveat:
        log.warning("quality: the query assembly is fragmented (%s), so "
                    "findings that rest on an absence will be marked "
                    "inconclusive", query_caveat)
    fragmented = {
        h.sample: _atb_quality(h, rows.get(h.sample, {})).fragmented(**limits)
        for h in placed}
    poor = sum(1 for v in fragmented.values() if v)
    if poor:
        log.info("quality: %d of %d relatives are too fragmented to argue "
                 "from absence", poor, len(placed))

    relative_elements = _atb_elements(
        {h.sample: fasta[h.sample] for h in placed}, types, outdir,
        args=args, cache=cache)
    mge_diffs: list[mge.ContextDiff] = []
    mge_contexts: dict[str, dict[str, models.MgeContext]] = {}
    mge_genomes: dict[str, models.GenomeMge] = {}
    frag_by_asm = {**fragmented, "query": query_caveat}
    if args.mge:
        shown = {h.sample: fasta[h.sample]
                 for h in placed[:args.mge_relatives]}
        mge_diffs, mge_contexts, mge_genomes = _mobile_context(
            query, elements, shown, outdir, args=args, session=make_session(),
            cache=cache, fragmented=frag_by_asm, core=set(), types=types)
        if mge_genomes.get("query"):
            _export_contigs(query, outdir, genomes=mge_genomes,
                            contexts=mge_contexts,
                            query_symbols=query_elements,
                            relative_elements=relative_elements)

    figure_path = _atb_figure(
        query, placed, rows, fasta=fasta, query_symbols=set(query_elements),
        relative_elements=relative_elements, outdir=outdir, work=work,
        args=args, fragmented=fragmented, query_caveat=query_caveat,
        mge_contexts=mge_contexts, mge_diffs=mge_diffs)

    results = report.Results(
        query=query, group="all bacteria", source=atb.SOURCE,
        metadata={h.sample: _atb_meta(rows.get(h.sample, {}))
                  for h in placed},
        query_elements=query_elements, relative_elements=relative_elements,
        element_types=types,
        relatives=[_atb_relative(h, rows.get(h.sample, {})) for h in placed],
        figure=figure_path,
        mge_diffs=mge_diffs, mge_contexts=mge_contexts,
        mge_genomes=mge_genomes, mge_window=args.mge_window,
        mge_fragmented={} if args.show_all else frag_by_asm,
        fragmented=fragmented, query_caveat=query_caveat,
        show_all=args.show_all, outdir=outdir)
    return report.write(results, outdir)


def query_stem(query: Path) -> str:
    """`isolate42.fna.gz` -> `isolate42`, compression suffixes included."""
    name = query.name
    for suffix in (".gz", ".bz2", ".xz", ".zst"):
        if name.lower().endswith(suffix):
            name = name[:-len(suffix)]
            break
    return Path(name).stem or "query"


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

    `isolate42.fna.gz` -> `20260131-140522_isolate42`, so repeated runs on
    one genome sit side by side in time order instead of overwriting.
    """
    stamp = (now or datetime.now()).strftime("%Y%m%d-%H%M%S")
    return Path(f"{stamp}_{query_stem(query)}")


def _place(source: Path, destdir: Path) -> Path:
    """Put a cached file in the results without a second copy on disk.

    A hard link costs nothing; it falls back to copying when the cache and
    the results are on different filesystems.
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


@dataclass
class GroupData:
    """Everything about one PD organism group, shared by every query."""

    run: str
    meta_path: Path
    by_cluster: dict[str, list[models.Isolate]]
    coverage: models.Coverage
    assemblies: AssemblyCache
    screened: dict[str, models.Isolate]
    fasta: dict[str, Path]


def prepare_group(args: argparse.Namespace, session: requests.Session,
                  cache: Path) -> GroupData:
    """Fetch and screen the group once, however many queries follow."""
    pdg = pdftp.latest_run(session, args.group)
    log.info("group: %s, latest SNP run %s", args.group, pdg)
    isolates = pdftp.cluster_list(session, args.group, pdg, cache)
    log.info("group: %d isolates in the cluster list", len(isolates))
    meta_path = pdftp.metadata_table(session, args.group, pdg, cache)

    by_cluster = analysis.group_by_cluster(isolates)
    if not by_cluster:
        raise ClusteauError("no candidate isolates with assemblies found")
    representatives, coverage = analysis.pick_representatives(
        by_cluster, limit=args.max_candidates, strategy=args.rep_strategy,
        seed=args.seed)
    if args.max_candidates is None:
        log.info("stage 1: screening all %d SNP clusters in the group",
                 coverage.clusters_screened)
    else:
        log.info("stage 1: screening %d of %d SNP clusters (--max-candidates)",
                 coverage.clusters_screened, coverage.clusters_available)

    assemblies = AssemblyCache(cache, args.download_threads)
    screened = {i.asm_acc: i for i in representatives}
    fasta = assemblies.fetch(list(screened), "representative assemblies")
    return GroupData(run=pdg, meta_path=meta_path, by_cluster=by_cluster,
                     coverage=coverage, assemblies=assemblies,
                     screened=screened, fasta=fasta)


def analyse_query(query: Path, outdir: Path, group: GroupData, *,
                  args: argparse.Namespace, session: requests.Session,
                  cache: Path, types: list[str]) -> str:
    """Run one query genome against the prepared group."""
    outdir.mkdir(parents=True, exist_ok=True)
    log.info("%s -> %s", query.name, outdir)
    # 2. AMRFinderPlus on the query.
    elements = amr.run(query, outdir / report.AMR_DIR,
                       threads=args.threads, organism=args.organism,
                       database=args.amrfinder_db,
                       extra_args=args.amrfinder_arg, cache=cache)
    query_elements = amr.by_symbol(elements, types)
    log.info("query: %d elements found, %d of type %s compared",
             len(elements), len(query_elements), "/".join(types))

    # Stage 1: screen the group's cluster representatives.

    assemblies, screened, fasta = group.assemblies, group.screened, group.fasta
    batch = ani.batch_for_memory(args.skani_memory)
    # skani scratch: intermediate, so it must not land in the results.
    with tempfile.TemporaryDirectory(prefix=".skani-",
                                     dir=outdir) as scratch:
        workdir = Path(scratch)
        stage1 = ani.compare(query, fasta, workdir, batch_size=batch,
                             threads=args.threads, min_af=args.min_af,
                             preset=args.skani_preset)
        if not stage1:
            raise ClusteauError(
                "no screened assembly aligned to the query above --min-af. "
                "Check that --group is the right organism group.")
        log.info("stage 1: %d assemblies aligned; best ANI %.2f",
                 len(stage1), stage1[0].ani)

        # 4. Stage 2: expand the best clusters to full membership.
        top = analysis.best_clusters(stage1, screened, limit=args.expand_clusters)
        expanded = {i.asm_acc: i for cluster in top
                    for i in group.by_cluster.get(cluster, [])
                    if i.asm_acc and i.asm_acc not in screened}
        if len(expanded) > args.max_expand:
            log.info("stage 2: capping expansion at %d of %d cluster members "
                     "(--max-expand)", args.max_expand, len(expanded))
            expanded = {k: expanded[k] for k in sorted(expanded)[:args.max_expand]}

        stage2 = []
        if expanded:
            log.info("stage 2: expanding clusters %s -> %d further assemblies",
                     ", ".join(top), len(expanded))
            stage2 = ani.compare(
                query, assemblies.fetch(list(expanded),
                                             "cluster-member assemblies"),
                workdir, threads=args.threads, batch_size=batch,
                min_af=args.min_af, preset=args.skani_preset)

    # 5. Combined ranking.
    ranked = analysis.rank([stage1, stage2], {**screened, **expanded},
                           expanded=expanded, exclude=_csv_set(args.exclude),
                           min_ani=args.min_ani)
    if not ranked:
        raise ClusteauError("no relatives passed the ANI/AF thresholds")
    relatives = ranked[:args.top]
    log.info("ranking: %d relatives kept; closest %s at ANI %.3f in "
             "cluster %s", len(relatives), relatives[0].asm_acc,
             relatives[0].ani, relatives[0].pds_acc)

    # 6. Metadata and AST for the relatives and their whole clusters.
    relative_targets = {r.target_acc for r in relatives if r.target_acc}
    cluster_members = {i.target_acc: i.pds_acc for cluster in top
                       for i in group.by_cluster.get(cluster, []) if i.target_acc}
    collected = metadata.scan(
        group.meta_path, collect=relative_targets | set(cluster_members),
        count_genes=not args.show_all)
    rows = collected.rows
    ast_isolates = collected.ast_isolates
    log.info("metadata: %d isolates (%d relatives + cluster context)",
             len(rows), len(relative_targets))

    # Elements carried by nearly every isolate of this organism group are
    # intrinsic, so they crowd the comparison without informing it.
    core = ({} if args.show_all
            else {s: collected.gene_isolates[s]
                  for s in collected.core_elements(args.core_threshold)})
    if core:
        log.info("elements: hiding %d intrinsic element(s) carried by "
                 ">=%.0f%% of %s's %d isolates, --show-all keeps them: %s",
                 len(core), args.core_threshold * 100, args.group,
                 collected.isolates, ", ".join(sorted(core)))

    subtype_of: dict[str, str] = {}
    if any(t in constants.STRESS_SUBTYPES for t in types):
        subtypes = "/".join(t for t in types
                            if t in constants.STRESS_SUBTYPES)
        subtype_of = catalog.subtypes(catalog.database_dir(args.amrfinder_db))
        if subtype_of:
            log.info("elements: %d gene families read from AMRFinderPlus, to "
                     "pick %s out of PD's stress genotypes",
                     len(subtype_of), subtypes)
        else:
            log.warning("elements: AMRFinderPlus's gene catalogue could not "
                        "be read, so PD's stress genotypes cannot be split "
                        "by subtype and relatives will show no %s genes",
                        subtypes)

    relative_elements = {t: _drop_core(_relative_genotypes(rows.get(t, {}),
                                                           types, subtype_of),
                                       core)
                         for t in relative_targets}
    query_elements = _drop_core(query_elements, core)

    # How far each assembly can be argued from. Keyed both ways because the
    # AMR tables are per target accession and the MGE ones per assembly.
    limits = {"min_n50": args.min_n50, "max_contigs": args.max_contigs}
    query_quality = quality.from_fasta("query", query)
    query_caveat = query_quality.fragmented(**limits)
    if query_caveat:
        log.warning("quality: the query assembly is fragmented (%s), so "
                    "findings that rest on an absence will be marked "
                    "inconclusive", query_caveat)
    frag_by_target = {
        t: quality.from_metadata(t, rows.get(t, {})).fragmented(**limits)
        for t in relative_targets}
    frag_by_asm = {r.asm_acc: frag_by_target.get(r.target_acc, "")
                   for r in relatives if r.asm_acc}
    frag_by_asm["query"] = query_caveat
    poor = sum(1 for v in frag_by_target.values() if v)
    if poor:
        log.info("quality: %d of %d relatives are too fragmented to argue "
                 "from absence", poor, len(frag_by_target))
    relative_ast = {t: a for t in relative_targets
                    if (a := metadata.parse_ast(
                        rows.get(t, {}).get("AST_phenotypes")))}
    cluster_ast = {t: a for t in cluster_members
                   if (a := metadata.parse_ast(
                       rows.get(t, {}).get("AST_phenotypes")))}
    log.info("phenotypes: AST for %d/%d relatives and %d/%d isolates in "
             "the matched clusters", len(relative_ast), len(relative_targets),
             len(cluster_ast), len(cluster_members))

    # 6b. Mobile-element context for the query and the relatives shown.
    mge_diffs: list[mge.ContextDiff] = []
    mge_contexts: dict[str, dict[str, models.MgeContext]] = {}
    mge_genomes: dict[str, models.GenomeMge] = {}
    if args.mge:
        mge_diffs, mge_contexts, mge_genomes = _mobile_context(
            query, elements,
            assemblies.fetch([r.asm_acc for r in relatives if r.asm_acc]
                             [:args.mge_relatives],
                             "relative assemblies for MGE calling"),
            outdir, args=args,
            session=session, cache=cache, fragmented=frag_by_asm,
            core=set(core), types=types)

    tree = None
    if relatives[0].pds_acc:
        cached = pdftp.cluster_tree(session, args.group, relatives[0].pds_acc,
                                    cache)
        if cached:
            tree = _place(cached, outdir / report.PHYLO_DIR)
    svg = build_figure(relatives, query_elements, relative_elements, tree,
                       outdir, group=args.group, metadata=rows,
                       mobile=_mobile_marks(relatives, mge_contexts),
                       mobile_window=args.mge_window if args.mge else 0,
                       contigs=_contig_links(relatives, mge_contexts),
                       column_order=mge.order_columns(
                           sorted({s for e in relative_elements.values()
                                   for s in e} | set(query_elements)),
                           mge_contexts) if mge_contexts else None,
                       # --show-all asserts every finding, so nothing on
                       # the figure is hedged either.
                       fragmented={} if args.show_all else frag_by_target,
                       query_caveat="" if args.show_all else query_caveat,
                       context_changed={d.symbol for d in mge_diffs
                                        if d.verdict != "same"})

    if args.mge and mge_genomes.get("query"):
        _export_contigs(query, outdir, genomes=mge_genomes,
                        contexts=mge_contexts, query_symbols=query_elements,
                        relative_elements=relative_elements)

    # 7. Report.
    results = report.Results(
        query=query, group=args.group, run=group.run,
        coverage=group.coverage,
        relatives=relatives, ranked=ranked, expanded_clusters=top,
        metadata=rows, query_elements=query_elements,
        relative_elements=relative_elements, element_types=types,
        relative_ast=relative_ast, cluster_ast=cluster_ast,
        cluster_of=cluster_members, cluster_isolates=len(cluster_members),
        ast_isolates=ast_isolates, tree=tree, figure=svg,
        mge_diffs=mge_diffs, mge_contexts=mge_contexts,
        mge_genomes=mge_genomes, mge_window=args.mge_window,
        mge_fragmented={} if args.show_all else frag_by_asm,
        fragmented=frag_by_target, query_caveat=query_caveat,
        show_all=args.show_all, outdir=outdir, core_elements=core,
        core_threshold=args.core_threshold,
        group_isolates=collected.isolates)
    return report.write(results, outdir)




def _drop_core(elements: Mapping[str, _T], core: Mapping[str, int],
               ) -> dict[str, _T]:
    """The elements worth comparing: everything but the group's core."""
    return {k: v for k, v in elements.items() if k not in core}


def _mobile_marks(
    relatives: Sequence[models.Relative],
    contexts: Mapping[str, Mapping[str, models.MgeContext]],
) -> dict[str, set[str]]:
    """Per figure tip, the AMR genes sitting within the window of a
    recombinase, which the figure draws a box around.

    The contexts are keyed by assembly accession and "query"; the figure's
    tips are PD target accessions and the query label, so they are matched
    up here rather than in the figure. Replicon stays out of the figure and
    is reported in the tables, where it can be read properly.
    """
    names = {r.asm_acc: r.target_acc for r in relatives if r.asm_acc}
    names["query"] = figure.QUERY_LABEL
    marks: dict[str, set[str]] = {}
    for genome, found in contexts.items():
        tip = names.get(genome)
        if tip:
            marks[tip] = {symbol for symbol, context in found.items()
                          if context.mge_class != "none"}
    return marks


def _contig_links(
    relatives: Sequence[models.Relative],
    contexts: Mapping[str, Mapping[str, models.MgeContext]],
) -> dict[str, dict[str, list[str]]]:
    """Per figure tip, the contigs carrying more than one AMR gene."""
    names = {r.asm_acc: r.target_acc for r in relatives if r.asm_acc}
    names["query"] = figure.QUERY_LABEL
    links = {}
    for genome, found in contexts.items():
        tip = names.get(genome)
        if tip and (shared := mge.shared_contigs(found)):
            links[tip] = shared
    return links


def _mobile_context(
    query: Path, query_elements: Sequence[models.AmrElement],
    fasta: Mapping[str, Path], outdir: Path, *,
    args: argparse.Namespace, session: requests.Session, cache: Path,
    fragmented: Mapping[str, str], core: set[str], types: Sequence[str],
) -> tuple[list[mge.ContextDiff], dict[str, dict[str, models.MgeContext]],
           dict[str, models.GenomeMge]]:
    """Annotate the query and its relatives, then compare AMR gene contexts.

    The relatives need their own AMRFinderPlus run whichever source they
    came from: neither PD nor ATB publishes coordinates with its gene
    symbols, and a context needs coordinates. `fasta` is the relatives
    already on disk, keyed by the name they are reported under.
    """
    prof = mge.profiles(session, cache)

    genomes: dict[str, models.GenomeMge] = {}
    contexts: dict[str, dict[str, models.MgeContext]] = {}
    log.info("mge: annotating the query and %d relatives (Prodigal, HMMER "
             "and AMRFinderPlus per genome)", len(fasta))
    with tempfile.TemporaryDirectory(prefix=".mge-", dir=outdir) as scratch:
        work = Path(scratch)
        targets: list[tuple[str, Path]] = [("query", query)]
        targets += sorted(fasta.items())
        for name, path in targets:
            try:
                genome = mge.annotate(name, path, prof, work, cache)
            except ExternalToolError as exc:
                log.warning("mge: annotation failed for %s, skipping it: %s",
                            name, exc)
                continue
            # The query was already annotated in step 2; only the relatives
            # need a run of their own.
            if name == "query":
                elements: Sequence[models.AmrElement] = query_elements
            else:
                elements = amr.run(path, work / name, threads=args.threads,
                                   organism=args.organism,
                                   database=args.amrfinder_db,
                                   extra_args=args.amrfinder_arg,
                                   label=name, cache=cache)
            genomes[name] = genome
            # The same elements the rest of the report compares: the chosen
            # types, minus the group's intrinsic ones.
            contexts[name] = mge.per_symbol(mge.contexts(
                genome, [e for e in elements
                         if e.symbol not in core and amr.wanted(e, types)],
                window=args.mge_window))

    query_contexts = contexts.get("query", {})
    others = {k: v for k, v in contexts.items() if k != "query"}
    diffs = mge.compare(query_contexts, others, fragmented,
                        show_all=args.show_all)
    differing = sum(1 for d in diffs if d.verdict == "different")
    if artifacts.summary():
        log.info("cache: reused earlier annotation (%s); --cache holds it",
                 artifacts.summary())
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

    Gained AMR genes and newly seen recombinases are written to separate
    files: one asks what the query picked up, the other what might have
    carried it, and conflating them would beg the question.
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


def _outdir_for(args: argparse.Namespace, query: Path, batch: bool) -> Path:
    """Where one query's results go.

    With an explicit --outdir a batch gets one subdirectory per query, named
    after it; a single query uses --outdir as given.
    """
    if args.outdir is None:
        return default_outdir(query)
    return args.outdir / query_stem(query) if batch else args.outdir


def run(args: argparse.Namespace) -> str:
    """Execute the pipeline for every query and return the reports."""
    atb_source = args.source == "atb"
    if atb_source:
        atb.require()
        if args.group:
            log.info("--group is ignored with --source atb: the sketch "
                     "index covers every species at once")
    elif not args.group:
        raise ClusteauError("--group is required (or use --source atb)")
    queries = resolve_queries(args)

    types = _element_types(args.element_types)
    session = make_session()
    cache = args.cache
    cache.mkdir(parents=True, exist_ok=True)

    batch = len(queries) > 1
    if batch and not atb_source:
        log.info("%d query genomes against %s; the group is screened once",
                 len(queries), args.group)
    group = None if atb_source else prepare_group(args, session, cache)

    reports, failed = [], []
    for index, query in enumerate(queries, start=1):
        if batch:
            log.info("[%d/%d] %s", index, len(queries), query.name)
        outdir = _outdir_for(args, query, batch)
        try:
            if group is None:
                reports.append(analyse_query_atb(
                    query, outdir, args=args, cache=cache, types=types))
            else:
                reports.append(analyse_query(
                    query, outdir, group, args=args, session=session,
                    cache=cache, types=types))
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
    return ("\n" + "-" * 76 + "\n\n").join(reports)


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    logging.basicConfig(
        level=(logging.DEBUG if args.verbose
               else logging.WARNING if args.quiet else logging.INFO),
        format="[clusteau] %(message)s", stream=sys.stderr)

    try:
        session = make_session()
        if args.list_groups:
            print("\n".join(pdftp.list_groups(session)))
            return 0
        # --source atb searches every species at once, so it needs no group.
        needs_group = args.source != "atb"
        if not (args.query or args.query_list) or (needs_group
                                                   and not args.group):
            parser.print_usage(sys.stderr)
            raise ClusteauError(
                "--group and one of --query / --query-list are required"
                if needs_group else
                "one of --query / --query-list is required")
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
