"""Command-line interface and pipeline orchestration."""

from __future__ import annotations

import argparse
import logging
import os
import sys
from collections.abc import Mapping, Sequence
from pathlib import Path

from inspector_clusteau import (
    __version__,
    amr,
    analysis,
    ani,
    figure,
    metadata,
    models,
    pdftp,
    phylo,
    report,
)
from inspector_clusteau.assemblies import AssemblyCache
from inspector_clusteau.constants import ELEMENT_TYPES
from inspector_clusteau.errors import ClusteauError
from inspector_clusteau.fetch import make_session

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
    parser.add_argument("--query", type=Path,
                        help="query genome FASTA (nucleotide)")
    parser.add_argument("--group",
                        help="PD organism group, i.e. the directory name under "
                             "pathogen/Results (e.g. Klebsiella)")
    parser.add_argument("--outdir", type=Path, default=Path("inspector_clusteau_out"))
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
    group.add_argument("--element-types", default="AMR",
                       help=f"element types compared: comma-separated subset "
                            f"of {','.join(ELEMENT_TYPES)} (default: AMR)")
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


def _relative_genotypes(row, types: list[str]) -> dict[str, str]:
    """PD genotype summaries for one isolate, limited to the wanted types."""
    columns = {"AMR": "AMR_genotypes", "STRESS": "stress_genotypes",
               "VIRULENCE": "virulence_genotypes"}
    found: dict[str, str] = {}
    for element_type in types:
        found.update(metadata.parse_genotypes(row.get(columns[element_type])))
    return found



def build_figure(
        relatives: Sequence[models.Relative],
        query_elements: Mapping[str, object],
        relative_elements: Mapping[str, Mapping[str, str]],
        bundle: Path | None,
        outdir: Path,
        *,
        group: str,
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
    verdict_of = {v.symbol: v.verdict for v in analysis.verdicts(
        query_symbols, {r.target_acc: relative_elements.get(r.target_acc, {})
                        for r in placed}, len(placed))}

    annotations = {figure.QUERY_LABEL: figure.TipAnnotation(
        label="QUERY", elements=query_symbols, is_query=True)}
    for r in placed:
        annotations[r.target_acc] = figure.TipAnnotation(
            label=f"{r.asm_acc}  {r.ani:.2f}%",
            elements=set(relative_elements.get(r.target_acc, {})))

    if missing:
        log.info("figure: %d of %d relatives sit outside cluster %s and are "
                 "omitted", len(missing), len(relatives), placed[0].pds_acc)

    path = figure.render(
        pruned, annotations, columns, verdict_of, outdir / "phylogeny.svg",
        title=f"{group} cluster {placed[0].pds_acc}")
    phylo.write_newick(pruned, outdir / "phylogeny.nwk")
    return path

def run(args: argparse.Namespace) -> str:
    """Execute the pipeline and return the plain-text report."""
    if not args.query or not args.group:
        raise ClusteauError("--query and --group are required")
    if not args.query.exists():
        raise ClusteauError(f"query genome not found: {args.query}")

    types = _element_types(args.element_types)
    session = make_session()
    outdir, cache = args.outdir, args.cache
    cache.mkdir(parents=True, exist_ok=True)

    # 1. Locate the run and its tables.
    pdg = pdftp.latest_run(session, args.group)
    log.info("organism group %s, latest SNP run %s", args.group, pdg)
    isolates = pdftp.cluster_list(session, args.group, pdg, cache)
    log.info("cluster list: %d isolates", len(isolates))
    meta_path = pdftp.metadata_table(session, args.group, pdg, cache)

    # 2. AMRFinderPlus on the query.
    elements = amr.run(args.query, outdir,
                       threads=args.threads, organism=args.organism,
                       database=args.amrfinder_db,
                       extra_args=args.amrfinder_arg)
    query_elements = amr.by_symbol(elements, types)
    log.info("query AMRFinderPlus: %d elements total, %d of type %s",
             len(elements), len(query_elements), "/".join(types))

    # 3. Stage 1: screen one representative per cluster, every cluster in the
    #    group unless --max-candidates subsamples.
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
    workdir = outdir / "work"
    batch = ani.batch_for_memory(args.skani_memory)
    stage1 = ani.compare(args.query, fasta, workdir, batch_size=batch,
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
                for i in by_cluster.get(cluster, [])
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
            args.query, assemblies.fetch(list(expanded),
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
    log.info("top relative: %s ANI=%.3f cluster=%s", relatives[0].asm_acc,
             relatives[0].ani, relatives[0].pds_acc)

    # 6. Metadata and AST for the relatives and their whole clusters.
    relative_targets = {r.target_acc for r in relatives if r.target_acc}
    cluster_members = {i.target_acc: i.pds_acc for cluster in top
                       for i in by_cluster.get(cluster, []) if i.target_acc}
    collected = metadata.scan(
        meta_path, collect=relative_targets | set(cluster_members))
    rows = collected.rows
    ast_isolates = collected.ast_isolates
    log.info("metadata for %d isolates (%d relatives + cluster context)",
             len(rows), len(relative_targets))

    relative_elements = {t: _relative_genotypes(rows.get(t, {}), types)
                         for t in relative_targets}
    relative_ast = {t: a for t in relative_targets
                    if (a := metadata.parse_ast(
                        rows.get(t, {}).get("AST_phenotypes")))}
    cluster_ast = {t: a for t in cluster_members
                   if (a := metadata.parse_ast(
                       rows.get(t, {}).get("AST_phenotypes")))}
    log.info("AST phenotypes: %d/%d relatives, %d/%d isolates in matched "
             "clusters", len(relative_ast), len(relative_targets),
             len(cluster_ast), len(cluster_members))

    tree = None
    if relatives[0].pds_acc:
        tree = pdftp.cluster_tree(session, args.group, relatives[0].pds_acc,
                                  outdir)
    svg = build_figure(relatives, query_elements, relative_elements, tree,
                       outdir, group=args.group)

    # 7. Report.
    results = report.Results(
        query=args.query, group=args.group, run=pdg, coverage=coverage,
        relatives=relatives, ranked=ranked, expanded_clusters=top,
        metadata=rows, query_elements=query_elements,
        relative_elements=relative_elements, element_types=types,
        relative_ast=relative_ast, cluster_ast=cluster_ast,
        cluster_of=cluster_members, cluster_isolates=len(cluster_members),
        ast_isolates=ast_isolates, tree=tree, figure=svg)
    return report.write(results, outdir)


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
        if not args.query or not args.group:
            parser.print_usage(sys.stderr)
            raise ClusteauError("--query and --group are required")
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
