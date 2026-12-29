"""Command-line interface: the options, their validation, and `main`.

What a run then does with them is in `pipeline`.
"""

from __future__ import annotations

import argparse
import logging
import os
import sys
from pathlib import Path

from inspector_clusteau import (
    __version__,
    amr,
    analysis,
    ani,
    mge,
    pdftp,
    pipeline,
    quality,
    rng,
    sources,
)
from inspector_clusteau.errors import ClusteauError
from inspector_clusteau.fetch import make_session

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
            "INSPECTOR_CLUSTEAU_CACHE",
            Path.home() / ".cache" / "inspector_clusteau")),
        help="persistent cache for downloaded tables, assemblies, "
             "profiles and annotation output (default: "
             "$INSPECTOR_CLUSTEAU_CACHE, else ~/.cache/inspector_clusteau)")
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
    group.add_argument("--skani-preset", choices=ani.SKANI_PRESETS,
                       default=None,
                       help="use medium or slow for fragmented assemblies")
    group.add_argument("--exclude", default="",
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
                            "firm finding, and keep the organism group's "
                            "intrinsic elements in the comparison. By "
                            "default a finding that rests on an absence in "
                            "a fragmented assembly is marked inconclusive "
                            "and intrinsic elements are hidden")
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
        "Used for the query and for every relative annotated here: one "
        "whose source publishes no genotypes, and every relative under "
        "--mge. A relative annotated here is compared on those calls; "
        "Pathogen Detection relatives are otherwise compared on the "
        "genotypes PD publishes.")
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
                            "pd, NCBI Pathogen Detection (needs --pd-group); "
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
                       default=",".join(amr.DEFAULT_ELEMENT_TYPES),
                       help=f"element types compared: comma-separated subset "
                            f"of {','.join(amr.ELEMENT_TYPES)} (default: "
                            f"{','.join(amr.DEFAULT_ELEMENT_TYPES)})")
    return parser


def csv_set(value: str | None) -> set[str]:
    """A comma-separated option as a set, blanks dropped."""
    return {item.strip() for item in (value or "").split(",") if item.strip()}


def element_types(value: str) -> list[str]:
    """`--element-types amr,stress` as the names AMRFinderPlus uses."""
    types = [t.strip().upper() for t in value.split(",") if t.strip()]
    unknown = sorted(set(types) - set(amr.ELEMENT_TYPES))
    if unknown:
        raise ClusteauError(
            f"unknown --element-types: {', '.join(unknown)}. "
            f"Choose from {', '.join(amr.ELEMENT_TYPES)}.")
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


def check_arguments(args: argparse.Namespace) -> None:
    """Refuse options that do not make a run, and parse the listed ones.

    `--source`, `--element-types` and `--exclude` arrive as comma-separated
    text and leave as a list, a list and a set, which is how the rest of
    the program reads them.
    """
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
    args.source = names
    args.element_types = element_types(args.element_types)
    args.exclude = csv_set(args.exclude)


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

    # Each genome once, in the order given.
    unique: dict[Path, Path] = {}
    for path in paths:
        unique.setdefault(path.resolve(), path)
    return list(unique.values())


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
        check_arguments(args)
        print(pipeline.run(resolve_queries(args), args))
        return 0
    except ClusteauError as exc:
        log.error("%s", exc)
        return 1
    except KeyboardInterrupt:
        log.error("interrupted")
        return 130


if __name__ == "__main__":
    sys.exit(main())
