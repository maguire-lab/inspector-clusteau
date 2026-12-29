"""Where relatives come from, and how they are made comparable.

Three sources answer the same question from different material. Pathogen
Detection has SNP clusters, published genotypes and AST, and needs an
organism group named. AllTheBacteria has 2.76M assemblies behind a sketch
index and needs only the query. A local collection is whatever assemblies
are on this machine. Each returns a list of `Neighbour`, so the comparison,
the figure and the report are written once rather than once per source.

Asking for more than one source forces two things to happen here. Sketch
ANI and alignment ANI are not the same number, so every candidate is
re-measured with skani before anything is ranked or cut to --top;
otherwise the ranking would record which database found a genome rather
than how close it is. And PD and ATB overlap heavily, so a genome found
twice is dropped on the BioSample accession they share, keeping whichever
source was asked first.

Every source reads the run's options from the parsed command line: `args`
is the one settings object of a run, with `--source`, `--element-types`
and `--exclude` already split into collections.
"""

from __future__ import annotations

import argparse
import logging
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path

import requests

from inspector_clusteau import (
    amr,
    analysis,
    ani,
    atb,
    catalog,
    local,
    metadata,
    models,
    pdftp,
    quality,
)
from inspector_clusteau.assemblies import AssemblyCache
from inspector_clusteau.errors import ClusteauError

log = logging.getLogger("inspector_clusteau")

#: What --source accepts, in the order a mixture is searched and a
#: duplicate resolved.
NAMES = ("pd", "atb", "local")


@dataclass(frozen=True)
class Neighbour:
    """One relative, as the source that found it describes it.

    `name` is the genome's identity for the rest of the run: it keys every
    table, labels its figure tip and names its MGE annotation. PD uses the
    target accession, ATB the sample accession, a local collection the file
    name.
    """

    relative: models.Relative
    #: The assembly, on disk and ready to annotate.
    fasta: Path
    #: Isolate metadata under PD's field names, empty where the source
    #: publishes none.
    row: Mapping[str, str] = field(default_factory=dict)
    #: Gene symbol -> qualifier where the source publishes genotypes, as
    #: PD does. None means "call them here with AMRFinderPlus".
    elements: Mapping[str, str] | None = None
    #: Published assembly statistics. None means "measure the FASTA".
    stats: quality.Quality | None = None

    @property
    def name(self) -> str:
        return self.relative.target_acc

    @property
    def source(self) -> str:
        return self.relative.source

    def fragmented(self, *, min_n50: int, max_contigs: int) -> str:
        """Why this assembly cannot support an argument from absence."""
        stats = self.stats or quality.from_fasta(self.name, self.fasta)
        return stats.fragmented(min_n50=min_n50, max_contigs=max_contigs)


@dataclass
class PdContext:
    """What Pathogen Detection knows beyond the relatives themselves.

    No other source has a SNP cluster, an AST phenotype or a view of a
    whole organism group, so this is empty unless PD was asked.
    """

    #: Whether PD was actually asked. False leaves every field below
    #: at its empty default, which is what a run without PD reports.
    searched: bool = False
    run: str = ""
    coverage: models.Coverage | None = None
    #: Everything that aligned, of which the neighbours are the top few.
    ranked: Sequence[models.Relative] = ()
    expanded_clusters: Sequence[str] = ()
    #: Measured AST per relative, and per isolate of the matched clusters:
    #: the larger sample the relatives' own tally is read against.
    relative_ast: Mapping[str, Mapping[str, str]] = field(default_factory=dict)
    cluster_ast: Mapping[str, Mapping[str, str]] = field(default_factory=dict)
    #: Isolate -> cluster, over every member of the matched clusters.
    cluster_of: Mapping[str, str] = field(default_factory=dict)
    #: Isolates in the whole group with any AST at all.
    ast_isolates: int = 0
    #: Elements carried by nearly every isolate of the group, with the
    #: count carrying each. Intrinsic, so hidden unless --show-all.
    core: Mapping[str, int] = field(default_factory=dict)
    core_threshold: float = 0.0
    group_isolates: int = 0
    #: The cluster's published tree, still in the cache.
    tree_bundle: Path | None = None


@dataclass
class SourceResult:
    """One source's answer for one query."""

    neighbours: list[Neighbour]
    pd: PdContext | None = None


class Source:
    """One place relatives can come from."""

    #: As spelled in --source.
    name = ""
    #: How a figure title names it.
    title = ""

    def __init__(self, args: argparse.Namespace,
                 session: requests.Session) -> None:
        self.args = args
        self.session = session

    @property
    def label(self) -> str:
        """How the report names this source."""
        raise NotImplementedError

    @property
    def population(self) -> str:
        """What the report calls the genomes the query was compared against."""
        raise NotImplementedError

    def prepare(self) -> None:
        """Whatever is done once per run, however many queries follow."""

    def find(self, query: Path, workdir: Path) -> SourceResult:
        """The relatives this source offers for one query."""
        raise NotImplementedError


def _skani(query: Path, references: Mapping[str, Path], workdir: Path,
           args: argparse.Namespace) -> list[models.AniHit]:
    """The query against these references, under the run's skani options."""
    return ani.compare(query, references, workdir, threads=args.threads,
                       min_af=args.min_af, preset=args.skani_preset,
                       memory_gb=args.skani_memory)


# --------------------------------------------------------------------------
# Pathogen Detection
# --------------------------------------------------------------------------

@dataclass
class GroupData:
    """Everything about one PD organism group, shared by every query."""

    run: str
    meta_path: Path
    by_cluster: dict[str, list[models.Isolate]]
    coverage: models.Coverage
    assemblies: AssemblyCache
    #: The cluster representatives, by assembly accession, and their FASTA.
    screened: dict[str, models.Isolate]
    fasta: dict[str, Path]


def relative_genotypes(row: Mapping[str, str], types: Sequence[str],
                       subtype_of: Mapping[str, str] | None = None,
                       ) -> dict[str, str]:
    """PD genotype summaries for one isolate, limited to the wanted types.

    PD gives one undifferentiated `stress_genotypes` column, so asking for
    a single stress subtype means classifying its symbols against
    AMRFinderPlus's catalogue. Without the catalogue the subtype cannot be
    told and the symbols are left out.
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


class PdSource(Source):
    """NCBI Pathogen Detection, screened in two stages with skani."""

    name = "pd"
    title = "Pathogen Detection"

    def __init__(self, args: argparse.Namespace,
                 session: requests.Session) -> None:
        super().__init__(args, session)
        self.group: GroupData | None = None
        #: Gene symbol -> STRESS subtype, to split PD's stress column.
        self.subtype_of: dict[str, str] = {}

    @property
    def label(self) -> str:
        return "NCBI Pathogen Detection"

    @property
    def population(self) -> str:
        return str(self.args.pd_group)

    def prepare(self) -> None:
        """Fetch and screen the group once, however many queries follow."""
        args, session, cache = self.args, self.session, self.args.cache
        run = pdftp.latest_run(session, args.pd_group)
        log.info("group: %s, latest SNP run %s", args.pd_group, run)
        isolates = pdftp.cluster_list(session, args.pd_group, run, cache)
        log.info("group: %d isolates in the cluster list", len(isolates))
        meta_path = pdftp.metadata_table(session, args.pd_group, run, cache)

        by_cluster = analysis.group_by_cluster(isolates)
        if not by_cluster:
            raise ClusteauError("no candidate isolates with assemblies found")
        representatives, coverage = analysis.pick_representatives(
            by_cluster, limit=args.pd_max_candidates,
            strategy=args.pd_rep_strategy, seed=args.seed)
        if args.pd_max_candidates is None:
            log.info("stage 1: screening all %d SNP clusters in the group",
                     coverage.clusters_screened)
        else:
            log.info("stage 1: screening %d of %d SNP clusters "
                     "(--pd-max-candidates)", coverage.clusters_screened,
                     coverage.clusters_available)

        assemblies = AssemblyCache(cache, args.threads)
        screened = {i.asm_acc: i for i in representatives}
        fasta = assemblies.fetch(list(screened), "representative assemblies")
        self.group = GroupData(run=run, meta_path=meta_path,
                               by_cluster=by_cluster, coverage=coverage,
                               assemblies=assemblies, screened=screened,
                               fasta=fasta)
        self.subtype_of = self._stress_catalogue()

    def _stress_catalogue(self) -> dict[str, str]:
        """AMRFinderPlus's gene families, to split PD's stress column.

        Only needed when a STRESS subtype is being compared: PD reports every
        stress gene in one column, and nothing in it says which subtype a
        symbol belongs to.
        """
        wanted = [t for t in self.args.element_types
                  if t in amr.STRESS_SUBTYPES]
        if not wanted:
            return {}
        subtype_of = catalog.subtypes(
            catalog.database_dir(self.args.afp_db))
        if subtype_of:
            log.info("elements: %d gene families read from AMRFinderPlus, to "
                     "pick %s out of PD's stress genotypes",
                     len(subtype_of), "/".join(wanted))
        else:
            log.warning("elements: AMRFinderPlus's gene catalogue could not "
                        "be read, so PD's stress genotypes cannot be split "
                        "by subtype and relatives will show no %s genes",
                        "/".join(wanted))
        return subtype_of

    def find(self, query: Path, workdir: Path) -> SourceResult:
        group = self.group
        if group is None:                       # pragma: no cover - misuse
            raise ClusteauError("the PD group was never prepared")
        args = self.args

        # Stage 1: the query against one representative per cluster.
        stage1 = _skani(query, group.fasta, workdir, args)
        if not stage1:
            raise ClusteauError(
                "no screened assembly aligned to the query above --min-af. "
                "Check that --pd-group is the right organism group.")
        log.info("stage 1: %d assemblies aligned; best ANI %.2f",
                 len(stage1), stage1[0].ani)

        # Stage 2: expand the best-matching clusters to full membership.
        best = analysis.best_clusters(stage1, group.screened,
                                      limit=args.pd_expand_clusters)
        expanded = {i.asm_acc: i for cluster in best
                    for i in group.by_cluster.get(cluster, [])
                    if i.asm_acc and i.asm_acc not in group.screened}
        if len(expanded) > args.pd_max_expand:
            log.info("stage 2: capping expansion at %d of %d cluster members "
                     "(--pd-max-expand)", args.pd_max_expand, len(expanded))
            expanded = {k: expanded[k]
                        for k in sorted(expanded)[:args.pd_max_expand]}

        stage2: list[models.AniHit] = []
        member_fasta: dict[str, Path] = {}
        if expanded:
            log.info("stage 2: expanding clusters %s -> %d further assemblies",
                     ", ".join(best), len(expanded))
            member_fasta = group.assemblies.fetch(
                list(expanded), "cluster-member assemblies")
            stage2 = _skani(query, member_fasta, workdir, args)

        ranked = analysis.rank([stage1, stage2],
                               {**group.screened, **expanded},
                               expanded=expanded, exclude=args.exclude,
                               min_ani=args.min_ani)
        if not ranked:
            raise ClusteauError("no relatives passed the ANI/AF thresholds")
        ranked = [replace(r, source=self.name) for r in ranked]
        relatives = ranked[:args.top]
        log.info("pd: %d relative(s) offered; closest %s at ANI %.3f in "
                 "cluster %s", len(relatives), relatives[0].asm_acc,
                 relatives[0].ani, relatives[0].pds_acc)

        # One pass over the metadata table serves the relatives and the
        # cluster context behind the AST section.
        members = {i.target_acc: i.pds_acc for cluster in best
                   for i in group.by_cluster.get(cluster, []) if i.target_acc}
        targets = {r.target_acc for r in relatives if r.target_acc}
        collected = metadata.scan(group.meta_path,
                                  collect=targets | set(members),
                                  count_genes=not args.show_all)
        log.info("metadata: %d isolates (%d relatives + cluster context)",
                 len(collected.rows), len(targets))

        on_disk = {**group.fasta, **member_fasta}
        return SourceResult(
            neighbours=self._neighbours(relatives, on_disk, collected.rows),
            pd=self._context(ranked, targets, members, collected,
                             group=group, expanded_clusters=best))

    def _neighbours(self, relatives: Sequence[models.Relative],
                    on_disk: Mapping[str, Path],
                    rows: Mapping[str, Mapping[str, str]],
                    ) -> list[Neighbour]:
        """The ranked relatives, with their metadata and assemblies.

        Every relative aligned to the query, so its assembly was fetched
        for that and is still in the cache; `on_disk` is a lookup, not a
        download.
        """
        found = []
        for relative in relatives:
            fasta = on_disk.get(relative.asm_acc)
            if fasta is None:                   # pragma: no cover - defensive
                log.warning("pd: %s ranked without an assembly on disk, "
                            "dropping it", relative.asm_acc)
                continue
            row = rows.get(relative.target_acc, {})
            found.append(Neighbour(
                relative=relative, fasta=fasta, row=row,
                elements=relative_genotypes(row, self.args.element_types,
                                            self.subtype_of),
                stats=quality.from_metadata(relative.target_acc, row)))
        return found

    def _context(self, ranked: Sequence[models.Relative], targets: set[str],
                 members: Mapping[str, str],
                 collected: metadata.ScanResult, *, group: GroupData,
                 expanded_clusters: Sequence[str]) -> PdContext:
        """AST, cluster membership, the group's core genes and the tree.

        `ranked` is every aligned genome, best first; `targets` the
        relatives kept from it, and `members` every isolate of the
        clusters they matched.
        """
        args = self.args

        core = ({} if args.show_all
                else {s: collected.gene_isolates[s]
                      for s in collected.core_elements(args.pd_core_threshold)})
        if core:
            log.info("elements: hiding %d intrinsic element(s) carried by "
                     ">=%.0f%% of %s's %d isolates, --show-all keeps them: %s",
                     len(core), args.pd_core_threshold * 100, args.pd_group,
                     collected.isolates, ", ".join(sorted(core)))

        def measured(isolates: set[str]) -> dict[str, dict[str, str]]:
            return {t: a for t in isolates
                    if (a := metadata.parse_ast(
                        collected.rows.get(t, {}).get("AST_phenotypes")))}

        relative_ast, cluster_ast = measured(targets), measured(set(members))
        log.info("phenotypes: AST for %d/%d relatives and %d/%d isolates in "
                 "the matched clusters", len(relative_ast), len(targets),
                 len(cluster_ast), len(members))

        bundle = None
        if ranked and ranked[0].pds_acc:
            bundle = pdftp.cluster_tree(self.session, args.pd_group,
                                        ranked[0].pds_acc, args.cache)
        return PdContext(
            searched=True, core_threshold=args.pd_core_threshold,
            run=group.run, coverage=group.coverage, ranked=ranked,
            expanded_clusters=list(expanded_clusters),
            relative_ast=relative_ast, cluster_ast=cluster_ast,
            cluster_of=members, ast_isolates=collected.ast_isolates,
            core=core, group_isolates=collected.isolates,
            tree_bundle=bundle)


# --------------------------------------------------------------------------
# AllTheBacteria
# --------------------------------------------------------------------------

def atb_quality(sample: str, row: Mapping[str, str],
                n50: int = 0) -> quality.Quality:
    """ATB's own assembly statistics, as the quality check wants them."""
    def whole(name: str) -> int:
        try:
            return int(float(row.get(name) or 0))
        except (TypeError, ValueError):
            return 0
    return quality.Quality(accession=sample, contigs=whole("number"),
                           n50=whole("N50") or n50,
                           length=whole("total_length"))


def atb_row(row: Mapping[str, str]) -> dict[str, str]:
    """ATB metadata under the field names the report and figure read."""
    return {
        "collection_date": row.get("collection_date", ""),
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


class AtbSource(Source):
    """AllTheBacteria, searched through its sketch index."""

    name = "atb"
    title = "AllTheBacteria"

    @property
    def label(self) -> str:
        return "AllTheBacteria (2.76M assemblies, sketch index)"

    @property
    def population(self) -> str:
        return "all bacteria"

    def prepare(self) -> None:
        atb.ensure_ready(self.args.cache)

    def find(self, query: Path, workdir: Path) -> SourceResult:
        args, cache = self.args, self.args.cache
        hits = atb.sketch_query(query, cache, knn=args.top,
                                threads=args.threads)
        hits = [h for h in hits
                if h.sample not in args.exclude and h.ani >= args.min_ani]
        if not hits:
            raise ClusteauError(
                "no AllTheBacteria genome matched the query; check that the "
                "sketch index is downloaded (`atb sketch fetch`)")
        rows = atb.metadata([h.sample for h in hits], cache)
        fasta = atb.download(rows, cache / "atb" / "assemblies", cache,
                             parallel=args.threads)
        found = []
        for hit in hits:
            if hit.sample not in fasta:
                continue
            row = rows.get(hit.sample, {})
            found.append(Neighbour(
                relative=models.Relative(
                    isolate=models.Isolate(pds_acc="", target_acc=hit.sample,
                                           biosample_acc=hit.sample,
                                           asm_acc=hit.sample),
                    ani=hit.ani, af_ref=0.0, af_query=0.0, stage="sketch",
                    ref_name=row.get("sylph_species", "") or hit.species,
                    source=self.name),
                fasta=fasta[hit.sample], row=atb_row(row),
                stats=atb_quality(hit.sample, row, hit.n50)))
        return SourceResult(neighbours=found)


# --------------------------------------------------------------------------
# A local collection
# --------------------------------------------------------------------------

class LocalSource(Source):
    """Assemblies already on this machine, ranked with skani."""

    name = "local"
    title = "Local"

    def __init__(self, args: argparse.Namespace,
                 session: requests.Session) -> None:
        super().__init__(args, session)
        self.genomes: dict[str, Path] = {}

    @property
    def label(self) -> str:
        return f"local collection ({len(self.genomes)} genomes)"

    @property
    def population(self) -> str:
        return "a local collection"

    def prepare(self) -> None:
        self.genomes = local.collect(self.args.genomes or [])
        log.info("local: %d assemblies in the collection", len(self.genomes))

    def find(self, query: Path, workdir: Path) -> SourceResult:
        args = self.args
        references = local.without(self.genomes, query, args.exclude)
        if not references:
            raise ClusteauError(
                "the local collection holds nothing to compare against "
                "once the query itself is left out")
        log.info("local: comparing the query against %d assemblies",
                 len(references))
        hits = _skani(query, references, workdir, args)
        kept = [h for h in hits if h.ani >= args.min_ani][:args.top]
        if not kept:
            raise ClusteauError(
                "no local assembly is comparable to the query: "
                f"{len(hits)} of {len(references)} aligned above --min-af"
                + (f", none at or above --min-ani {args.min_ani}"
                   if hits else ""))
        log.info("local: %d of %d assemblies aligned; best ANI %.2f",
                 len(hits), len(references), hits[0].ani)
        return SourceResult(neighbours=[
            Neighbour(
                relative=models.Relative(
                    isolate=models.Isolate(pds_acc="", target_acc=hit.asm_acc,
                                           biosample_acc="",
                                           asm_acc=hit.asm_acc),
                    ani=hit.ani, af_ref=hit.af_ref, af_query=hit.af_query,
                    stage="local", ref_name=hit.ref_name, source=self.name),
                fasta=references[hit.asm_acc])
            for hit in kept])


# --------------------------------------------------------------------------
# Asking several at once
# --------------------------------------------------------------------------

def build(args: argparse.Namespace,
          session: requests.Session) -> list[Source]:
    """The sources named in --source, in the order they will be asked."""
    made: dict[str, type[Source]] = {
        "pd": PdSource, "atb": AtbSource, "local": LocalSource}
    return [made[name](args, session) for name in NAMES
            if name in args.source]


def merge(results: Sequence[SourceResult]) -> list[Neighbour]:
    """Every source's answer pooled into one ranking, best ANI first.

    Not cut to --top here. With more than one source the ANI deciding the
    order has still to be put on one scale by `rerank`, and cutting first
    would let the sketch-versus-alignment difference choose the survivors.

    A genome in two databases is one genome: PD and ATB both key on a
    BioSample, so a duplicate is caught and the first source asked keeps
    it. A local assembly is matched on its file name alone, so a local copy
    of a database genome is caught only when it is named after the
    accession; otherwise it is kept twice and appears twice in the tree.
    """
    seen: set[str] = set()
    pooled: list[Neighbour] = []
    duplicates = 0
    for result in results:
        for neighbour in result.neighbours:
            keys = {k for k in (neighbour.relative.biosample_acc,
                                neighbour.relative.asm_acc,
                                neighbour.name) if k}
            if keys & seen:
                duplicates += 1
                continue
            seen |= keys
            pooled.append(neighbour)
    if duplicates:
        log.info("sources: %d relative(s) found by more than one source, "
                 "kept once", duplicates)
    pooled.sort(key=_closest)
    return pooled


def _closest(neighbour: Neighbour) -> tuple[float, float, str]:
    """Ranking key: ANI, then how much of the query aligned, then the name.

    The accession only ever breaks an exact tie, but it breaks it the same
    way every run.
    """
    return (-neighbour.relative.ani, -neighbour.relative.af_query,
            neighbour.relative.asm_acc or neighbour.name)


def rerank(query: Path, neighbours: Sequence[Neighbour], workdir: Path,
           args: argparse.Namespace) -> list[Neighbour]:
    """Re-measure every candidate's ANI with skani, so one scale ranks them.

    ATB ranks by sketch ANI, PD and a local collection by alignment ANI.
    The two agree closely but not exactly, and ordering a mixture by
    whichever number its database reported would let the source decide the
    ranking. One skani call over candidates already on disk settles it. A
    candidate that will not align above --min-af is dropped: it was never
    comparable.
    """
    by_name = {n.name: n for n in neighbours}
    hits = _skani(query, {n.name: n.fasta for n in neighbours}, workdir, args)
    dropped = sorted(set(by_name) - {h.asm_acc for h in hits})
    if dropped:
        log.info("sources: %d candidate(s) did not align to the query above "
                 "--min-af and were dropped: %s", len(dropped),
                 ", ".join(dropped))
    ranked = [
        replace(by_name[h.asm_acc],
                relative=replace(by_name[h.asm_acc].relative, ani=h.ani,
                                 af_ref=h.af_ref, af_query=h.af_query))
        for h in hits if h.asm_acc in by_name and h.ani >= args.min_ani]
    ranked.sort(key=_closest)
    log.info("sources: %d relative(s) re-ranked on one skani scale", len(ranked))
    return ranked
