"""Writing the result tables and the human-readable report."""

from __future__ import annotations

import logging
import textwrap
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from inspector_clusteau import local, mge
from inspector_clusteau.analysis import (
    ElementVerdict,
    indistinguishable,
    jaccard,
    summarise_ast,
    verdicts,
)
from inspector_clusteau.models import QUERY, AmrElement, MgeContext, Relative
from inspector_clusteau.sources import Neighbour, PdContext
from inspector_clusteau.tsv import is_null, write_tsv

log = logging.getLogger(__name__)

#: Subdirectories for everything that is not a headline output.
AMR_DIR = "amr"
MGE_DIR = "mge"
CONTIG_DIR = "contigs"
PHYLO_DIR = "phylogeny"

#: Isolate metadata reported per relative in summary.tsv, spelled as in
#: PD's amr.metadata.tsv.
META_FIELDS = (
    "target_acc", "asm_acc", "biosample_acc", "bioproject_acc",
    "scientific_name", "strain", "serovar", "collection_date",
    "geo_loc_name", "host", "host_disease", "isolation_source",
    "epi_type", "source_type", "outbreak", "collected_by", "sra_center",
    "minsame", "mindiff",
    "asm_level", "asm_stats_length_bp", "asm_stats_n_contig",
    "asm_stats_contig_n50",
    "number_drugs_resistant", "number_drugs_intermediate",
    "number_drugs_susceptible", "number_drugs_tested",
    "number_amr_genes", "number_core_amr_genes",
    "AMR_genotypes", "AMR_genotypes_core", "stress_genotypes",
    "virulence_genotypes", "AST_phenotypes", "computed_types",
    "amrfinder_version", "refgene_db_version",
)

#: The metadata fields summarised in the report's context section.
SUMMARY_FIELDS = (
    "scientific_name", "serovar", "collection_date", "geo_loc_name",
    "host", "host_disease", "isolation_source", "epi_type",
    "source_type", "collected_by", "outbreak",
)


@dataclass
class Results:
    """One query set against its relatives.

    Assembled by the pipeline; the tables, the report, the figure and a
    batch's shared figures are all written from it.
    """

    query: Path
    #: What the genomes compared against are called, and which sources
    #: supplied them.
    group: str
    element_types: Sequence[str]
    #: The query's comparable elements, intrinsic ones already dropped.
    query_elements: Mapping[str, AmrElement]
    #: Per relative name, its comparable elements.
    relative_elements: Mapping[str, Mapping[str, str]]
    #: The relatives compared, closest first.
    neighbours: Sequence[Neighbour] = ()
    source: str = ""
    #: Where the results go.
    outdir: Path = Path()
    #: Per relative name, why its assembly cannot support an argument from
    #: absence; empty for one that can. `query_caveat` is the same for the
    #: query.
    fragmented: Mapping[str, str] = field(default_factory=dict)
    query_caveat: str = ""
    #: --show-all: report every finding as firm, and hide nothing.
    show_all: bool = False
    #: More than one source was asked, so ANI was re-measured for all.
    pooled: bool = False
    #: Clusters, AST and the group's core genes. Empty unless PD was asked.
    pd: PdContext = field(default_factory=PdContext)
    #: Mobile-element context. Empty unless --mge ran.
    mge: mge.Findings = field(default_factory=mge.Findings)
    #: PD's SNP bundle for the closest cluster, as placed in the results.
    tree: Path | None = None
    figure: Path | None = None

    @property
    def name(self) -> str:
        """The query's name: its file's, less the extensions."""
        return local.genome_name(self.query)

    @property
    def query_symbols(self) -> set[str]:
        return set(self.query_elements)

    @property
    def relatives(self) -> list[Relative]:
        return [n.relative for n in self.neighbours]

    @property
    def types_label(self) -> str:
        return "/".join(sorted(self.element_types))

    @property
    def caveats(self) -> dict[str, str]:
        """Per genome why it is fragmented, the query's under `QUERY`."""
        return {**self.fragmented, QUERY: self.query_caveat}

    @property
    def hedges(self) -> dict[str, str]:
        """The caveats the outputs act on: none at all under --show-all."""
        return {} if self.show_all else self.caveats


def _pct(value: float) -> str:
    return f"{value:.1f}"


# --------------------------------------------------------------------------
# Tables
# --------------------------------------------------------------------------

def _relative_rows(r: Results) -> list[dict[str, object]]:
    """One row of summary.tsv per relative."""
    rows = []
    for neighbour in r.neighbours:
        relative = neighbour.relative
        target = relative.target_acc
        present = set(r.relative_elements.get(target, {}))
        row: dict[str, object] = {
            "asm_acc": relative.asm_acc,
            "target_acc": target,
            "PDS_acc": relative.pds_acc,
            "stage": relative.stage,
            "source": relative.source,
            "ANI": f"{relative.ani:.4f}",
            "ANI_distance": f"{100.0 - relative.ani:.4f}",
            "AF_query": f"{relative.af_query:.2f}",
            "AF_ref": f"{relative.af_ref:.2f}",
            "n_amr_elements": len(present),
            "shared_with_query": len(r.query_symbols & present),
            "query_only": len(r.query_symbols - present),
            "relative_only": len(present - r.query_symbols),
            "jaccard": f"{jaccard(r.query_symbols, present):.3f}",
            "has_ast": int(target in r.pd.relative_ast),
        }
        for name in META_FIELDS:
            row.setdefault(name, neighbour.row.get(name, ""))
        rows.append(row)
    return rows


def _write_matrix(r: Results, verdict_list: Sequence[ElementVerdict]) -> None:
    """Element x genome presence/absence (0/1)."""
    presence = []
    for verdict in sorted(verdict_list, key=lambda v: v.symbol):
        element = r.query_elements.get(verdict.symbol)
        row: dict[str, object] = {
            "element_symbol": verdict.symbol,
            "in_query": int(verdict.in_query),
            "n_relatives_with": verdict.n_relatives_with,
            "type": element.type if element else "",
            "subtype": element.subtype if element else "",
            "class": element.drug_class if element else "",
            "subclass": element.subclass if element else "",
            "query_pct_identity": element.pct_identity if element else "",
            "query_pct_coverage": element.pct_coverage if element else "",
            "query_method": element.method if element else "",
        }
        for relative in r.relatives:
            elements = r.relative_elements.get(relative.target_acc, {})
            row[relative.asm_acc] = int(verdict.symbol in elements)
        presence.append(row)

    fields = ["element_symbol", "in_query", "n_relatives_with", "type",
              "subtype", "class", "subclass", "query_pct_identity",
              "query_pct_coverage", "query_method",
              *(x.asm_acc for x in r.relatives)]
    write_tsv(r.outdir / AMR_DIR / "amr_matrix.tsv", fields, presence)


def _write_ast(r: Results) -> None:
    """One AST table: measured phenotype per antibiotic, relatives first.

    Cluster columns give the same antibiotic across the relatives' whole
    clusters, usually a much larger sample, so a thin relative tally can be
    read in context.
    """
    relatives = {t.antibiotic: t for t in summarise_ast(r.pd.relative_ast)}
    clusters = {t.antibiotic: t for t in summarise_ast(r.pd.cluster_ast)}
    if not relatives and not clusters:
        return

    rows = []
    for drug in sorted(set(relatives) | set(clusters)):
        rel, clu = relatives.get(drug), clusters.get(drug)
        either = rel or clu
        rows.append({
            "antibiotic": drug,
            "relatives_tested": rel.tested if rel else 0,
            "relatives_R": rel.resistant if rel else 0,
            "relatives_I": rel.intermediate if rel else 0,
            "relatives_S": rel.susceptible if rel else 0,
            "relatives_pct_R": _pct(rel.pct_resistant) if rel else "",
            "clusters_tested": clu.tested if clu else 0,
            "clusters_R": clu.resistant if clu else 0,
            "clusters_I": clu.intermediate if clu else 0,
            "clusters_S": clu.susceptible if clu else 0,
            "clusters_pct_R": _pct(clu.pct_resistant) if clu else "",
            "other": either.other_str if either else "",
        })
    write_tsv(r.outdir / "ast_comparison.tsv",
              ("antibiotic", "relatives_tested", "relatives_R", "relatives_I",
               "relatives_S", "relatives_pct_R", "clusters_tested",
               "clusters_R", "clusters_I", "clusters_S", "clusters_pct_R",
               "other"),
              rows)


def write_tables(r: Results, rows: Sequence[Mapping[str, object]],
                 verdict_list: Sequence[ElementVerdict]) -> None:
    """Write every TSV, headline tables at the top level.

    `rows` is one summary row per relative, whose own keys are the
    table's columns.
    """
    outdir = r.outdir
    write_tsv(outdir / "summary.tsv",
              ("asm_acc", "target_acc", "PDS_acc", "stage", "source", "ANI",
               "ANI_distance", "AF_query", "AF_ref", "n_amr_elements",
               "shared_with_query", "query_only", "relative_only", "jaccard",
               "has_ast",
               *(f for f in META_FIELDS if f not in ("target_acc", "asm_acc"))),
              rows)
    # One AMR comparison, carrying the element's class annotation, so it
    # reads without the matrix beside it.
    write_tsv(outdir / "amr_comparison.tsv",
              ("element_symbol", "verdict", "confidence", "caveat",
               "in_query", "n_relatives_with", "n_relatives",
               "pct_relatives", "type", "subtype", "class", "subclass"),
              [{"element_symbol": v.symbol, "verdict": v.verdict,
                "confidence": ("firm" if v.confident or r.show_all
                               else "inconclusive"),
                "caveat": "" if v.confident else v.caveat,
                "in_query": int(v.in_query),
                "n_relatives_with": v.n_relatives_with,
                "n_relatives": v.n_relatives,
                "pct_relatives": _pct(v.pct_relatives),
                "type": e.type if (e := r.query_elements.get(v.symbol)) else "",
                "subtype": e.subtype if e else "",
                "class": e.drug_class if e else "",
                "subclass": e.subclass if e else ""} for v in verdict_list])
    _write_ast(r)
    _write_matrix(r, verdict_list)
    _write_mge(r)
    if r.pd.core:
        total = r.pd.group_isolates
        write_tsv(outdir / AMR_DIR / "core_elements.tsv",
                  ("element_symbol", "isolates_in_group", "group_isolates",
                   "pct_of_group"),
                  [{"element_symbol": symbol, "isolates_in_group": n,
                    "group_isolates": total,
                    "pct_of_group": _pct(100 * n / total if total else 0)}
                   for symbol, n in sorted(r.pd.core.items())])


# --------------------------------------------------------------------------
# Plain-text report
#
# Terse on purpose. The TSVs hold the data; this is for reading at a
# glance. No markup, one fact per line.
# --------------------------------------------------------------------------

def _top_values(values: Sequence[str], top: int = 3) -> str:
    """The commonest non-null values, as 'value (n)', comma separated."""
    counts = Counter(v for v in values if not is_null(v))
    if not counts:
        return ""
    # Commonest first; an equal count is settled by the value, so the
    # line does not depend on the order the relatives came back in.
    ranked = sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    parts = [f"{value} ({n})" for value, n in ranked[:top]]
    if len(counts) > top:
        parts.append(f"+{len(counts) - top} more")
    return ", ".join(parts)


def _field(label: str, value: str, out: list[str], indent: int = 10) -> None:
    if value:
        out.append(f"{label:<{indent}}{value}")


def _overview(r: Results, out: list[str]) -> None:
    c = r.pd.coverage
    screened = ""
    if c is not None:
        screened = (f"{c.clusters_screened}/{c.clusters_available} clusters "
                    f"({_pct(c.pct_clusters)}%), "
                    f"{c.isolates_in_screened_clusters}/"
                    f"{c.isolates_available} "
                    f"isolates ({_pct(c.pct_isolates)}%)")
        if c.clusters_screened >= c.clusters_available:
            screened += " - every cluster in the group"
    _field("query", str(r.query), out)
    _field("source", r.source, out)
    # PD names an organism group and a run; ATB searches everything at once.
    _field("group", f"{r.group} (PD run {r.pd.run})" if r.pd.run else r.group,
           out)
    _field("elements", r.types_label, out)
    _field("screened", screened, out)
    _field("expanded", ", ".join(r.pd.expanded_clusters), out)


def _relatives(r: Results, rows: Sequence[Mapping[str, object]],
               out: list[str]) -> None:
    out.append("")
    aligned = f" of {len(r.pd.ranked)} aligned" if r.pd.ranked else ""
    out.append(f"relatives ({len(rows)}{aligned})")
    if r.pooled:
        out.append("  ANI re-measured with skani for every candidate, so one "
                   "scale ranks the sources")
    # ATB ranks by sketch ANI and reports no alignment fraction, so the
    # column is shown only when something filled it in.
    has_af = any(float(str(row["AF_query"]) or 0) for row in rows)
    for rank, row in enumerate(rows, start=1):
        ast = " AST" if row["has_ast"] else ""
        af = f" AF {row['AF_query']}" if has_af else ""
        out.append(
            f"  {rank:>2} {row['asm_acc']:<17} {row['PDS_acc']:<18} "
            f"ANI {row['ANI']}{af}  "
            f"{row['n_amr_elements']} AMR, {row['shared_with_query']} shared, "
            f"J {row['jaccard']}{ast}")

    same = indistinguishable(r.relatives)
    if same:
        out.append(f"  note: {len(same)} indistinguishable by ANI; use "
                   f"--exclude if the query is itself in PD")


def _context(r: Results, rows: Sequence[Mapping[str, object]],
             out: list[str]) -> None:
    lines = [(name, _top_values([str(row.get(name, "")) for row in rows]))
             for name in SUMMARY_FIELDS]
    lines = [(name, value) for name, value in lines if value]
    if not lines:
        return
    out.append("")
    out.append("context")
    width = max(len(name) for name, _ in lines) + 2
    for name, value in lines:
        out.append(f"  {name:<{width}}{value}")


def _genes(r: Results, rows: Sequence[Mapping[str, object]],
           verdict_list: Sequence[ElementVerdict], out: list[str]) -> None:
    """Every element accounted for, by verdict, with the odd ones named."""
    mean_jaccard = (sum(float(str(row["jaccard"])) for row in rows) / len(rows)
                    if rows else 0.0)
    # A gain or loss rests on an absence, and an absence from a
    # fragmented assembly is not evidence. ElementVerdict.confident
    # already knows this, and the figure and the mobile-element section
    # both honour it; counting it here too keeps the headline line from
    # claiming more than the rest of the report will support.
    by_verdict: dict[str, list[str]] = {}
    unsure: dict[str, list[str]] = {}
    for v in verdict_list:
        target = by_verdict if v.confident else unsure
        target.setdefault(v.verdict, []).append(v.symbol)

    out.append("")
    n = len(r.query_symbols)
    out.append(f"amr  query carries {n} {r.types_label} "
               f"element{'' if n == 1 else 's'}, "
               f"mean Jaccard {mean_jaccard:.3f}")
    # Named only where the set is small enough to be worth reading; the full
    # breakdown is in amr_comparison.tsv either way.
    labels = (("shared_all", "in every relative"),
              ("shared_some", "in some relatives"),
              ("query_unique", "in no relative"),
              ("absent_from_query_universal_in_relatives",
               "in every relative, not the query"),
              ("relative_only", "in some relatives, not the query"))
    for verdict, label in labels:
        symbols = by_verdict.get(verdict, [])
        hedged = unsure.get(verdict, [])
        if not symbols and not hedged:
            continue
        line = f"  {label:<34}{len(symbols)}"
        if verdict != "shared_all" and symbols and len(symbols) <= 8:
            line += f": {', '.join(symbols)}"
        out.append(line)
        if hedged:
            named = (f": {', '.join(hedged)}" if len(hedged) <= 8 else "")
            out.append(f"  {'':<34}{len(hedged)} more inconclusive, the "
                       f"assemblies cannot settle it{named}")


def _phenotypes(r: Results, out: list[str]) -> None:
    """Measured AST for the relatives, summarised. No inference from genotype."""
    pd = r.pd
    if not pd.searched:
        # No source searched publishes phenotypes, so there is nothing to
        # report and nothing missing either.
        return
    tallies = summarise_ast(pd.relative_ast)
    out.append("")
    out.append(f"ast  relatives {len(pd.relative_ast)}/{len(r.neighbours)} "
               f"tested; matched clusters {len(pd.cluster_ast)}/"
               f"{len(pd.cluster_of)}; group {pd.ast_isolates}")

    if not tallies:
        out.append("  no relative has measured AST (PD AST is dense only for "
                   "NARMS groups: Salmonella, Campylobacter, E. coli)")
        if pd.cluster_ast:
            out.append(f"  {len(pd.cluster_ast)} isolates in the matched "
                       f"clusters do: see ast_comparison.tsv")
        return

    called = [t for t in tallies if t.resistant or t.intermediate]
    clean = [t.antibiotic for t in tallies
             if not t.resistant and not t.intermediate]
    for t in called:
        line = (f"  {t.antibiotic} {_pct(t.pct_resistant)}% R "
                f"({t.resistant}/{t.tested})")
        if t.intermediate:
            line += f", {t.intermediate} I"
        out.append(line)
    if clean:
        wrapped = textwrap.wrap(", ".join(clean), width=66)
        out.append(f"  susceptible in all tested: {wrapped[0]}")
        out += [f"    {line}" for line in wrapped[1:]]


def _write_mge(r: Results) -> None:
    """The MGE comparison at the top, the evidence behind it nested."""
    if not r.mge.genomes:
        return
    write_tsv(r.outdir / "mge_comparison.tsv",
              ("element_symbol", "query_context", "relative_contexts",
               "n_relatives_with_gene", "n_relatives_annotated", "verdict",
               "what_changed", "caveat"),
              [{"element_symbol": d.symbol, "query_context": d.query_context,
                "relative_contexts": d.relative_contexts,
                "n_relatives_with_gene": d.relatives_with_gene,
                "n_relatives_annotated": d.relatives_compared,
                "verdict": d.verdict, "what_changed": d.note,
                "caveat": d.caveat}
               for d in r.mge.diffs])

    nested = r.outdir / MGE_DIR
    write_tsv(nested / "amr_mge_context.tsv",
              ("genome", "element_symbol", "contig", "replicon", "mge_class",
               "recombinase_subfamily", "distance_bp"),
              [{"genome": c.genome, "element_symbol": c.symbol,
                "contig": c.contig, "replicon": c.replicon,
                "mge_class": c.mge_class, "recombinase_subfamily": c.subfamily,
                "distance_bp": c.distance if c.distance >= 0 else ""}
               for found in r.mge.contexts.values()
               for c in sorted(found.values(), key=lambda c: c.symbol)])
    write_tsv(nested / "recombinases.tsv",
              ("genome", "protein", "contig", "start", "stop", "subfamily",
               "mge_class", "mge_basis", "mge_types", "profile", "score"),
              [{"genome": g.accession, "protein": h.protein,
                "contig": h.contig, "start": h.start, "stop": h.stop,
                "subfamily": h.subfamily, "mge_class": h.mge_class,
                "mge_basis": h.basis,
                # Every type this subfamily could belong to, not just the
                # one the comparison keys on.
                "mge_types": "|".join(mge.rules_for(h.subfamily).types),
                "profile": h.model, "score": f"{h.score:.1f}"}
               for g in r.mge.genomes.values() for h in g.recombinases])
    write_tsv(nested / "replicons.tsv",
              ("genome", "contig", "length_bp", "kind", "basis"),
              [{"genome": g.accession, "contig": p.name, "length_bp": p.length,
                "kind": p.kind, "basis": p.basis}
               for g in r.mge.genomes.values()
               for p in g.replicons.values()
               if p.kind != "unplaced"])


def _recombinase_types(r: Results, out: list[str]) -> None:
    """Each subfamily found, its enzyme class, and how its type was decided.

    The type is not read off the subfamily. Where the enzyme settles it (a
    DDE transposase is an IS or a Tn, an intI defines an integron) it is
    stated. Otherwise it comes from phage structural genes or conjugation
    machinery near the recombinase, and where neither is in range it is
    left unresolved. This block says which of those happened.
    """
    found: Counter[str] = Counter()
    in_query: Counter[str] = Counter()
    basis: dict[str, Counter[str]] = {}
    for name, genome in r.mge.genomes.items():
        for hit in genome.recombinases:
            found[hit.subfamily] += 1
            basis.setdefault(hit.subfamily, Counter())[hit.mge_class] += 1
            if name == QUERY:
                in_query[hit.subfamily] += 1
    if not found:
        return

    out.append("")
    out.append("  recombinase subfamilies found, and the element types the "
               "evidence supports")
    width = max(len(s) for s in found)
    for subfamily, total in found.most_common():
        classes = basis.get(subfamily, Counter())
        shown = ", ".join(
            f"{kind} x{n}" if n > 1 else kind
            for kind, n in classes.most_common())
        enzyme = mge.rules_for(subfamily).enzyme
        here = f", {in_query[subfamily]} in the query" if in_query[subfamily] \
            else ""
        out.append(f"    {subfamily:<{width}}  {enzyme}"
                   f"  ({total} hit{'s' if total != 1 else ''}{here})")
        out.append(f"    {'':<{width}}  -> {shown}")
    if any(c == mge.UNRESOLVED for counts in basis.values() for c in counts):
        out.append(f"    \"{mge.UNRESOLVED}\" means the recombinase is real "
                   "but no phage structural gene")
        out.append("    or conjugation machinery sits within "
                   f"{mge.MARKER_WINDOW:,} bp of it, so the kind of")
        out.append("    element around it is not established here.")

    markers: Counter[str] = Counter()
    for genome in r.mge.genomes.values():
        for found_marker in genome.markers:
            markers[found_marker.kind] += 1
    if markers:
        parts = ", ".join(f"{n} {kind}" for kind, n in markers.most_common())
        out.append(f"    context markers found: {parts}")


def _potential_mges(r: Results, out: list[str]) -> None:
    """The query's AMR genes grouped by the element they sit on.

    A group is one recombinase and the AMR genes within its window: the
    smallest thing this evidence can call a potential MGE. For each,
    whether a relative is inferred to carry the same association, meaning
    the same genes by the same kind of recombinase on the same kind of
    replicon. Inference, not observation: no element boundary is resolved,
    so this says the pieces co-occur, not that they are one element.
    """
    query = r.mge.contexts.get(QUERY, {})
    query_genome = r.mge.genomes.get(QUERY)
    query_hits = {h.protein: h for h in query_genome.recombinases} \
        if query_genome else {}
    groups: dict[tuple[str, str], list[MgeContext]] = {}
    for context in query.values():
        if not context.recombinase:
            continue
        groups.setdefault((context.contig, context.recombinase),
                          []).append(context)
    if not groups:
        out.append("")
        out.append("  no query AMR gene sits within the window of a "
                   "recombinase, so no potential MGE is proposed")
        return

    relatives = [name for name in r.mge.contexts if name != QUERY]
    out.append("")
    out.append(f"  potential MGEs in the query ({len(groups)}), and whether "
               f"the {len(relatives)} annotated")
    out.append("  relatives are inferred to carry the same association")

    for (contig, protein), found in sorted(
            groups.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        genes = sorted(c.symbol for c in found)
        first = found[0]
        # The type the evidence supports, with how it was reached. Where
        # the context is silent this reads "Unresolved", which is the
        # point: the element is real and its kind is not established.
        hit = query_hits.get(protein)
        shown = first.mge_class
        if hit is not None and hit.basis:
            shown = f"{hit.mge_class}  ({hit.basis})"
        out.append("")
        out.append(f"    {first.replicon} {contig}, {first.subfamily} "
                   f"recombinase {protein}")
        out.append(f"      type        {shown}")
        out.append(f"      AMR genes   {', '.join(genes)}")

        same, partial, absent, unsure = [], [], [], []
        for name in relatives:
            theirs = r.mge.contexts.get(name, {})
            with_same = [g for g in genes
                         if g in theirs
                         and theirs[g].recombinase
                         and mge.association(theirs[g])
                         == mge.association(first)]
            if len(with_same) == len(genes):
                same.append(name)          # a presence; always trustworthy
            elif r.hedges.get(name):
                # Its contigs are too short to place a gene on a replicon
                # or to show what flanks it, so a missing association here
                # is as likely to be a gap in the assembly as a real
                # difference.
                unsure.append(name)
            elif with_same:
                partial.append((name, with_same))
            else:
                absent.append(name)
        settled = len(relatives) - len(unsure)
        out.append(f"      relatives   {len(same)}/{settled} with the same "
                   f"association"
                   + (f", {len(unsure)} too fragmented to tell"
                      if unsure else ""))
        if same:
            out.append(f"        same      {', '.join(sorted(same))}")
        for name, with_same in sorted(partial):
            out.append(f"        partial   {name}: "
                       f"{', '.join(sorted(with_same))} only")
        if absent:
            out.append(f"        neither   {', '.join(sorted(absent))}")
        if unsure:
            out.append(f"        cannot tell {', '.join(sorted(unsure))}")


def _mobile(r: Results, out: list[str]) -> None:
    """What sits beside the query's AMR genes, and whether that is unusual."""
    if not r.mge.genomes:
        return
    annotated = len(r.mge.contexts) - 1   # the query is in there too
    hits = sum(len(g.recombinases) for g in r.mge.genomes.values())
    out.append("")
    # How near a recombinase has to be depends on what it is, so the
    # distances are spelled out rather than summarised as one number.
    reach = ("window by element type: "
             f"{mge.SUBFAMILIES['dde_tnp'].window // 1000} kb IS/Tn, "
             f"{mge.SUBFAMILIES['intI'].window // 1000} kb integron "
             f"and conjugative, {mge.DEFAULT_WINDOW // 1000} kb else")
    out.append(f"mobile-element context ({reach})")
    out.append(f"  {hits} recombinase hits across the query and {annotated} "
               f"relatives")

    _recombinase_types(r, out)
    _potential_mges(r, out)

    changed = [d for d in r.mge.diffs if d.verdict == "different"]
    only = [d for d in r.mge.diffs if d.verdict == "query only"]
    unsure = [d for d in r.mge.diffs if d.verdict == "inconclusive"]
    if changed:
        out.append("")
        out.append("  AMR genes whose context differs from the relatives'")
        for d in changed:
            out.append(f"    {d.symbol:<22} query {d.query_context}")
            out.append(f"    {'':<22} relatives {d.relative_contexts}")
            if d.note:
                out.append(f"    {'':<22} -> {d.note}")
    else:
        out.append("  no query AMR gene sits in a different context from "
                   "its relatives")
    if only:
        out.append("")
        out.append("  carried by the query alone, so nothing to compare: "
                   + ", ".join(d.symbol for d in only))
    if unsure:
        out.append("")
        out.append("  inconclusive: the assemblies cannot settle these "
                   "(--show-all to report them anyway)")
        for d in unsure:
            out.append(f"    {d.symbol:<22} {d.query_context} vs "
                       f"{d.relative_contexts}")
            out.append(f"    {'':<22} {d.caveat}")
    out.append("")
    # proMGE's own set has no tyrosine recombinase and no DDE
    # transposase; the Pfam and IntegronFinder profiles cover both, but
    # the search is still a profile search, not an element caller.
    out.append("  A recombinase profile hit is evidence of an element, not")
    out.append("  a boundary: nothing here says where the element starts or")
    out.append("  ends, so a gene with no hit nearby may still be mobile.")
    out.append("  Plasmid calls marked plasmid-like are a heuristic on")
    out.append("  draft assemblies, not a replicon typing.")


def _core(r: Results, out: list[str]) -> None:
    """Say what was left out, so it is hidden rather than lost."""
    core, total = r.pd.core, r.pd.group_isolates
    if not core:
        return
    out.append("")
    out.append(f"intrinsic elements hidden ({len(core)})")
    out.append(f"  carried by >={r.pd.core_threshold:.0%} of the "
               f"{total:,} isolates in this organism group, so "
               f"they say")
    out.append("  nothing about this isolate. --show-all keeps them; "
               "they are listed in")
    out.append(f"  {AMR_DIR}/core_elements.tsv and remain in the raw "
               "AMRFinderPlus output.")
    for symbol, n in sorted(core.items()):
        share = n / total if total else 0
        out.append(f"    {symbol:<22} {n:>9,} isolates  {share:.1%}")


def _confidence(r: Results, out: list[str]) -> None:
    """What the assemblies themselves will not support."""
    poor = sorted(acc for acc, why in r.fragmented.items() if why)
    if not (poor or r.query_caveat):
        return
    out.append("")
    out.append("assembly quality")
    if r.query_caveat:
        out.append(f"  the query is fragmented: {r.query_caveat}")
    if poor:
        out.append(f"  {len(poor)} of {len(r.fragmented)} relatives are too "
                   f"fragmented to argue from absence:")
        for acc in poor[:6]:
            out.append(f"    {acc:<18} {r.fragmented[acc]}")
        if len(poor) > 6:
            out.append(f"    and {len(poor) - 6} more")
    out.append("  a gene absent from a fragmented assembly may be missing "
               "from the")
    out.append("  assembly rather than the genome, so gains, losses and "
               "context changes")
    if r.show_all:
        out.append("  that rest on it are reported as firm anyway "
                   "(--show-all).")
    else:
        out.append("  that rest on one are marked inconclusive. "
                   "--show-all reports them.")


def _files(r: Results, out: list[str]) -> None:
    top = ["report.txt", "summary.tsv", "amr_comparison.tsv"]
    if r.pd.relative_ast or r.pd.cluster_ast:
        top.append("ast_comparison.tsv")
    if r.mge.genomes:
        top.append("mge_comparison.tsv")
    if r.figure:
        top.append("phylogeny.png")
        if (r.outdir / "phylogeny_changes.png").exists():
            top.append("phylogeny_changes.png")

    nested = [f"{AMR_DIR}/amr_matrix.tsv", f"{AMR_DIR}/query_amrfinder.tsv"]
    if r.pd.core:
        nested.append(f"{AMR_DIR}/core_elements.tsv")
    if r.mge.genomes:
        nested += [f"{MGE_DIR}/amr_mge_context.tsv",
                   f"{MGE_DIR}/recombinases.tsv", f"{MGE_DIR}/replicons.tsv"]
        nested += [f"{CONTIG_DIR}/{name}" for name in
                   ("gained_amr.fna", "new_recombinase.fna")
                   if (r.outdir / CONTIG_DIR / name).exists()]
    if r.figure:
        nested += [f"{PHYLO_DIR}/phylogeny.svg", f"{PHYLO_DIR}/phylogeny.nwk"]
        if (r.outdir / PHYLO_DIR / "phylogeny_changes.svg").exists():
            nested.append(f"{PHYLO_DIR}/phylogeny_changes.svg")
    if r.tree:
        nested.append(f"{PHYLO_DIR}/{r.tree.name}")

    out.append("")
    out.append("files")
    out += [f"  {name}" for name in textwrap.wrap(" ".join(top), width=74)]
    out += [f"  {name}" for name in textwrap.wrap(" ".join(nested), width=74)]


def write(r: Results) -> str:
    """Write the tables and report.txt, and return the report's text."""
    outdir = r.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    verdict_list = verdicts(r.query_symbols, r.relative_elements,
                            r.fragmented, r.query_caveat)
    rows = _relative_rows(r)
    write_tables(r, rows, verdict_list)

    out: list[str] = []
    _overview(r, out)
    _relatives(r, rows, out)
    _context(r, rows, out)
    _genes(r, rows, verdict_list, out)
    _phenotypes(r, out)
    _mobile(r, out)
    _core(r, out)
    _confidence(r, out)
    _files(r, out)

    text = "\n".join(out) + "\n"
    (outdir / "report.txt").write_text(text)
    log.info("output: wrote report.txt and %d table(s) to %s",
             len(list(outdir.glob("*.tsv"))), outdir)
    return text
