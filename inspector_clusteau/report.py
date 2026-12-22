"""Writing the result tables and the human-readable report."""

from __future__ import annotations

import logging
import textwrap
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from inspector_clusteau.analysis import (
    ElementVerdict,
    indistinguishable,
    jaccard,
    summarise_ast,
    verdicts,
)
from inspector_clusteau.constants import META_FIELDS, SUMMARY_FIELDS
from inspector_clusteau.models import AmrElement, Coverage, PhenotypeCount, Relative
from inspector_clusteau.tsv import is_null, write_tsv

log = logging.getLogger(__name__)

AST_FIELDS = ("antibiotic", "n_tested", "n_resistant", "n_intermediate",
              "n_susceptible", "pct_resistant", "other")


@dataclass
class Results:
    """Everything the report needs, assembled by the pipeline."""

    query: Path
    group: str
    run: str
    coverage: Coverage
    relatives: Sequence[Relative]
    ranked: Sequence[Relative]
    expanded_clusters: Sequence[str]
    metadata: Mapping[str, Mapping[str, str]]
    query_elements: Mapping[str, AmrElement]
    relative_elements: Mapping[str, Mapping[str, str]]
    element_types: Sequence[str]
    relative_ast: Mapping[str, Mapping[str, str]] = field(default_factory=dict)
    cluster_ast: Mapping[str, Mapping[str, str]] = field(default_factory=dict)
    cluster_of: Mapping[str, str] = field(default_factory=dict)
    cluster_isolates: int = 0
    ast_isolates: int = 0
    tree: Path | None = None
    figure: Path | None = None

    @property
    def query_symbols(self) -> set[str]:
        return set(self.query_elements)

    @property
    def types_label(self) -> str:
        return "/".join(sorted(self.element_types))


def _pct(value: float) -> str:
    return f"{value:.1f}"


# --------------------------------------------------------------------------
# Tables
# --------------------------------------------------------------------------

def _relative_rows(r: Results) -> list[dict[str, object]]:
    rows = []
    for relative in r.relatives:
        target = relative.target_acc
        present = set(r.relative_elements.get(target, {}))
        row: dict[str, object] = {
            "asm_acc": relative.asm_acc,
            "target_acc": target,
            "PDS_acc": relative.pds_acc,
            "stage": relative.stage,
            "ANI": f"{relative.ani:.4f}",
            "AF_query": f"{relative.af_query:.2f}",
            "AF_ref": f"{relative.af_ref:.2f}",
            "n_amr_elements": len(present),
            "shared_with_query": len(r.query_symbols & present),
            "query_only": len(r.query_symbols - present),
            "relative_only": len(present - r.query_symbols),
            "jaccard": f"{jaccard(r.query_symbols, present):.3f}",
            "has_ast": int(target in r.relative_ast),
        }
        metadata = r.metadata.get(target, {})
        for name in META_FIELDS:
            row.setdefault(name, metadata.get(name, ""))
        rows.append(row)
    return rows


_RELATIVE_CORE = ("asm_acc", "target_acc", "PDS_acc", "stage", "ANI",
                  "AF_query", "AF_ref", "n_amr_elements", "shared_with_query",
                  "query_only", "relative_only", "jaccard", "has_ast")
_MATRIX_CORE = ("element_symbol", "in_query", "n_relatives_with", "type",
                "subtype", "class", "subclass", "query_pct_identity",
                "query_pct_coverage", "query_method")


def _write_matrices(r: Results, verdict_list: Sequence[ElementVerdict],
                    outdir: Path) -> None:
    """Presence/absence (0/1) plus a parallel matrix of PD call qualifiers."""
    presence, qualifiers = [], []
    for verdict in sorted(verdict_list, key=lambda v: v.symbol):
        element = r.query_elements.get(verdict.symbol)
        shared: dict[str, object] = {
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
        row, qrow = dict(shared), dict(shared)
        for relative in r.relatives:
            elements = r.relative_elements.get(relative.target_acc, {})
            found = verdict.symbol in elements
            row[relative.asm_acc] = int(found)
            qrow[relative.asm_acc] = elements.get(verdict.symbol, "") if found else "-"
        presence.append(row)
        qualifiers.append(qrow)

    fields = list(_MATRIX_CORE) + [x.asm_acc for x in r.relatives]
    write_tsv(outdir / "amr_matrix.tsv", fields, presence)
    write_tsv(outdir / "amr_matrix_qualifiers.tsv", fields, qualifiers)


def _ast_rows(tallies: Sequence[PhenotypeCount]) -> list[dict[str, object]]:
    return [{
        "antibiotic": t.antibiotic,
        "n_tested": t.tested,
        "n_resistant": t.resistant,
        "n_intermediate": t.intermediate,
        "n_susceptible": t.susceptible,
        "pct_resistant": _pct(t.pct_resistant),
        "other": t.other_str,
    } for t in tallies]


def _write_ast(r: Results, outdir: Path) -> None:
    for name, ast in (("ast_summary_relatives.tsv", r.relative_ast),
                      ("ast_summary_clusters.tsv", r.cluster_ast)):
        tallies = summarise_ast(ast)
        if tallies:
            write_tsv(outdir / name, AST_FIELDS, _ast_rows(tallies))

    rows = []
    for target, phenotypes in sorted({**r.cluster_ast, **r.relative_ast}.items()):
        cluster = r.cluster_of.get(target, "")
        for drug, phenotype in sorted(phenotypes.items()):
            rows.append({
                "target_acc": target,
                "asm_acc": r.metadata.get(target, {}).get("asm_acc", ""),
                "is_relative": int(target in r.relative_ast),
                "PDS_acc": cluster,
                "antibiotic": drug,
                "phenotype": phenotype,
            })
    if rows:
        write_tsv(outdir / "ast_by_isolate.tsv",
                  ("target_acc", "asm_acc", "is_relative", "PDS_acc",
                   "antibiotic", "phenotype"), rows)



def write_tables(r: Results, outdir: Path,
                 verdict_list: Sequence[ElementVerdict]) -> None:
    """Write every TSV."""
    write_tsv(outdir / "relatives.tsv",
              list(_RELATIVE_CORE) + [f for f in META_FIELDS
                                      if f not in ("target_acc", "asm_acc")],
              _relative_rows(r))
    write_tsv(outdir / "ani_ranking_all.tsv",
              ("asm_acc", "target_acc", "PDS_acc", "stage", "ANI",
               "AF_query", "AF_ref", "ref_name"),
              [{"asm_acc": x.asm_acc, "target_acc": x.target_acc,
                "PDS_acc": x.pds_acc, "stage": x.stage,
                "ANI": f"{x.ani:.4f}", "AF_query": f"{x.af_query:.2f}",
                "AF_ref": f"{x.af_ref:.2f}", "ref_name": x.ref_name}
               for x in r.ranked])
    _write_matrices(r, verdict_list, outdir)
    write_tsv(outdir / "amr_comparison.tsv",
              ("element_symbol", "verdict", "in_query", "n_relatives_with",
               "n_relatives", "pct_relatives"),
              [{"element_symbol": v.symbol, "verdict": v.verdict,
                "in_query": int(v.in_query),
                "n_relatives_with": v.n_relatives_with,
                "n_relatives": v.n_relatives,
                "pct_relatives": _pct(v.pct_relatives)} for v in verdict_list])
    _write_ast(r, outdir)


# --------------------------------------------------------------------------
# Plain-text report
#
# Deliberately terse: the TSVs hold the full data, so this is a summary to
# read at a glance, not a document. No markup, one fact per line.
# --------------------------------------------------------------------------

def _top_values(values: Sequence[str], top: int = 3) -> str:
    """The commonest non-null values, as 'value (n)', comma separated."""
    counts = Counter(v for v in values if not is_null(v))
    if not counts:
        return ""
    parts = [f"{value} ({n})" for value, n in counts.most_common(top)]
    if len(counts) > top:
        parts.append(f"+{len(counts) - top} more")
    return ", ".join(parts)


def _field(label: str, value: str, out: list[str], indent: int = 10) -> None:
    if value:
        out.append(f"{label:<{indent}}{value}")


def _overview(r: Results, out: list[str]) -> None:
    c = r.coverage
    screened = (f"{c.clusters_screened}/{c.clusters_available} clusters "
                f"({_pct(c.pct_clusters)}%), "
                f"{c.isolates_in_screened_clusters}/{c.isolates_available} "
                f"isolates ({_pct(c.pct_isolates)}%)")
    if c.clusters_screened >= c.clusters_available:
        screened += " - every cluster in the group"
    _field("query", str(r.query), out)
    _field("group", f"{r.group} (PD run {r.run})", out)
    _field("elements", r.types_label, out)
    _field("screened", screened, out)
    _field("expanded", ", ".join(r.expanded_clusters), out)


def _relatives(r: Results, rows: Sequence[Mapping[str, object]],
               out: list[str]) -> None:
    out.append("")
    out.append(f"relatives ({len(rows)} of {len(r.ranked)} aligned)")
    for rank, row in enumerate(rows, start=1):
        ast = " AST" if row["has_ast"] else ""
        out.append(
            f"  {rank:>2} {row['asm_acc']:<17} {row['PDS_acc']:<18} "
            f"ANI {row['ANI']} AF {row['AF_query']}  "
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
    by_verdict: dict[str, list[str]] = {}
    for v in verdict_list:
        by_verdict.setdefault(v.verdict, []).append(v.symbol)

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
        if not symbols:
            continue
        line = f"  {label:<34}{len(symbols)}"
        if verdict != "shared_all" and len(symbols) <= 8:
            line += f": {', '.join(symbols)}"
        out.append(line)


def _phenotypes(r: Results, out: list[str]) -> None:
    """Measured AST for the relatives, summarised. No inference from genotype."""
    tallies = summarise_ast(r.relative_ast)
    out.append("")
    out.append(f"ast  relatives {len(r.relative_ast)}/{len(r.relatives)} "
               f"tested; matched clusters {len(r.cluster_ast)}/"
               f"{r.cluster_isolates}; group {r.ast_isolates}")

    if not tallies:
        out.append("  no relative has measured AST (PD AST is dense only for "
                   "NARMS groups: Salmonella, Campylobacter, E. coli)")
        if r.cluster_ast:
            out.append(f"  {len(r.cluster_ast)} isolates in the matched "
                       f"clusters do: see ast_summary_clusters.tsv")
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


def _files(r: Results, out: list[str]) -> None:
    names = ["relatives.tsv", "ani_ranking_all.tsv", "amr_matrix.tsv",
             "amr_matrix_qualifiers.tsv", "amr_comparison.tsv",
             "query_amrfinder.tsv"]
    if r.relative_ast:
        names.append("ast_summary_relatives.tsv")
    if r.cluster_ast:
        names += ["ast_summary_clusters.tsv", "ast_by_isolate.tsv"]
    if r.figure:
        names += ["phylogeny.svg", "phylogeny.png", "phylogeny.nwk"]
    if r.tree:
        names.append(r.tree.name)
    out.append("")
    out.append(f"files  {len(names)} written to the output directory")
    out += [f"  {name}" for name in textwrap.wrap(" ".join(names), width=76)]


def write(r: Results, outdir: Path) -> str:
    """Write every output file and return the plain-text report."""
    outdir.mkdir(parents=True, exist_ok=True)
    verdict_list = verdicts(r.query_symbols, r.relative_elements,
                            len(r.relatives))
    write_tables(r, outdir, verdict_list)
    rows = _relative_rows(r)

    out: list[str] = []
    _overview(r, out)
    _relatives(r, rows, out)
    _context(r, rows, out)
    _genes(r, rows, verdict_list, out)
    _phenotypes(r, out)
    _files(r, out)

    text = "\n".join(out) + "\n"
    (outdir / "report.txt").write_text(text)
    log.info("wrote %s", outdir / "report.txt")
    return text
