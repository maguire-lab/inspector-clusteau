"""The phylogeny figure: pruned SNP tree, grafted query, resistome grid.

Bio.Phylo lays the tree out and matplotlib draws it. What is here is the
arrangement: a tree panel beside a presence/absence panel on one y axis.
"""

from __future__ import annotations

import logging
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")  # chosen before pyplot: no display on a compute node

from Bio import Phylo
from Bio.Phylo.BaseTree import Tree
from matplotlib import pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

from inspector_clusteau.tsv import clean

log = logging.getLogger(__name__)

QUERY_LABEL = "QUERY"

#: seaborn's "colorblind" palette, hard-coded rather than taking the
#: dependency: seaborn itself stores these as literals, so there is nothing
#: to compute. Derived from Okabe & Ito's colour-universal design set, which
#: stays distinguishable under deuteranopia, protanopia and tritanopia.
_CB_BLUE = "#0173B2"
_CB_VERMILLION = "#D55E00"
_CB_PURPLE = "#CC78BC"

BACKGROUND = "white"

#: Fonts in preference order. Helvetica and Arial cover macOS and Windows,
#: Nimbus Sans and Liberation Sans are the metric-compatible free
#: equivalents on Linux. DejaVu is matplotlib's default and is last, as the
#: fallback that is always there.
_SANS = ("Helvetica", "Arial", "Nimbus Sans", "Liberation Sans",
         "Helvetica Neue", "DejaVu Sans")
_MONO = ("Source Code Pro", "IBM Plex Mono", "Menlo", "Consolas",
         "Liberation Mono", "DejaVu Sans Mono")

#: Applied only while the figure is drawn, so importing this module does not
#: reconfigure matplotlib for the rest of the process.
_STYLE: Any = {
    "font.family": "sans-serif",
    "font.sans-serif": list(_SANS),
    "font.monospace": list(_MONO),
    "axes.facecolor": BACKGROUND,
    "figure.facecolor": BACKGROUND,
    "savefig.facecolor": BACKGROUND,
    "axes.edgecolor": "#444444",
    "text.color": "#111111",
    "axes.labelcolor": "#111111",
    "xtick.color": "#444444",
    "ytick.color": "#444444",
}

_QUERY = _CB_VERMILLION   # the query itself
_SHARED = _CB_BLUE        # relative carries it, so does the query
_GAINED = _CB_PURPLE      # relative carries it, the query does not
#: Grey, not a palette hue: an empty cell is background.
_ABSENT = "#EAEAEA"

#: Mobile-element overlay: one dot in the middle of the cell. White, since
#: it only ever lands on a cell already coloured by a palette hue.
_DOT = "white"
_DOT_SIZE = 11

#: Genes sharing a contig are joined by a bar under the row. Drawn in the
#: cell's own colours it would vanish, so it sits just below the cells.
_LINK = "#555555"
_LINK_WIDTH = 1.6

#: An absence in a fragmented assembly is hatched, not tinted: the hues
#: are for findings, and this is the absence of one. Hatching also survives
#: colour blindness and greyscale printing.
_UNSURE_HATCH = "/////"
_UNSURE_EDGE = "#AAAAAA"

# Cell states, in the order the colormap indexes them.
_ABSENT_I, _SHARED_I, _GAINED_I, _QUERY_I = range(4)
_CMAP = ListedColormap([_ABSENT, _SHARED, _GAINED, _QUERY])


@dataclass
class TipAnnotation:
    """What the grid shows for one genome."""

    label: str
    elements: set[str]
    is_query: bool = False
    #: Isolate context (year, place, epi type, disease), drawn beneath the
    #: label. Empty for the query, which has no PD metadata.
    detail: str = ""

    @property
    def text(self) -> str:
        return f"{self.label}\n{self.detail}" if self.detail else self.label


#: Candidates for the one context field shown beside year and location.
#: PD populates these unevenly by organism group, so a figure picks
#: whichever is filled in for most of the isolates actually plotted rather
#: than showing three mostly-empty columns. Ties prefer the earlier field.
TIP_CONTEXT = ("epi_type", "isolation_source", "host_disease")

#: Keeps one long free-text field from stretching the whole figure.
TIP_FIELD_CHARS = 26


def best_context(rows: Sequence[Mapping[str, str]]) -> str | None:
    """The most complete of the context fields across these isolates."""
    filled = {name: sum(1 for row in rows if clean(row.get(name)))
              for name in TIP_CONTEXT}
    best = max(TIP_CONTEXT,
               key=lambda name: (filled[name], -TIP_CONTEXT.index(name)))
    return best if filled[best] else None


def tip_detail(row: Mapping[str, str], context: str | None) -> str:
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
        if len(value) > TIP_FIELD_CHARS:
            value = value[:TIP_FIELD_CHARS - 1] + "\u2026"
        parts.append(value)
    return " \u00b7 ".join(parts)


def _unsure(symbol: str, ann: TipAnnotation, caveat: str) -> bool:
    """Whether this cell's emptiness is an absence or just a gap.

    Presence is trustworthy however poor the assembly, so only an empty
    cell in a fragmented genome is in doubt.
    """
    return bool(caveat) and symbol not in ann.elements


def _cell_state(symbol: str, ann: TipAnnotation,
                query_elements: set[str]) -> int:
    if symbol not in ann.elements:
        return _ABSENT_I
    if ann.is_query:
        return _QUERY_I
    return _SHARED_I if symbol in query_elements else _GAINED_I


def render(tree: Tree, annotations: Mapping[str, TipAnnotation],
           columns: Sequence[str], verdicts: Mapping[str, str],
           path: Path, *, title: str, png: Path | None = None,
           scale_unit: str = "SNPs",
           mobile: Mapping[str, set[str]] | None = None,
           contigs: Mapping[str, Mapping[str, Sequence[str]]] | None = None,
           fragmented: Mapping[str, str] | None = None,
           inconclusive: set[str] | None = None,
           ) -> Path:
    """Write the figure. `columns` is the element order, left to right.

    `mobile` maps a tip name to the elements within a recombinase's window
    in that genome; those cells get a dot. A tip missing from it was not
    annotated, which the figure says outright instead of leaving it to look
    like an absence.

    `contigs` maps a tip to those of its contigs carrying more than one of
    these genes, each listing them; those genes are joined by a bar.

    `fragmented` maps a tip to why its assembly cannot be argued from. Its
    genes are still shown and only its empty cells are hatched, since they
    may be gaps. `inconclusive` names the elements whose gain or loss
    therefore cannot be claimed; their labels stay neutral.
    """
    with plt.rc_context(_STYLE):
        return _render(tree, annotations, columns, verdicts, path,
                       title=title, png=png, scale_unit=scale_unit,
                       fragmented=fragmented,
                       inconclusive=inconclusive or set(),
                       mobile=mobile,
                       contigs=contigs)


def _mobile_legend(mobile: Mapping[str, set[str]] | None,
                   unannotated: Sequence[str]) -> list[Patch | Line2D]:
    """Legend entries for the mobile-element overlay, if there is one."""
    if not mobile:
        return []
    # No distance quoted: how near counts depends on the element type, so
    # one number would misdescribe most of the dots. See the report.
    entries: list[Patch | Line2D] = [
        Line2D([0], [0], marker="o", color="none",
               markerfacecolor="#555555", markersize=4,
               label="recombinase nearby"),
        Line2D([0], [0], color=_LINK, linewidth=_LINK_WIDTH,
               label="same contig")]
    if unannotated:
        entries.append(Patch(facecolor="none", edgecolor="none",
                             label="*  not annotated for MGEs"))
    return entries


def _render(tree: Tree, annotations: Mapping[str, TipAnnotation],
            columns: Sequence[str], verdicts: Mapping[str, str],
            path: Path, *, title: str, png: Path | None,
            scale_unit: str, mobile: Mapping[str, set[str]] | None,
            contigs: Mapping[str, Mapping[str, Sequence[str]]] | None,
            fragmented: Mapping[str, str] | None = None,
            inconclusive: set[str] | None = None) -> Path:
    order = [t.name for t in tree.get_terminals()]
    n_rows, n_cols = len(order), len(columns)
    # Every query's genes together: a batch figure carries more than one,
    # and a relative's gene is "shared" if any of them has it.
    query_elements = set().union(
        *(a.elements for a in annotations.values() if a.is_query), set())

    label_chars = max((len(line) for a in annotations.values()
                       for line in a.text.split("\n")), default=10)
    header_chars = max((len(c) for c in columns), default=4)
    # A second line of metadata per tip needs taller rows to stay legible.
    row_in = 0.36 if any(a.detail for a in annotations.values()) else 0.24

    # Panels sized in inches, then converted to figure fractions: tree,
    # tip labels (drawn on the tree's right edge), grid, legend.
    tree_in, grid_in = 2.6, max(n_cols * 0.19, 0.6)
    label_in, legend_in = label_chars * 0.062, 1.75
    head_in, foot_in = 0.54 + header_chars * 0.062, 0.62
    fig_w = 0.25 + tree_in + label_in + grid_in + legend_in
    fig_h = head_in + n_rows * row_in + foot_in
    fig = plt.figure(figsize=(fig_w, fig_h), facecolor=BACKGROUND)
    gs = fig.add_gridspec(
        1, 2, width_ratios=[tree_in, grid_in],
        wspace=label_in / ((tree_in + grid_in) / 2),
        left=0.25 / fig_w, right=(0.25 + tree_in + label_in + grid_in) / fig_w,
        top=1 - head_in / fig_h, bottom=foot_in / fig_h)
    ax_tree = fig.add_subplot(gs[0, 0])
    ax_grid = fig.add_subplot(gs[0, 1])
    for axes in (ax_tree, ax_grid):
        axes.set_facecolor(BACKGROUND)

    # Bio.Phylo does the layout; labels go in the grid panel instead, so the
    # tree panel draws no text of its own.
    Phylo.draw(tree, axes=ax_tree, do_show=False,
               show_confidence=False, label_func=lambda c: "")
    ax_tree.set_ylabel("")
    ax_tree.set_xlabel(scale_unit, fontsize=8)
    ax_tree.tick_params(axis="x", labelsize=7)
    for side in ("top", "right", "left"):
        ax_tree.spines[side].set_visible(False)

    # Tip labels sit once, between the tree and the grid. The panels are not
    # sharey: a shared axis would draw this set of labels on both.
    ax_tree.set_ylim(n_rows + 0.5, 0.5)
    ax_grid.set_ylim(n_rows + 0.5, 0.5)
    ax_tree.set_yticks([])

    # Mark each query's branch: it was placed by ANI, not inferred.
    depths = tree.depths()
    for row, name in enumerate(order):
        if not annotations[name].is_query:
            continue
        tip = next(t for t in tree.get_terminals() if t.name == name)
        ax_tree.plot([depths[tip]], [row + 1], marker="o", markersize=5,
                     color=_QUERY, zorder=5)

    matrix = [[_cell_state(symbol, annotations[name], query_elements)
               for symbol in columns] for name in order]
    ax_grid.imshow(matrix, cmap=_CMAP, vmin=0, vmax=3, aspect="auto",
                   extent=(-0.5, n_cols - 0.5, n_rows + 0.5, 0.5),
                   interpolation="nearest")

    # Hatch the absences that a fragmented assembly cannot vouch for.
    unsure = fragmented or {}
    for row, name in enumerate(order, start=1):
        caveat = unsure.get(name, "")
        if not caveat:
            continue
        for col, symbol in enumerate(columns):
            if _unsure(symbol, annotations[name], caveat):
                ax_grid.add_patch(Rectangle(
                    (col - 0.5, row - 0.5), 1, 1, facecolor="none",
                    edgecolor=_UNSURE_EDGE, hatch=_UNSURE_HATCH,
                    linewidth=0.0, zorder=3))
    ax_grid.set_xticks(range(n_cols))
    ax_grid.set_xticklabels(columns, rotation=90, fontsize=7,
                            family="monospace")
    for label, symbol in zip(ax_grid.get_xticklabels(), columns, strict=True):
        if symbol in (inconclusive or set()):
            # Neither a gain nor a loss can be claimed for this element, so
            # its name stays neutral rather than advertising one.
            continue
        verdict = verdicts.get(symbol, "")
        if verdict == "query_unique":
            label.set_color(_QUERY)
        elif verdict in ("relative_only",
                         "absent_from_query_universal_in_relatives"):
            label.set_color(_GAINED)
    ax_grid.xaxis.set_ticks_position("top")
    ax_grid.set_yticks(range(1, n_rows + 1))
    unannotated = ([name for name in order if name not in mobile]
                   if mobile else [])
    tip_text = [annotations[name].text + (" *" if name in unannotated else "")
                for name in order]
    ax_grid.set_yticklabels(tip_text,
                            fontsize=7.5, family="monospace", ha="right",
                            linespacing=1.45)
    ax_grid.yaxis.set_ticks_position("left")
    for tick, name in zip(ax_grid.get_yticklabels(), order, strict=True):
        if annotations[name].is_query:
            tick.set_color(_QUERY)
            tick.set_fontweight("bold")
    ax_grid.tick_params(length=0, pad=5)
    for spine in ax_grid.spines.values():
        spine.set_visible(False)
    # Hairlines between cells, so a long row stays readable.
    ax_grid.set_xticks([x - 0.5 for x in range(n_cols + 1)], minor=True)
    ax_grid.set_yticks([y + 0.5 for y in range(n_rows + 1)], minor=True)
    ax_grid.grid(which="minor", color="white", linewidth=1.4)

    if contigs:
        at = {symbol: i for i, symbol in enumerate(columns)}
        for row, name in enumerate(order, start=1):
            for members in contigs.get(name, {}).values():
                here = sorted(at[s] for s in members
                              if s in at and s in annotations[name].elements)
                if len(here) > 1:
                    # One bar per contig, spanning its genes. Grouped
                    # columns keep it short; a long one means the block
                    # was broken up by another genome's arrangement.
                    ax_grid.plot([here[0], here[-1]], [row + 0.34] * 2,
                                 color=_LINK, linewidth=_LINK_WIDTH,
                                 solid_capstyle="round", zorder=5,
                                 clip_on=False)

    if mobile:
        dots = [(col, row)
                for row, name in enumerate(order, start=1)
                for col, symbol in enumerate(columns)
                if symbol in mobile.get(name, set())
                and symbol in annotations[name].elements]
        if dots:
            xs, ys = zip(*dots, strict=True)
            ax_grid.scatter(xs, ys, s=_DOT_SIZE, c=_DOT, linewidths=0.0,
                            zorder=4)

    fig.suptitle(title, x=0.03, y=1 - 0.28 / fig_h, ha="left",
                 fontsize=11, fontweight="bold")
    legend_x = (0.25 + tree_in + label_in + grid_in + 0.18) / fig_w
    unsure_legend: list[Patch] = []
    if unsure and any(unsure.values()):
        unsure_legend.append(Patch(
            facecolor=_ABSENT, edgecolor=_UNSURE_EDGE, hatch=_UNSURE_HATCH,
            linewidth=0.0,
            label="absent, but the assembly is\nfragmented: inconclusive"))

    # Only the states this figure actually uses: on a differences-only
    # panel there may be no shared cell to explain.
    shown = {state for row in matrix for state in row}
    # One query or several: a batch figure has no single "the query" to
    # read a row against, and saying so would be wrong rather than terse.
    many = sum(1 for a in annotations.values() if a.is_query) > 1
    subject = "a query" if many else "the query"
    states = [(_QUERY_I, _QUERY, f"carried by {subject}"),
              (_SHARED_I, _SHARED, f"shared with {subject}"),
              (_GAINED_I, _GAINED, ("absent from every query" if many
                                    else "absent from the query")),
              (_ABSENT_I, _ABSENT, "absent")]

    fig.legend(handles=[
        *(Patch(facecolor=colour, label=text)
          for state, colour, text in states if state in shown),
        *unsure_legend,
        Line2D([0], [0], marker="o", color=_QUERY, linestyle="",
               label=f"{'queries' if many else 'query'}, placed by ANI"),
        *_mobile_legend(mobile, unannotated),
    ],
        loc="upper left", bbox_to_anchor=(legend_x, 1 - head_in / fig_h),
        frameon=False, fontsize=7.5, handlelength=1.2)

    png = png or path.with_suffix(".png")
    for target in (path, png):
        target.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, format="svg", bbox_inches="tight",
                facecolor=BACKGROUND, transparent=False)
    fig.savefig(png, dpi=200, bbox_inches="tight",
                facecolor=BACKGROUND, transparent=False)
    plt.close(fig)
    log.info("figure: wrote %s", png.name)
    return path
