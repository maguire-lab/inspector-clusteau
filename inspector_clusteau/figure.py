"""The phylogeny figure: a tree beside a presence/absence grid of elements.

Bio.Phylo lays the tree out and matplotlib draws it. What is here is the
arrangement: a tree panel beside a grid panel on one y axis, one row per
genome and one column per element. The same figure serves one query on
PD's SNP tree, one query on an ANI tree, and several queries of a batch.
"""

from __future__ import annotations

import logging
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")  # chosen before pyplot: no display on a compute node

from Bio import Phylo
from Bio.Phylo.BaseTree import Tree
from matplotlib import pyplot as plt
from matplotlib.axes import Axes
from matplotlib.colors import ListedColormap
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

from inspector_clusteau import mge, phylo
from inspector_clusteau.models import MgeContext
from inspector_clusteau.tsv import clean

log = logging.getLogger(__name__)

#: The tip a single query is drawn under, and its name in the Newick file.
QUERY_LABEL = "QUERY"

BACKGROUND = "white"

#: Applied only while the figure is drawn, so importing this module does not
#: reconfigure matplotlib for the rest of the process.
#:
#: Fonts are in preference order. Helvetica and Arial cover macOS and
#: Windows, Nimbus Sans and Liberation Sans are the metric-compatible free
#: equivalents on Linux. DejaVu is matplotlib's default and is last, as the
#: fallback that is always there.
_STYLE: Any = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "Nimbus Sans",
                        "Liberation Sans", "Helvetica Neue", "DejaVu Sans"],
    "font.monospace": ["Source Code Pro", "IBM Plex Mono", "Menlo",
                       "Consolas", "Liberation Mono", "DejaVu Sans Mono"],
    "axes.facecolor": BACKGROUND,
    "figure.facecolor": BACKGROUND,
    "savefig.facecolor": BACKGROUND,
    "axes.edgecolor": "#444444",
    "text.color": "#111111",
    "axes.labelcolor": "#111111",
    "xtick.color": "#444444",
    "ytick.color": "#444444",
}

# Cell colours. The three hues are seaborn's "colorblind" palette,
# hard-coded rather than taking the dependency: derived from Okabe & Ito's
# colour-universal design set, they stay distinguishable under
# deuteranopia, protanopia and tritanopia.
_QUERY = "#D55E00"    # vermillion: the query itself
_SHARED = "#0173B2"   # blue: a relative carries it, and so does the query
_GAINED = "#CC78BC"   # purple: a relative carries it, the query does not
_ABSENT = "#EAEAEA"   # grey, not a palette hue: an empty cell is background

# Cell states, in the order the colours above are mapped to them.
_ABSENT_I, _SHARED_I, _GAINED_I, _QUERY_I = range(4)

#: Genes sharing a contig are joined by a bar under the row. Drawn in the
#: cell's own colours it would vanish, so it sits just below the cells.
_LINK: Any = {"color": "#555555", "linewidth": 1.6}

#: An absence in a fragmented assembly is hatched, not tinted: the hues
#: are for findings, and this is the absence of one. Hatching also survives
#: colour blindness and greyscale printing.
_UNSURE: Any = {"edgecolor": "#AAAAAA", "hatch": "/////", "linewidth": 0.0}

#: Candidates for the one context field shown beside year and location.
#: PD populates these unevenly by organism group, so a figure picks
#: whichever is filled in for most of the isolates actually plotted rather
#: than showing three mostly-empty columns. Ties prefer the earlier field.
TIP_CONTEXT = ("epi_type", "isolation_source", "host_disease")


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


@dataclass
class Panel:
    """Everything a figure shows beside its tree.

    Every mapping is keyed by tip name, as the tree spells it.
    """

    tips: Mapping[str, TipAnnotation]
    #: The elements, left to right.
    columns: Sequence[str]
    #: Element -> verdict, which colours its name: "query_unique" in the
    #: query's colour, an element no query carries in the relatives'.
    verdicts: Mapping[str, str] = field(default_factory=dict)
    #: Elements whose gain or loss cannot be claimed; their names stay
    #: neutral whatever the verdict.
    inconclusive: set[str] = field(default_factory=set)
    #: Tip -> why its assembly cannot be argued from. Its genes are still
    #: shown and only its empty cells are hatched, since they may be gaps.
    fragmented: Mapping[str, str] = field(default_factory=dict)
    #: Tip -> the mobile-element context of each of its genes. Empty when
    #: --mge did not run; otherwise a tip missing from it was not
    #: annotated, which the figure says outright instead of leaving it to
    #: look like an absence.
    contexts: Mapping[str, Mapping[str, MgeContext]] = field(
        default_factory=dict)


def best_context(rows: Sequence[Mapping[str, str]]) -> str | None:
    """The most complete of the context fields across these isolates."""
    filled = {name: sum(1 for row in rows if clean(row.get(name)))
              for name in TIP_CONTEXT}
    best = max(TIP_CONTEXT,
               key=lambda name: (filled[name], -TIP_CONTEXT.index(name)))
    return best if filled[best] else None


def tip_detail(row: Mapping[str, str], context: str | None,
               max_chars: int = 26) -> str:
    """Year, place and the chosen context field, as one line.

    `max_chars` keeps one long free-text field from stretching the whole
    figure.
    """
    parts = []
    year = clean(row.get("collection_date"))[:4]
    if year.isdigit():
        parts.append(year)
    location = clean(row.get("geo_loc_name"))
    if location:
        parts.append(location)
    value = clean(row.get(context)) if context else ""
    if value:
        if len(value) > max_chars:
            value = value[:max_chars - 1] + "\u2026"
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


def write(tree: Tree, panel: Panel, differing: Sequence[str], *,
          stem: str, png_dir: Path, vector_dir: Path, title: str,
          scale_unit: str) -> Path:
    """Write a figure, its tree, and a second figure of only what differs.

    `<stem>.png` goes to `png_dir`; the SVG and the Newick tree, for
    editing and re-plotting, to `vector_dir`. `differing` is the subset of
    the panel's columns that tells the genomes apart: elements they all
    share say nothing and, on a wide panel, crowd out the columns that do.
    `<stem>_changes` holds only those, and is written only when it would
    be neither empty nor a repeat of the full figure.
    """
    def draw(columns: Sequence[str], name: str, suffix: str = "") -> None:
        render(tree, panel, columns, vector_dir / f"{name}.svg",
               png=png_dir / f"{name}.png", title=f"{title}{suffix}",
               scale_unit=scale_unit)

    draw(panel.columns, stem)
    phylo.write_newick(tree, vector_dir / f"{stem}.nwk")
    if not differing:
        log.info("figure: every element is shared, so there is no "
                 "differences-only figure")
    elif len(differing) == len(panel.columns):
        log.info("figure: every element differs, so a differences-only "
                 "figure would repeat %s.png", stem)
    else:
        draw(differing, f"{stem}_changes", " \u2014 differences only")
        log.info("figure: wrote a differences-only figure with %d of %d "
                 "element(s)", len(differing), len(panel.columns))
    return png_dir / f"{stem}.png"


def render(tree: Tree, panel: Panel, columns: Sequence[str], path: Path, *,
           png: Path, title: str, scale_unit: str = "SNPs") -> None:
    """Draw one figure, as SVG at `path` and PNG at `png`.

    `columns` is what to show of the panel's elements, left to right.
    """
    order = [t.name for t in tree.get_terminals()]
    tips = panel.tips
    # Tips annotated for mobile elements, when any were. A recombinase
    # near a gene puts a dot in its cell.
    annotated = panel.contexts
    unannotated = ([name for name in order if name not in annotated]
                   if annotated else [])

    with plt.rc_context(_STYLE):
        fig, ax_tree, ax_grid, legend_at = _layout(
            [tips[name] for name in order], columns)
        _draw_tree(ax_tree, tree, tips, order, scale_unit)
        states = _draw_grid(ax_grid, panel, order, columns, unannotated)
        _draw_overlays(ax_grid, panel, order, columns)

        fig.suptitle(title, x=0.03, y=1 - 0.28 / fig.get_figheight(),
                     ha="left", fontsize=11, fontweight="bold")
        fig.legend(handles=_legend(panel, states, unannotated),
                   loc="upper left", bbox_to_anchor=legend_at,
                   frameon=False, fontsize=7.5, handlelength=1.2)

        for target in (path, png):
            target.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(path, format="svg", bbox_inches="tight",
                    facecolor=BACKGROUND, transparent=False)
        fig.savefig(png, dpi=200, bbox_inches="tight",
                    facecolor=BACKGROUND, transparent=False)
        plt.close(fig)
    log.info("figure: wrote %s", png.name)


def _layout(rows: Sequence[TipAnnotation], columns: Sequence[str],
            ) -> tuple[Figure, Axes, Axes, tuple[float, float]]:
    """A figure sized to its content: the two panels, and the legend's corner.

    Panels are sized in inches, then converted to figure fractions: tree,
    tip labels (drawn on the grid's left edge), grid, legend.
    """
    label_chars = max((len(line) for a in rows
                       for line in a.text.split("\n")), default=10)
    header_chars = max((len(c) for c in columns), default=4)
    # A second line of metadata per tip needs taller rows to stay legible.
    row_in = 0.36 if any(a.detail for a in rows) else 0.24

    tree_in, grid_in = 2.6, max(len(columns) * 0.19, 0.6)
    label_in, legend_in = label_chars * 0.062, 1.75
    head_in, foot_in = 0.54 + header_chars * 0.062, 0.62
    fig_w = 0.25 + tree_in + label_in + grid_in + legend_in
    fig_h = head_in + len(rows) * row_in + foot_in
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
        # Tip labels sit once, between the tree and the grid. The panels
        # are not sharey: a shared axis would draw the labels on both.
        axes.set_ylim(len(rows) + 0.5, 0.5)
    legend_at = ((0.25 + tree_in + label_in + grid_in + 0.18) / fig_w,
                 1 - head_in / fig_h)
    return fig, ax_tree, ax_grid, legend_at


def _draw_tree(ax: Axes, tree: Tree, tips: Mapping[str, TipAnnotation],
               order: Sequence[str], scale_unit: str) -> None:
    """The tree, with each query's tip marked."""
    # Bio.Phylo does the layout; labels go in the grid panel instead, so the
    # tree panel draws no text of its own. It resets the y limits, so they
    # are set again after.
    Phylo.draw(tree, axes=ax, do_show=False,
               show_confidence=False, label_func=lambda c: "")
    ax.set_ylabel("")
    ax.set_xlabel(scale_unit, fontsize=8)
    ax.tick_params(axis="x", labelsize=7)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.set_ylim(len(order) + 0.5, 0.5)
    ax.set_yticks([])

    # Mark each query's branch: it was placed by ANI, not inferred.
    depths = tree.depths()
    for row, tip in enumerate(tree.get_terminals(), start=1):
        if tips[tip.name].is_query:
            ax.plot([depths[tip]], [row], marker="o", markersize=5,
                    color=_QUERY, zorder=5)


def _draw_grid(ax: Axes, panel: Panel, order: Sequence[str],
               columns: Sequence[str],
               unannotated: Sequence[str]) -> set[int]:
    """The presence/absence cells and their labels; returns the states used."""
    tips = panel.tips
    n_rows, n_cols = len(order), len(columns)
    # Every query's genes together: a batch figure carries more than one,
    # and a relative's gene is "shared" if any of them has it.
    query_elements = set().union(
        *(a.elements for a in tips.values() if a.is_query), set())
    matrix = [[_cell_state(symbol, tips[name], query_elements)
               for symbol in columns] for name in order]
    ax.imshow(matrix,
              cmap=ListedColormap([_ABSENT, _SHARED, _GAINED, _QUERY]),
              vmin=0, vmax=3, aspect="auto",
              extent=(-0.5, n_cols - 0.5, n_rows + 0.5, 0.5),
              interpolation="nearest")

    # Hatch the absences that a fragmented assembly cannot vouch for.
    for row, name in enumerate(order, start=1):
        caveat = panel.fragmented.get(name, "")
        for col, symbol in enumerate(columns):
            if _unsure(symbol, tips[name], caveat):
                ax.add_patch(Rectangle((col - 0.5, row - 0.5), 1, 1,
                                       facecolor="none", zorder=3, **_UNSURE))

    ax.set_xticks(range(n_cols))
    ax.set_xticklabels(columns, rotation=90, fontsize=7, family="monospace")
    for label, symbol in zip(ax.get_xticklabels(), columns, strict=True):
        if symbol in panel.inconclusive:
            # Neither a gain nor a loss can be claimed for this element, so
            # its name stays neutral rather than advertising one.
            continue
        verdict = panel.verdicts.get(symbol, "")
        if verdict == "query_unique":
            label.set_color(_QUERY)
        elif verdict in ("relative_only",
                         "absent_from_query_universal_in_relatives"):
            label.set_color(_GAINED)
    ax.xaxis.set_ticks_position("top")

    ax.set_yticks(range(1, n_rows + 1))
    ax.set_yticklabels(
        [tips[name].text + (" *" if name in unannotated else "")
         for name in order],
        fontsize=7.5, family="monospace", ha="right", linespacing=1.45)
    ax.yaxis.set_ticks_position("left")
    for tick, name in zip(ax.get_yticklabels(), order, strict=True):
        if tips[name].is_query:
            tick.set_color(_QUERY)
            tick.set_fontweight("bold")
    ax.tick_params(length=0, pad=5)
    for spine in ax.spines.values():
        spine.set_visible(False)
    # Hairlines between cells, so a long row stays readable.
    ax.set_xticks([x - 0.5 for x in range(n_cols + 1)], minor=True)
    ax.set_yticks([y + 0.5 for y in range(n_rows + 1)], minor=True)
    ax.grid(which="minor", color="white", linewidth=1.4)
    return {state for row in matrix for state in row}


def _draw_overlays(ax: Axes, panel: Panel, order: Sequence[str],
                   columns: Sequence[str]) -> None:
    """Mobile-element context: a bar joining the genes of one contig, and a
    dot on each gene with a recombinase in range.

    Replicon stays off the figure and is reported in the tables, where
    there is room to read it.
    """
    at = {symbol: i for i, symbol in enumerate(columns)}
    dots = []
    for row, name in enumerate(order, start=1):
        carried = panel.tips[name].elements
        found = panel.contexts.get(name, {})
        for members in mge.shared_contigs(found).values():
            here = sorted(at[s] for s in members if s in at and s in carried)
            if len(here) > 1:
                # One bar per contig, spanning its genes. Grouped columns
                # keep it short; a long one means the block was broken up
                # by another genome's arrangement.
                ax.plot([here[0], here[-1]], [row + 0.34] * 2,
                        solid_capstyle="round", zorder=5, clip_on=False,
                        **_LINK)
        dots += [(at[symbol], row) for symbol, context in found.items()
                 if symbol in at and symbol in carried
                 and context.mge_class != "none"]
    if dots:
        xs, ys = zip(*dots, strict=True)
        # White, since a dot only ever lands on a cell already coloured.
        ax.scatter(xs, ys, s=11, c="white", linewidths=0.0, zorder=4)


def _legend(panel: Panel, states: set[int],
            unannotated: Sequence[str]) -> list[Patch | Line2D]:
    """Entries for what this figure actually shows, and nothing else.

    On a differences-only panel there may be no shared cell to explain.
    """
    # One query or several: a batch figure has no single "the query" to
    # read a row against, and saying so would be wrong rather than terse.
    many = sum(1 for a in panel.tips.values() if a.is_query) > 1
    subject = "a query" if many else "the query"
    cells = [(_QUERY_I, _QUERY, f"carried by {subject}"),
             (_SHARED_I, _SHARED, f"shared with {subject}"),
             (_GAINED_I, _GAINED, ("absent from every query" if many
                                   else "absent from the query")),
             (_ABSENT_I, _ABSENT, "absent")]
    entries: list[Patch | Line2D] = [
        Patch(facecolor=colour, label=text)
        for state, colour, text in cells if state in states]
    if any(panel.fragmented.values()):
        entries.append(Patch(
            facecolor=_ABSENT, **_UNSURE,
            label="absent, but the assembly is\nfragmented: inconclusive"))
    entries.append(Line2D(
        [0], [0], marker="o", color=_QUERY, linestyle="",
        label=f"{'queries' if many else 'query'}, placed by ANI"))
    if panel.contexts:
        # No distance quoted: how near counts depends on the element type,
        # so one number would misdescribe most of the dots. See the report.
        entries += [
            Line2D([0], [0], marker="o", color="none",
                   markerfacecolor="#555555", markersize=4,
                   label="recombinase nearby"),
            Line2D([0], [0], **_LINK, label="same contig")]
        if unannotated:
            entries.append(Patch(facecolor="none", edgecolor="none",
                                 label="*  not annotated for MGEs"))
    return entries
