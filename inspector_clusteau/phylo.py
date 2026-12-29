"""Tree handling for the figure, on Biopython's Bio.Phylo.

PD publishes one SNP tree per cluster, branch lengths in SNPs and tips
labelled by PDT accession. Those trees carry every cluster member, often
thousands of tips, so the figure prunes to the relatives actually compared
and grafts the query beside its closest match.

The graft is an approximation: ANI places the query next to a relative but
gives it no SNP branch length, so it is attached at zero distance. Only the
relatives' topology is SNP-inferred, and the figure says so.
"""

from __future__ import annotations

import io
import logging
import tarfile
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path

from Bio import Phylo
from Bio.Phylo.BaseTree import Clade, Tree
from Bio.Phylo.TreeConstruction import (
    DistanceMatrix,
    DistanceTreeConstructor,
)

from inspector_clusteau import ani

log = logging.getLogger(__name__)


def load_tree(text: str) -> Tree:
    """Parse a Newick string. PD quotes its labels; Bio.Phylo handles that."""
    if not text.strip():
        raise ValueError("empty Newick string")
    return Phylo.read(io.StringIO(text), "newick")


def write_newick(tree: Tree, path: Path) -> Path:
    """Write the tree out so it can be re-plotted in iTOL, ggtree, FigTree."""
    Phylo.write(tree, str(path), "newick")
    return path


def tip_names(tree: Tree) -> set[str]:
    return {t.name for t in tree.get_terminals() if t.name}


def prune_to(tree: Tree, keep: Iterable[str]) -> Tree:
    """Reduce the tree to `keep`, in place.

    Bio.Phylo.prune collapses a parent left with one child and folds its
    branch length into that child, so root-to-tip distances along the
    retained paths are unchanged.
    """
    wanted = set(keep)
    for tip in [t for t in tree.get_terminals() if t.name not in wanted]:
        tree.prune(tip)
    return tree


def graft_sister(tree: Tree, target: str, new_name: str) -> bool:
    """Attach `new_name` as sister to tip `target`, at zero distance.

    Zero because ANI placed it, not SNPs: the query is asserted to sit
    beside that relative, not at a measured distance from it. Returns False
    if the target tip is absent.
    """
    for parent in tree.find_clades(order="level"):
        for index, child in enumerate(parent.clades):
            if child.is_terminal() and child.name == target:
                parent.clades[index] = Clade(
                    branch_length=child.branch_length,
                    clades=[Clade(branch_length=0.0, name=child.name),
                            Clade(branch_length=0.0, name=new_name)])
                return True
    return False


def ladderize(tree: Tree) -> None:
    """Order clades for a tidy figure, deterministically.

    Bio.Phylo's ladderize sorts on terminal count alone and leaves
    equal-sized clades in input order, and PD labels every internal node
    '', so there is nothing else to fall back on. Ties are broken on the
    clade's own tip names, which makes the figure identical however the
    Newick was written.
    """
    for clade in tree.find_clades(order="postorder"):
        if clade.clades:
            clade.clades.sort(
                key=lambda c: (c.count_terminals(),
                               sorted(t.name or "" for t in c.get_terminals())))


def read_bundle_newick(bundle: Path) -> str | None:
    """Pull the Newick tree out of a PD cluster SNP bundle."""
    try:
        with tarfile.open(bundle, "r:gz") as archive:
            member = next((m for m in archive.getmembers()
                           if m.name.endswith(".newick")), None)
            if member is None:
                return None
            handle = archive.extractfile(member)
            if handle is None:
                return None
            return handle.read().decode("utf-8", errors="replace")
    except (OSError, tarfile.TarError) as exc:
        log.warning("could not read the tree from %s: %s", bundle.name, exc)
        return None


def from_ani(genomes: Mapping[str, Path], workdir: Path, *,
             threads: int) -> Tree:
    """A neighbour-joining tree of these genomes, measured here with skani.

    For any mixture of genomes: PD publishes a SNP tree per cluster, but it
    holds that cluster's PD isolates and nothing else. Raises
    `ExternalToolError` if skani fails and `ValueError` if there are too
    few genomes to join.
    """
    names, matrix = ani.triangle(genomes, workdir, threads=threads)
    return neighbour_joining(names, matrix)


def neighbour_joining(names: Sequence[str],
                      rows: Sequence[Sequence[float]]) -> Tree:
    """A tree from an ANI distance matrix, genomes joined on 100 - ANI.

    The result is a distance tree, not a phylogeny: no model of evolution
    behind it and branch lengths in percent nucleotide divergence. A guide
    to who resembles whom.
    """
    if len(names) < 2:
        raise ValueError("a tree needs at least two genomes")
    matrix = DistanceMatrix(list(names), [list(row) for row in rows])
    tree = DistanceTreeConstructor().nj(matrix)
    # Biopython names the internal nodes Inner1, Inner2...; they would be
    # drawn as tips if left on.
    for clade in tree.get_nonterminals():
        clade.name = None
    # NJ can place a joint slightly before its parent; a negative length
    # draws as a branch going backwards.
    for clade in tree.find_clades():
        if clade.branch_length and clade.branch_length < 0:
            clade.branch_length = 0.0
    tree.root_at_midpoint()
    return tree
