"""Tree handling for the figure.

Biopython does the parsing and pruning; these tests pin the behaviour this
tool depends on, so an upgrade that changes it is caught here rather than in
a silently wrong figure.
"""

from __future__ import annotations

import pytest

from inspector_clusteau.figure import QUERY_LABEL
from inspector_clusteau.phylo import (
    graft_sister,
    ladderize,
    load_tree,
    prune_to,
    tip_names,
    write_newick,
)

# Shaped like PD's: quoted tips, empty internal labels, integer SNP lengths.
PD_STYLE = "(('A':1,'B':0)'':2,('C':3,'D':4)'':1,'E':9);"


def depths(tree) -> dict[str, float]:
    """Root-to-tip distance per tip name."""
    return {t.name: tree.distance(tree.root, t) for t in tree.get_terminals()}


class TestParsing:
    def test_tips_lengths_and_shape(self):
        tree = load_tree(PD_STYLE)
        assert tip_names(tree) == {"A", "B", "C", "D", "E"}
        assert depths(tree) == {"A": 3.0, "B": 2.0, "C": 4.0, "D": 5.0,
                                "E": 9.0}

    def test_unquoted_labels(self):
        assert tip_names(load_tree("(A:1,B:2);")) == {"A", "B"}

    def test_round_trip(self, tmp_path):
        tree = load_tree(PD_STYLE)
        path = write_newick(tree, tmp_path / "t.nwk")
        assert tip_names(load_tree(path.read_text())) == tip_names(tree)

    @pytest.mark.parametrize("bad", ["", "   "])
    def test_rejects_empty(self, bad):
        with pytest.raises(ValueError):
            load_tree(bad)


class TestPruning:
    def test_keeps_only_requested_tips(self):
        assert tip_names(prune_to(load_tree(PD_STYLE), {"A", "C"})) == {"A",
                                                                       "C"}

    def test_preserves_root_to_tip_distance(self):
        """Collapsing a unifurcation must fold its length into the child."""
        pruned = prune_to(load_tree(PD_STYLE), {"A", "C"})
        assert depths(pruned) == {"A": 3.0, "C": 4.0}

    def test_sibling_removal_does_not_shift_the_survivor(self):
        assert depths(prune_to(load_tree(PD_STYLE), {"B", "E"})) == {"B": 2.0,
                                                                    "E": 9.0}


class TestGrafting:
    def test_query_becomes_sister_at_zero_distance(self):
        tree = load_tree(PD_STYLE)
        assert graft_sister(tree, "A", QUERY_LABEL)
        assert QUERY_LABEL in tip_names(tree)
        # Sister means the same root-to-tip depth as its anchor.
        assert depths(tree)[QUERY_LABEL] == depths(tree)["A"] == 3.0

    def test_absent_anchor_is_reported(self):
        tree = load_tree(PD_STYLE)
        assert not graft_sister(tree, "ZZ", QUERY_LABEL)
        assert QUERY_LABEL not in tip_names(tree)

    def test_other_tips_are_untouched(self):
        tree = load_tree(PD_STYLE)
        graft_sister(tree, "A", QUERY_LABEL)
        assert depths(tree)["D"] == 5.0
        assert depths(tree)["E"] == 9.0


def test_ladderize_is_deterministic():
    """Equal-sized clades must not keep the order the Newick happened to use."""
    first = load_tree(PD_STYLE)
    second = load_tree("('E':9,('C':3,'D':4)'':1,('A':1,'B':0)'':2);")
    ladderize(first)
    ladderize(second)
    assert ([t.name for t in first.get_terminals()]
            == [t.name for t in second.get_terminals()])
