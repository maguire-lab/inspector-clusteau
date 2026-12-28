"""Putting several queries of one batch on the same figure."""

from __future__ import annotations

from pathlib import Path

from inspector_clusteau import shared
from inspector_clusteau.models import Isolate, Relative
from inspector_clusteau.shared import QueryResult
from inspector_clusteau.sources import Neighbour


def relative(name: str) -> Neighbour:
    return Neighbour(
        relative=Relative(
            isolate=Isolate(pds_acc="", target_acc=name, biosample_acc="",
                            asm_acc=name),
            ani=99.9, af_ref=0.0, af_query=0.0, stage="local",
            source="local"),
        fasta=Path(f"/tmp/{name}.fna"))


def query(name: str, relatives: list[str], *, elements=(),
          caveat: str = "") -> QueryResult:
    return QueryResult(
        name=name, fasta=Path(f"/tmp/{name}.fna"), outdir=Path("/tmp"),
        elements=frozenset(elements),
        relatives=[relative(r) for r in relatives],
        relative_elements={r: {} for r in relatives}, caveat=caveat)


class TestGroups:
    """Which queries belong on one figure."""

    def test_two_queries_sharing_a_relative_are_grouped(self):
        batch = [query("a", ["R1", "R2"]), query("b", ["R2", "R3"])]
        assert [[q.name for q in g] for g in shared.groups(batch)] == [
            ["a", "b"]]

    def test_query_sharing_nothing_is_left_out(self):
        # Its own figure already says everything there is to say.
        batch = [query("a", ["R1"]), query("b", ["R1"]), query("c", ["R9"])]
        assert [[q.name for q in g] for g in shared.groups(batch)] == [
            ["a", "b"]]

    def test_chain_of_queries_ends_up_on_one_figure(self):
        # a and c share nothing directly, but both sit beside b, so all
        # three are neighbours of one piece of the tree.
        batch = [query("a", ["R1"]), query("b", ["R1", "R2"]),
                 query("c", ["R2"])]
        assert [[q.name for q in g] for g in shared.groups(batch)] == [
            ["a", "b", "c"]]

    def test_separate_clusters_get_a_figure_each(self):
        batch = [query("a", ["R1"]), query("b", ["R2"]),
                 query("c", ["R1"]), query("d", ["R2"])]
        assert [[q.name for q in g] for g in shared.groups(batch)] == [
            ["a", "c"], ["b", "d"]]

    def test_members_keep_the_order_they_were_given(self):
        batch = [query(n, ["R1"]) for n in ("zeta", "alpha", "mu")]
        assert [q.name for q in shared.groups(batch)[0]] == [
            "zeta", "alpha", "mu"]

    def test_one_query_is_never_a_group(self):
        assert shared.groups([query("a", ["R1", "R2"])]) == []

    def test_query_that_found_nothing_joins_nothing(self):
        assert shared.groups([query("a", []), query("b", [])]) == []


class TestCommon:
    """The relatives that put a group together."""

    def test_only_relatives_more_than_one_query_found(self):
        members = [query("a", ["R1", "R2"]), query("b", ["R2", "R3"])]
        assert shared._common(members) == {"R2"}

    def test_everything_shared_is_listed(self):
        members = [query("a", ["R1", "R2"]), query("b", ["R1", "R2"])]
        assert shared._common(members) == {"R1", "R2"}


class TestVerdicts:
    """How a column is coloured when there is no single query to judge by."""

    def test_carried_by_every_query_and_no_relative(self):
        carried = {"a": {"blaKPC-2"}, "b": {"blaKPC-2"}, "R1": set()}
        assert shared._verdicts({"a", "b"}, carried) == {
            "blaKPC-2": "query_unique"}

    def test_element_no_query_has_is_the_relatives(self):
        carried = {"a": set(), "b": set(), "R1": {"tet(A)"}}
        assert shared._verdicts({"a", "b"}, carried) == {
            "tet(A)": "relative_only"}

    def test_element_only_some_queries_have_is_left_neutral(self):
        # With several queries there is no reference to call it against,
        # so the figure does not pretend there is one.
        carried = {"a": {"mcr-1"}, "b": set(), "R1": set()}
        assert shared._verdicts({"a", "b"}, carried) == {}

    def test_element_a_relative_also_has_is_left_neutral(self):
        carried = {"a": {"sul1"}, "b": {"sul1"}, "R1": {"sul1"}}
        assert shared._verdicts({"a", "b"}, carried) == {}


class TestUnsure:
    """Absences that may be gaps in an assembly rather than absences."""

    def test_absence_in_a_fragmented_genome_is_doubtful(self):
        unsure = shared._unsure(["tet(A)"], {"a": set(), "R1": {"tet(A)"}},
                                {"a": "N50 12,000"})
        assert unsure == {"tet(A)"}

    def test_gene_the_fragmented_genome_carries_is_not(self):
        # Presence is trustworthy however poor the assembly.
        unsure = shared._unsure(["tet(A)"], {"a": {"tet(A)"}},
                                {"a": "N50 12,000"})
        assert unsure == set()

    def test_nothing_is_doubtful_when_nothing_is_fragmented(self):
        assert shared._unsure(["tet(A)"], {"a": set()}, {}) == set()


class TestIndex:
    """The table that says who ended up with whom."""

    def test_groups_are_written_out(self, tmp_path):
        members = [query("a", ["R1"]), query("b", ["R1"])]
        shared._index(tmp_path / "groups.tsv",
                      [(1, members, {"R1"})])
        lines = (tmp_path / "groups.tsv").read_text().splitlines()
        assert lines[0].split("\t") == [
            "group", "queries", "shared_relatives", "figure"]
        assert lines[1].split("\t") == ["group1", "a,b", "R1", "group1.png"]
