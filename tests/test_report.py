"""The report's headline gene counts, and the hedge they must respect."""

from __future__ import annotations

from pathlib import Path

from inspector_clusteau import analysis, report
from inspector_clusteau.analysis import ElementVerdict
from inspector_clusteau.sources import PdContext


def results(**kw) -> report.Results:
    base = {
        "query": Path("q.fna"),
        "group": "Testus",
        "query_elements": {},
        "relative_elements": {},
        "element_types": ("AMR",),
    }
    base.update(kw)
    return report.Results(**base)


def render(verdict_list) -> str:
    out: list[str] = []
    carried = {v.symbol: "AMR" for v in verdict_list if v.in_query}
    report._genes(results(query_elements=carried), [], verdict_list, out)
    return "\n".join(out)


class TestGainsAgainstFragmentedRelatives:
    """A gain called against an assembly that cannot show absence.

    The quality section says in so many words that a fragmented
    relative cannot support an argument from absence, and both the
    figure and the mobile-element section honour that. The headline
    count used to ignore it and report such a gene flatly as "in no
    relative", which is the line a reader quotes.
    """

    def test_gain_with_no_caveat_is_counted_plainly(self):
        text = render([ElementVerdict("mcr-10", True, 0, 12)])
        assert "in no relative" in text
        assert "1: mcr-10" in text
        assert "inconclusive" not in text

    def test_gain_against_fragmented_relatives_is_not_counted(self):
        text = render([ElementVerdict("mcr-10", True, 0, 12,
                                      caveat="12 fragmented relative(s) "
                                             "lack it, e.g. N50 51,350")])
        assert "in no relative                    0" in text
        assert "1 more inconclusive" in text
        assert "mcr-10" in text

    def test_two_kinds_are_reported_side_by_side(self):
        text = render([
            ElementVerdict("blaOXA-48", True, 0, 12),
            ElementVerdict("mcr-10", True, 0, 12, caveat="fragmented"),
        ])
        assert "in no relative                    1: blaOXA-48" in text
        assert "1 more inconclusive" in text

    def test_sharing_is_never_hedged(self):
        # Fragmentation can only hide a gene, never invent one, so a
        # gene seen in every relative is not in doubt.
        text = render([ElementVerdict("tet(O)", True, 12, 12,
                                      caveat="fragmented")])
        assert "in every relative                 1" in text
        assert "inconclusive" not in text

    def test_absence_from_a_fragmented_query_is_hedged_too(self):
        text = render([ElementVerdict("vanA", False, 6, 12,
                                      caveat="the query is fragmented")])
        assert "in some relatives, not the query  0" in text
        assert "1 more inconclusive" in text

    def test_many_hedged_genes_are_counted_but_not_listed(self):
        text = render([ElementVerdict(f"gene{i}", True, 0, 12,
                                      caveat="fragmented")
                       for i in range(12)])
        assert "12 more inconclusive" in text
        assert "gene0" not in text


class TestWhichAssemblyUnderminesWhichClaim:
    """A caveat has to name the assembly the claim actually rests on.

    "Absent from the query" is undermined by the query being
    fragmented. It is not undermined by a relative being fragmented:
    seeing the gene in a relative is positive evidence, and
    fragmentation hides genes rather than inventing them. Conflating
    the two marked whole reports inconclusive for no reason.
    """

    def test_fragmented_relative_does_not_hedge_the_query(
            self):
        found = analysis.verdicts(
            query_symbols=set(),
            relative_elements={"r1": {"vanA": "AMR"}, "r2": {}},
            fragmented={"r2": "N50 20,000 < 60,000"})
        assert [v.caveat for v in found] == [""]
        assert found[0].confident

    def test_fragmented_query_does_hedge_absence_from_the_query(self):
        found = analysis.verdicts(
            query_symbols=set(),
            relative_elements={"r1": {"vanA": "AMR"}},
            query_caveat="the query is fragmented")
        assert found[0].caveat == "the query is fragmented"
        assert not found[0].confident

    def test_fragmented_relative_still_hedges_a_gain(self):
        # The other direction is the one that does depend on relatives.
        found = analysis.verdicts(
            query_symbols={"mcr-10"},
            relative_elements={"r1": {}, "r2": {}},
            fragmented={"r1": "N50 20,000 < 60,000"})
        assert found[0].verdict == "query_unique"
        assert "fragmented relative" in found[0].caveat
        assert not found[0].confident

    def test_gain_against_sound_relatives_stands(self):
        found = analysis.verdicts(
            query_symbols={"blaOXA-48"},
            relative_elements={"r1": {}, "r2": {}},
            fragmented={})
        assert found[0].verdict == "query_unique"
        assert found[0].confident


class TestPhenotypeSection:
    """AST, which only Pathogen Detection publishes."""

    def section(self, **kw) -> str:
        out: list[str] = []
        report._phenotypes(results(**kw), out)
        return "\n".join(out)

    def test_source_with_ast_reports_it(self):
        text = self.section(pd=PdContext(
            searched=True, ast_isolates=9,
            cluster_of={f"PDT{i}": "PDS1" for i in range(4)},
            relative_ast={"PDT1": {"ampicillin": "resistant"}}))
        assert "ast " in text
        assert "matched clusters 0/4; group 9" in text
        assert "ampicillin" in text

    def test_source_with_ast_says_so_when_none_measured(self):
        # An empty AST column is a finding: nobody tested these isolates.
        assert "ast " in self.section(pd=PdContext(searched=True))

    def test_source_without_ast_says_nothing(self):
        # A local or AllTheBacteria run has no phenotypes to be missing,
        # so an empty section would only invite the wrong conclusion.
        assert self.section() == ""


class TestHedges:
    """Which caveats the outputs act on."""

    def test_query_s_caveat_sits_beside_the_relatives(self):
        r = results(fragmented={"R1": "900 contigs > 500"},
                    query_caveat="N50 3,000 < 25,000")
        assert r.hedges == {"R1": "900 contigs > 500",
                            "query": "N50 3,000 < 25,000"}

    def test_show_all_acts_on_none_of_them(self):
        # --show-all asserts every finding, so nothing is hedged; the
        # caveats themselves are still there for the quality section.
        r = results(fragmented={"R1": "900 contigs > 500"}, show_all=True)
        assert r.hedges == {}
        assert r.caveats["R1"] == "900 contigs > 500"
