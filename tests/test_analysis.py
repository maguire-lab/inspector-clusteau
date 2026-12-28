"""Selection, ranking and comparison logic."""

from __future__ import annotations

import random

import pytest

from inspector_clusteau import rng
from inspector_clusteau.analysis import (
    best_clusters,
    group_by_cluster,
    indistinguishable,
    jaccard,
    pick_representatives,
    rank,
    summarise_ast,
    verdicts,
)
from inspector_clusteau.models import AniHit, Isolate


def iso(pds: str, target: str, asm: str = "") -> Isolate:
    return Isolate(pds_acc=pds, target_acc=target, biosample_acc="SAM" + target,
                   asm_acc=asm if asm != "" else f"GCA_{target}.1")


class TestGrouping:
    def test_skips_isolates_without_assembly(self):
        isolates = [iso("PDS1", "T1"), Isolate("PDS1", "T2", "S2", "NULL"),
                    Isolate("PDS1", "T3", "S3", "")]
        assert len(group_by_cluster(isolates)["PDS1"]) == 1

    def test_keeps_every_cluster(self):
        isolates = [iso("PDS1", "T1"), iso("PDS2", "T2")]
        assert set(group_by_cluster(isolates)) == {"PDS1", "PDS2"}


class TestRepresentatives:
    def test_no_limit_screens_every_cluster(self):
        by_cluster = {f"c{i}": [iso(f"c{i}", f"T{i}")] for i in range(20)}
        reps, coverage = pick_representatives(by_cluster)
        assert len(reps) == 20
        assert coverage.clusters_screened == coverage.clusters_available == 20
        assert coverage.pct_clusters == pytest.approx(100.0)
        assert coverage.pct_isolates == pytest.approx(100.0)

    def test_strategy_does_not_matter_without_a_limit(self):
        by_cluster = {f"c{i}": [iso(f"c{i}", f"T{i}")] for i in range(20)}
        largest = pick_representatives(by_cluster, strategy="largest")[0]
        shuffled = pick_representatives(by_cluster, strategy="random")[0]
        assert ({r.asm_acc for r in largest}
                == {r.asm_acc for r in shuffled})

    def test_largest_first_and_coverage(self):
        by_cluster = {
            "big": [iso("big", f"B{i}") for i in range(10)],
            "small": [iso("small", "S1")],
        }
        reps, coverage = pick_representatives(by_cluster, limit=1)
        assert [r.pds_acc for r in reps] == ["big"]
        assert coverage.clusters_available == 2
        assert coverage.clusters_screened == 1
        assert coverage.isolates_available == 11
        assert coverage.isolates_in_screened_clusters == 10
        assert coverage.pct_clusters == pytest.approx(50.0)

    def test_one_representative_per_cluster(self):
        by_cluster = {"a": [iso("a", "A1"), iso("a", "A2")]}
        reps, _ = pick_representatives(by_cluster, limit=10)
        assert len(reps) == 1

    def test_random_strategy_is_stable_for_one_seed(self):
        by_cluster = {f"c{i}": [iso(f"c{i}", f"T{i}")] for i in range(20)}
        picked = []
        for _ in range(2):
            rng.use(7)
            picked.append([r.asm_acc for r in pick_representatives(
                by_cluster, limit=5, strategy="random")[0]])
        assert picked[0] == picked[1]

    def test_another_seed_picks_another_sample(self):
        by_cluster = {f"c{i}": [iso(f"c{i}", f"T{i}")] for i in range(40)}
        picked = []
        for seed in (1, 2):
            rng.use(seed)
            picked.append([r.asm_acc for r in pick_representatives(
                by_cluster, limit=5, strategy="random")[0]])
        assert picked[0] != picked[1]

    def test_caller_can_pass_its_own_generator(self):
        by_cluster = {f"c{i}": [iso(f"c{i}", f"T{i}")] for i in range(20)}
        first, second = (pick_representatives(
            by_cluster, limit=5, strategy="random",
            draw=random.Random(3))[0] for _ in range(2))
        assert [r.asm_acc for r in first] == [r.asm_acc for r in second]

    def test_empty_group_does_not_divide_by_zero(self):
        _, coverage = pick_representatives({}, limit=5)
        assert coverage.pct_clusters == 0.0
        assert coverage.pct_isolates == 0.0


class TestRanking:
    def test_orders_by_ani_then_aligned_fraction(self):
        isolates = {f"GCA_T{i}.1": iso("PDS1", f"T{i}") for i in (1, 2, 3)}
        hits = [AniHit("GCA_T1.1", 99.0, 90.0, 90.0),
                AniHit("GCA_T2.1", 100.0, 95.0, 80.0),
                AniHit("GCA_T3.1", 100.0, 95.0, 99.0)]
        order = [r.asm_acc for r in rank([hits], isolates)]
        assert order == ["GCA_T3.1", "GCA_T2.1", "GCA_T1.1"]

    def test_exclude_and_min_ani(self):
        isolates = {"GCA_T1.1": iso("PDS1", "T1"), "GCA_T2.1": iso("PDS1", "T2")}
        hits = [AniHit("GCA_T1.1", 100.0, 99.0, 99.0),
                AniHit("GCA_T2.1", 97.0, 99.0, 99.0)]
        assert [r.asm_acc for r in rank([hits], isolates,
                                        exclude={"GCA_T1.1"})] == ["GCA_T2.1"]
        assert [r.asm_acc for r in rank([hits], isolates,
                                        min_ani=99.0)] == ["GCA_T1.1"]

    def test_marks_stage_and_keeps_best_duplicate(self):
        isolates = {"GCA_T1.1": iso("PDS1", "T1")}
        stage1 = [AniHit("GCA_T1.1", 98.0, 90.0, 90.0)]
        stage2 = [AniHit("GCA_T1.1", 99.5, 95.0, 95.0)]
        merged = rank([stage1, stage2], isolates, expanded={"GCA_T1.1"})
        assert len(merged) == 1
        assert merged[0].ani == 99.5
        assert merged[0].stage == "expand"

    def test_best_clusters_deduplicates_in_rank_order(self):
        isolates = {"GCA_T1.1": iso("A", "T1"), "GCA_T2.1": iso("A", "T2"),
                    "GCA_T3.1": iso("B", "T3")}
        hits = [AniHit("GCA_T1.1", 100.0, 99.0, 99.0),
                AniHit("GCA_T2.1", 99.9, 99.0, 99.0),
                AniHit("GCA_T3.1", 99.8, 99.0, 99.0)]
        assert best_clusters(hits, isolates, limit=5) == ["A", "B"]

    def test_indistinguishable_flags_self_match(self):
        isolates = {"GCA_T1.1": iso("PDS1", "T1"), "GCA_T2.1": iso("PDS1", "T2")}
        hits = [AniHit("GCA_T1.1", 100.0, 100.0, 100.0),
                AniHit("GCA_T2.1", 99.5, 99.0, 99.0)]
        flagged = indistinguishable(rank([hits], isolates))
        assert [r.asm_acc for r in flagged] == ["GCA_T1.1"]


class TestGeneContent:
    def test_jaccard(self):
        assert jaccard({"a", "b"}, {"a", "b"}) == 1.0
        assert jaccard(set(), set()) == 1.0
        assert jaccard({"a"}, set()) == 0.0
        assert jaccard({"a", "b"}, {"b", "c"}) == pytest.approx(1 / 3)

    def test_verdict_categories(self):
        query = {"shared_all", "shared_some", "query_unique"}
        relatives = {
            "T1": {"shared_all": "", "shared_some": "", "everywhere": ""},
            "T2": {"shared_all": "", "everywhere": "", "sometimes": ""},
        }
        got = {v.symbol: v.verdict for v in verdicts(query, relatives, 2)}
        assert got == {
            "shared_all": "shared_all",
            "shared_some": "shared_some",
            "query_unique": "query_unique",
            "everywhere": "absent_from_query_universal_in_relatives",
            "sometimes": "relative_only",
        }

    def test_no_relatives_means_query_genes_are_unique(self):
        got = {v.symbol: v.verdict for v in verdicts({"a"}, {}, 0)}
        assert got == {"a": "query_unique"}


class TestPhenotypes:
    def test_ast_tally_and_percentages(self):
        ast = {"T1": {"meropenem": "R"}, "T2": {"meropenem": "R"},
               "T3": {"meropenem": "S"}, "T4": {"meropenem": "I"}}
        (tally,) = summarise_ast(ast)
        assert (tally.resistant, tally.intermediate, tally.susceptible) == (2, 1, 1)
        assert tally.tested == 4
        assert tally.pct_resistant == pytest.approx(50.0)

    def test_unrecognised_phenotype_is_separate(self):
        (tally,) = summarise_ast({"T1": {"colistin": "ND"},
                                  "T2": {"colistin": "R"}})
        assert tally.other == {"ND": 1}
        assert tally.tested == 2
        assert tally.other_str == "ND=1"

    def test_intermediate_vocabulary_includes_ssd(self):
        (tally,) = summarise_ast({"T1": {"penicillin": "SSD"}})
        assert tally.intermediate == 1


class TestDeterminism:
    """Ties must resolve identically regardless of input order.

    skani reports hits in an order that varies between versions and thread
    schedules, so ranking has to impose its own total order.
    """

    def _hits(self):
        return [AniHit("GCA_T2.1", 99.99, 97.52, 100.0),
                AniHit("GCA_T1.1", 99.99, 97.50, 100.0)]

    def test_exact_tie_breaks_on_accession(self):
        isolates = {"GCA_T1.1": iso("PDS1", "T1"), "GCA_T2.1": iso("PDS1", "T2")}
        forwards = rank([self._hits()], isolates)
        backwards = rank([list(reversed(self._hits()))], isolates)
        assert [r.asm_acc for r in forwards] == ["GCA_T1.1", "GCA_T2.1"]
        assert [r.asm_acc for r in backwards] == [r.asm_acc for r in forwards]

    def test_ani_still_dominates_the_tie_breaker(self):
        isolates = {"GCA_T1.1": iso("PDS1", "T1"), "GCA_T2.1": iso("PDS1", "T2")}
        hits = [AniHit("GCA_T2.1", 100.0, 90.0, 90.0),
                AniHit("GCA_T1.1", 99.0, 99.0, 99.0)]
        assert [r.asm_acc for r in rank([hits], isolates)] == ["GCA_T2.1",
                                                               "GCA_T1.1"]
