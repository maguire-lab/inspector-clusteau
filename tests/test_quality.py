"""Assembly quality, and the inconclusive verdicts it produces."""

from __future__ import annotations

import gzip
from collections import Counter

from inspector_clusteau import figure, metadata, mge, quality
from inspector_clusteau.analysis import verdicts
from inspector_clusteau.metadata import ScanResult
from inspector_clusteau.models import (
    AmrElement,
    GenomeMge,
    MgeContext,
    Replicon,
)


class TestStats:
    def test_n50_is_the_usual_definition(self):
        # 100+90+80+30 = 300; half is 150; 100+90 passes it at 90.
        assert quality._n50([100, 90, 80, 30]) == 90

    def test_n50_of_one_contig_is_its_length(self):
        assert quality._n50([500]) == 500

    def test_n50_of_nothing_is_zero(self):
        assert quality._n50([]) == 0

    def test_reads_plain_and_gzipped_fasta(self, tmp_path):
        text = ">a\n" + "A" * 100 + "\n>b\n" + "C" * 50 + "\n"
        plain = tmp_path / "x.fna"
        plain.write_text(text)
        gz = tmp_path / "y.fna.gz"
        with gzip.open(gz, "wt") as handle:
            handle.write(text)
        for path in (plain, gz):
            q = quality.from_fasta("acc", path)
            assert (q.contigs, q.length, q.n50) == (2, 150, 100)

    def test_multi_line_sequence_is_counted_whole(self, tmp_path):
        f = tmp_path / "x.fna"
        f.write_text(">a\nAAAAA\nAAAAA\n")
        assert quality.from_fasta("a", f).length == 10

    def test_reads_pd_columns(self):
        q = quality.from_metadata("GCA_1", {
            "asm_stats_n_contig": "212", "asm_stats_contig_n50": "48000",
            "asm_stats_length_bp": "5100000"})
        assert (q.contigs, q.n50, q.length) == (212, 48000, 5100000)

    def test_missing_or_null_columns_are_unknown(self):
        q = quality.from_metadata("GCA_1", {"asm_stats_n_contig": "NULL"})
        assert not q.known
        assert q.fragmented() == ""


class TestFragmented:
    def test_low_n50_is_fragmented(self):
        q = quality.Quality("a", contigs=30, n50=9_000)
        assert "N50" in q.fragmented()

    def test_too_many_contigs_is_fragmented(self):
        # N50 comfortably over the floor, so only the contig rule can fire.
        q = quality.Quality("a", contigs=900, n50=250_000)
        assert "contigs" in q.fragmented()

    def test_a_good_draft_is_not_fragmented(self):
        assert quality.Quality("a", contigs=42, n50=150_000).fragmented() == ""

    def test_a_draft_just_above_the_floor_is_trusted(self):
        # p25 of PD Campylobacter. The validation study measured 98.3%
        # association agreement at N50 60 kb, so an assembly here is
        # good enough to argue from; the old 100 kb floor refused it.
        assert quality.Quality("a", contigs=28, n50=62_000).fragmented() == ""

    def test_a_draft_below_the_measured_floor_is_flagged(self):
        # At N50 30 kb agreement falls to 94.6%, which is where the
        # floor stops trusting an absence.
        assert "N50" in quality.Quality("a", contigs=90, n50=30_000
                                        ).fragmented()

    def test_the_contig_cap_matches_the_n50_floor(self):
        # At the 60 kb floor the median assembly has 108 contigs, so a
        # cap below that would bind before the N50 rule ever did.
        assert quality.Quality("a", contigs=108, n50=62_000
                               ).fragmented() == ""
        # Past 150 both mean and worst-case agreement drop sharply.
        assert "contigs" in quality.Quality("a", contigs=200, n50=250_000
                                            ).fragmented()

    def test_a_closed_genome_is_not_fragmented(self):
        assert quality.Quality("a", contigs=1, n50=5_000_000).fragmented() == ""

    def test_thresholds_are_configurable(self):
        q = quality.Quality("a", contigs=80, n50=150_000)
        assert q.fragmented() == ""
        assert "N50" in q.fragmented(min_n50=200_000)

    def test_unknown_quality_never_blocks_a_finding(self):
        assert quality.Quality("a").fragmented() == ""


def ctx(symbol, replicon, mge_class, genome="G", near_edge=False):
    return MgeContext(genome, symbol, "c", replicon, mge_class, "", 100,
                      near_edge=near_edge)


class TestInconclusiveContext:
    def test_a_fragmented_relative_makes_a_change_inconclusive(self):
        q = {"x": ctx("x", "plasmid", "IS_Tn", "query")}
        rels = {"R1": {"x": ctx("x", "chromosome", "none", "R1")}}
        [d] = mge.compare(q, rels, {"R1": "N50 4,000 < 25,000"})
        assert d.verdict == "inconclusive"
        assert "fragmented" in d.caveat

    def test_a_gene_near_a_contig_end_makes_it_inconclusive(self):
        q = {"x": ctx("x", "unplaced", "none", "query", near_edge=True)}
        rels = {"R1": {"x": ctx("x", "plasmid", "IS_Tn", "R1")}}
        [d] = mge.compare(q, rels, {})
        assert d.verdict == "inconclusive"
        assert "contig end" in d.caveat

    def test_show_all_keeps_the_firm_verdict_but_keeps_the_caveat(self):
        q = {"x": ctx("x", "plasmid", "IS_Tn", "query")}
        rels = {"R1": {"x": ctx("x", "chromosome", "none", "R1")}}
        [d] = mge.compare(q, rels, {"R1": "N50 4,000 < 25,000"},
                          show_all=True)
        assert d.verdict == "different"
        assert "fragmented" in d.caveat

    def test_good_assemblies_give_a_firm_difference(self):
        q = {"x": ctx("x", "plasmid", "IS_Tn", "query")}
        rels = {"R1": {"x": ctx("x", "chromosome", "none", "R1")}}
        [d] = mge.compare(q, rels, {"R1": ""})
        assert d.verdict == "different"
        assert d.caveat == ""

    def test_a_matching_context_is_never_downgraded(self):
        q = {"x": ctx("x", "plasmid", "IS_Tn", "query")}
        rels = {"R1": {"x": ctx("x", "plasmid", "IS_Tn", "R1")}}
        [d] = mge.compare(q, rels, {"R1": "N50 1,000 < 25,000"})
        assert d.verdict == "same"
        assert d.caveat == ""

    def test_query_only_is_inconclusive_against_fragmented_relatives(self):
        q = {"new": ctx("new", "plasmid", "IS_Tn", "query")}
        [d] = mge.compare(q, {"R1": {}}, {"R1": "900 contigs > 500"})
        assert d.verdict == "inconclusive"


class TestContextNearEdge:
    def test_a_gene_far_from_both_ends_is_not_near_an_edge(self):
        g = GenomeMge("G", {"c1": Replicon("c1", 100_000, "chromosome", "")}, ())
        [c] = mge.contexts(g, [AmrElement(symbol="x", contig="c1",
                                          start=50_000, stop=51_000)])
        assert not c.near_edge

    def test_a_gene_against_a_contig_end_is_near_an_edge(self):
        g = GenomeMge("G", {"c1": Replicon("c1", 6_000, "unplaced", "")}, ())
        [c] = mge.contexts(g, [AmrElement(symbol="x", contig="c1",
                                          start=200, stop=1_200)])
        assert c.near_edge


class TestAmrCaveats:
    def test_a_gain_is_doubtful_when_relatives_lacking_it_are_fragmented(self):
        [v] = verdicts({"newgene"}, {"R1": {}}, 1, {"R1": "900 contigs > 500"})
        assert v.verdict == "query_unique"
        assert not v.confident
        assert "fragmented" in v.caveat

    def test_a_gain_is_firm_when_those_relatives_are_good(self):
        [v] = verdicts({"newgene"}, {"R1": {}}, 1, {"R1": ""})
        assert v.confident

    def test_a_loss_is_doubtful_when_the_query_is_fragmented(self):
        # One relative of two carries it, so this is relative_only rather
        # than the universal-in-relatives verdict.
        [v] = verdicts(set(), {"R1": {"tet(A)": "1"}, "R2": {}}, 2, {},
                       "N50 3,000 < 25,000")
        assert v.verdict == "relative_only"
        assert not v.confident
        assert "N50" in v.caveat

    def test_a_gene_in_every_relative_but_not_the_query_is_also_doubtful(self):
        [v] = verdicts(set(), {"R1": {"tet(A)": "1"}}, 1, {},
                       "N50 3,000 < 25,000")
        assert v.verdict == "absent_from_query_universal_in_relatives"
        assert not v.confident

    def test_a_shared_gene_is_firm_however_poor_the_assemblies(self):
        [v] = verdicts({"tet(A)"}, {"R1": {"tet(A)": "1"}}, 1,
                       {"R1": "900 contigs > 500"}, "N50 1,000 < 25,000")
        assert v.verdict == "shared_all"
        assert v.confident


class TestCoreElements:
    def _result(self, counts, isolates):
        return ScanResult(gene_isolates=Counter(counts), isolates=isolates)

    def test_a_near_universal_element_is_core(self):
        r = self._result({"fosA": 980, "blaKPC-2": 12}, 1000)
        assert r.core_elements(0.95) == {"fosA"}

    def test_exactly_at_the_threshold_counts_as_core(self):
        assert self._result({"x": 950}, 1000).core_elements(0.95) == {"x"}

    def test_just_below_the_threshold_does_not(self):
        assert self._result({"x": 949}, 1000).core_elements(0.95) == set()

    def test_the_threshold_is_configurable(self):
        r = self._result({"x": 600}, 1000)
        assert r.core_elements(0.95) == set()
        assert r.core_elements(0.5) == {"x"}

    def test_an_empty_group_hides_nothing(self):
        assert self._result({}, 0).core_elements(0.95) == set()

    def test_a_threshold_above_one_hides_nothing(self):
        assert self._result({"x": 1000}, 1000).core_elements(1.5) == set()


class TestScanCounts:
    def _table(self, tmp_path, rows):
        path = tmp_path / "meta.tsv"
        header = "target_acc\tAMR_genotypes\tAST_phenotypes"
        path.write_text("\n".join([header, *rows]) + "\n")
        return path

    def test_counts_each_isolate_once_per_element(self, tmp_path):
        path = self._table(tmp_path, [
            "PDT1\tfosA,blaSHV-11\tNULL",
            "PDT2\tfosA\tNULL",
            "PDT3\tfosA,tet(A)\tNULL"])
        r = metadata.scan(path, count_genes=True)
        assert r.isolates == 3
        assert r.gene_isolates["fosA"] == 3
        assert r.gene_isolates["tet(A)"] == 1
        assert r.core_elements(0.95) == {"fosA"}

    def test_qualifiers_are_stripped_before_counting(self, tmp_path):
        path = self._table(tmp_path, [
            "PDT1\tgyrA_S83I=POINT\tNULL", "PDT2\tgyrA_S83I\tNULL"])
        r = metadata.scan(path, count_genes=True)
        assert r.gene_isolates["gyrA_S83I"] == 2

    def test_counting_is_off_unless_asked(self, tmp_path):
        path = self._table(tmp_path, ["PDT1\tfosA\tNULL"])
        r = metadata.scan(path)
        assert r.gene_isolates == {}
        assert r.isolates == 1


class TestFigureUncertainty:
    """Absences in a fragmented assembly are hatched, presences are not."""

    def _ann(self, elements, is_query=False):
        return figure.TipAnnotation(label="x", elements=set(elements),
                                    is_query=is_query)

    def test_a_present_gene_is_never_in_doubt(self):
        # "Still show genes present in fragmented genomes."
        ann = self._ann({"tet(O)"})
        assert not figure._unsure("tet(O)", ann, "N50 1,000 < 100,000")

    def test_an_absence_in_a_fragmented_assembly_is_in_doubt(self):
        ann = self._ann({"tet(O)"})
        assert figure._unsure("blaOXA-61", ann, "N50 1,000 < 100,000")

    def test_an_absence_in_a_good_assembly_is_a_real_absence(self):
        ann = self._ann({"tet(O)"})
        assert not figure._unsure("blaOXA-61", ann, "")

    def test_the_cell_colour_is_unchanged_by_fragmentation(self):
        # Hatching is an overlay; the state still says what is carried.
        ann = self._ann({"tet(O)"})
        assert figure._cell_state("tet(O)", ann, set()) == figure._GAINED_I
        assert figure._cell_state("x", ann, set()) == figure._ABSENT_I
