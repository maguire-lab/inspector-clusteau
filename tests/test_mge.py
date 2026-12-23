"""Mobile-element context: parsing, plasmid rules, association, comparison."""

from __future__ import annotations

import gzip

import pytest

from inspector_clusteau import mge
from inspector_clusteau.models import (
    AmrElement,
    GenomeMge,
    MgeContext,
    Recombinase,
    Replicon,
)


def recombinase(contig="c1", start=1000, stop=2000, *, subfamily="ser_ce",
                mge_class="Conjugative_element", score=200.0):
    return Recombinase(protein=f"{contig}_1", contig=contig, start=start,
                       stop=stop, model="c2_n1ser", subfamily=subfamily,
                       mge_class=mge_class, score=score)


def element(symbol="blaKPC-2", contig="c1", start=5000, stop=6000):
    return AmrElement(symbol=symbol, contig=contig, start=start, stop=stop)


class TestProdigalDeflines:
    def test_coordinates_and_contig_come_off_the_defline(self, tmp_path):
        faa = tmp_path / "p.faa"
        faa.write_text(
            ">NC_1.1_7 # 341 # 1180 # 1 # ID=1_7;partial=00\nMKV\n"
            ">NC_1.1_8 # 1200 # 1400 # -1 # ID=1_8;partial=00\nMKV\n")
        found = mge._proteins(faa)
        assert found["NC_1.1_7"] == ("NC_1.1", 341, 1180)
        assert found["NC_1.1_8"] == ("NC_1.1", 1200, 1400)

    def test_contig_with_underscores_keeps_its_name(self, tmp_path):
        faa = tmp_path / "p.faa"
        faa.write_text(">contig_name_2 # 1 # 90 # 1 # ID=1_2\nM\n")
        assert mge._proteins(faa)["contig_name_2"][0] == "contig_name"


class TestContigs:
    def test_reads_lengths_from_plain_and_gzipped_fasta(self, tmp_path):
        text = ">c1 some description\nACGTACGTAC\nACGT\n>c2 other\nAC\n"
        plain = tmp_path / "a.fna"
        plain.write_text(text)
        gz = tmp_path / "b.fna.gz"
        with gzip.open(gz, "wt") as handle:
            handle.write(text)
        for path in (plain, gz):
            found = mge._contigs(path)
            assert found["c1"][0] == 14
            assert found["c2"][0] == 2
            assert found["c1"][1].startswith("c1 some description")


class TestReplicons:
    def test_defline_naming_a_plasmid_is_taken_as_fact(self, tmp_path):
        f = tmp_path / "a.fna"
        f.write_text(">p1 Klebsiella plasmid pKPHS1, complete sequence\nAC\n")
        found = mge.replicons(f, [])
        assert found["p1"].kind == "plasmid"
        assert found["p1"].basis == "defline"

    def test_complete_chromosome_is_recognised(self, tmp_path):
        f = tmp_path / "a.fna"
        f.write_text(">c1 Klebsiella chromosome, complete genome\nAC\n")
        assert mge.replicons(f, [])["c1"].kind == "chromosome"

    def test_short_contig_with_a_relaxase_is_plasmid_like(self, tmp_path):
        f = tmp_path / "a.fna"
        f.write_text(">c1 contig, whole genome shotgun sequence\n" + "A" * 500 + "\n")
        found = mge.replicons(f, [recombinase(contig="c1", subfamily="huh_y2")])
        assert found["c1"].kind == "plasmid-like"
        assert found["c1"].basis == "mobility gene"

    def test_a_transposase_alone_does_not_make_a_plasmid(self, tmp_path):
        f = tmp_path / "a.fna"
        f.write_text(">c1 contig\n" + "A" * 500 + "\n")
        found = mge.replicons(f, [recombinase(contig="c1", subfamily="ser_tn")])
        assert found["c1"].kind == "unplaced"

    def test_a_chromosome_sized_contig_is_never_plasmid_like(self, tmp_path):
        f = tmp_path / "a.fna"
        f.write_text(">c1 contig\n" + "A" * (mge.MAX_PLASMID_BP + 10) + "\n")
        found = mge.replicons(f, [recombinase(contig="c1", subfamily="huh_y2")])
        assert found["c1"].kind == "chromosome"
        assert found["c1"].basis == "length"

    def test_length_beats_a_defline_that_never_says_chromosome(self, tmp_path):
        # Real chromosomes are worded "complete sequence" as often as
        # "complete genome"; length is what settles it.
        f = tmp_path / "a.fna"
        f.write_text(">c1 Klebsiella pneumoniae MGH 78578, complete sequence\n"
                     + "A" * (mge.MAX_PLASMID_BP + 10) + "\n")
        assert mge.replicons(f, [])["c1"].kind == "chromosome"


def genome(recombinases=(), kind="plasmid", name="c1"):
    return GenomeMge(accession="G1",
                     replicons={name: Replicon(name, 5000, kind, "defline")},
                     recombinases=tuple(recombinases))


class TestContexts:
    def test_nearest_recombinase_within_the_window_wins(self):
        g = genome([recombinase(start=100, stop=900),
                    recombinase(start=6500, stop=7000, subfamily="ser_tn",
                                mge_class="IS_Tn")])
        [ctx] = mge.contexts(g, [element(start=5000, stop=6000)])
        assert ctx.mge_class == "IS_Tn"
        assert ctx.distance == 500

    def test_a_recombinase_beyond_the_window_is_not_context(self):
        g = genome([recombinase(start=90_000, stop=91_000)])
        [ctx] = mge.contexts(g, [element()], window=10_000)
        assert ctx.mge_class == "none"
        assert ctx.distance == -1

    def test_overlapping_recombinase_is_distance_zero(self):
        g = genome([recombinase(start=5500, stop=5600)])
        [ctx] = mge.contexts(g, [element(start=5000, stop=6000)])
        assert ctx.distance == 0

    def test_a_recombinase_on_another_contig_is_ignored(self):
        g = genome([recombinase(contig="other", start=5100, stop=5200)])
        [ctx] = mge.contexts(g, [element(contig="c1")])
        assert ctx.mge_class == "none"

    def test_replicon_is_carried_through(self):
        [ctx] = mge.contexts(genome(kind="plasmid"), [element()])
        assert ctx.replicon == "plasmid"
        assert ctx.label == "plasmid/none"

    def test_a_gene_on_an_unknown_contig_is_unplaced(self):
        [ctx] = mge.contexts(genome(), [element(contig="missing")])
        assert ctx.replicon == "unplaced"


class TestPerSymbol:
    def test_the_most_mobile_copy_speaks_for_the_genome(self):
        chromosomal = MgeContext("G", "tet(A)", "c1", "chromosome", "none", "", -1)
        plasmid = MgeContext("G", "tet(A)", "p1", "plasmid", "IS_Tn", "ser_tn", 40)
        assert mge.per_symbol([chromosomal, plasmid])["tet(A)"] is plasmid
        assert mge.per_symbol([plasmid, chromosomal])["tet(A)"] is plasmid

    def test_closer_wins_when_the_replicon_matches(self):
        far = MgeContext("G", "x", "p1", "plasmid", "IS_Tn", "ser_tn", 9000)
        near = MgeContext("G", "x", "p1", "plasmid", "IS_Tn", "ser_tn", 10)
        assert mge.per_symbol([far, near])["x"] is near


def context(symbol, replicon, mge_class, genome_name="G"):
    return MgeContext(genome_name, symbol, "c", replicon, mge_class, "", 100)


class TestCompare:
    def test_same_context_is_not_flagged(self):
        q = {"tet(A)": context("tet(A)", "plasmid", "IS_Tn")}
        rels = {f"R{i}": {"tet(A)": context("tet(A)", "plasmid", "IS_Tn")}
                for i in range(3)}
        [d] = mge.compare(q, rels)
        assert d.verdict == "same"
        assert d.relatives_with_gene == 3

    def test_moving_onto_a_plasmid_is_flagged(self):
        q = {"blaKPC-2": context("blaKPC-2", "plasmid", "Conjugative_element")}
        rels = {f"R{i}": {"blaKPC-2": context("blaKPC-2", "chromosome", "none")}
                for i in range(4)}
        [d] = mge.compare(q, rels)
        assert d.verdict == "different"
        assert "plasmid" in d.note
        assert d.relative_contexts == "chromosome/none x4"

    def test_losing_a_plasmid_context_is_flagged(self):
        q = {"x": context("x", "chromosome", "none")}
        rels = {"R1": {"x": context("x", "plasmid", "IS_Tn")}}
        [d] = mge.compare(q, rels)
        assert d.verdict == "different"
        assert "off a plasmid" in d.note

    def test_the_modal_relative_context_is_the_comparator(self):
        q = {"x": context("x", "plasmid", "IS_Tn")}
        rels = {"R1": {"x": context("x", "plasmid", "IS_Tn")},
                "R2": {"x": context("x", "plasmid", "IS_Tn")},
                "R3": {"x": context("x", "chromosome", "none")}}
        [d] = mge.compare(q, rels)
        assert d.verdict == "same"
        assert d.relative_contexts.startswith("plasmid/IS_Tn x2")

    def test_draft_relatives_do_not_fake_a_move_for_chromosomal_genes(self):
        # A complete query calls its chromosome "chromosome"; a draft
        # relative can only say "unplaced". Both mean not-on-a-plasmid, so
        # an intrinsic gene like fosA must not be flagged as having moved.
        q = {"fosA": context("fosA", "chromosome", "none")}
        rels = {f"R{i}": {"fosA": context("fosA", "unplaced", "none")}
                for i in range(3)}
        [d] = mge.compare(q, rels)
        assert d.verdict == "same"

    def test_plasmid_like_counts_as_a_plasmid(self):
        q = {"x": context("x", "plasmid-like", "IS_Tn")}
        rels = {"R1": {"x": context("x", "plasmid", "IS_Tn")}}
        assert mge.compare(q, rels)[0].verdict == "same"

    def test_a_gene_no_relative_carries_cannot_be_compared(self):
        q = {"newgene": context("newgene", "plasmid", "IS_Tn")}
        [d] = mge.compare(q, {"R1": {"other": context("other", "chromosome",
                                                      "none")}})
        assert d.verdict == "query only"
        assert d.relatives_with_gene == 0
        assert d.relatives_compared == 1

    def test_no_query_genes_gives_no_rows(self):
        assert mge.compare({}, {"R1": {}}) == []


class TestProfiles:
    def test_a_download_that_fails_its_checksum_is_refused(self, tmp_path,
                                                           monkeypatch):
        def fake_download(session, url, dest):
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(b"not the proMGE archive")
            return dest

        monkeypatch.setattr(mge, "download", fake_download)
        with pytest.raises(mge.ExternalToolError, match="published MD5"):
            mge.profiles(object(), tmp_path)
        assert not (tmp_path / "promge" / "hmms.tgz").exists()

    def test_cutoffs_are_read_from_the_cached_profiles(self, tmp_path):
        home = tmp_path / "promge"
        home.mkdir()
        (home / "promge.hmm").write_text(
            "HMMER3/f\nNAME  huh_y2\nLENG  386\nGA    50.42 50.42\n//\n"
            "HMMER3/f\nNAME  c2_n1ser\nLENG  189\nGA    106.90 106.90\n//\n")
        prof = mge.profiles(object(), tmp_path)
        assert prof.cutoffs == {"huh_y2": 50.42, "c2_n1ser": 106.90}


class TestSubfamilyMap:
    def test_every_profile_proMGE_ships_is_mapped(self):
        assert set(mge.SUBFAMILIES) == {
            "huh_y1", "huh_y2", "c1_n1ser", "c2_n1ser", "c3_n1ser",
            "Casposons"}

    def test_relaxases_and_conjugative_recombinases_mark_plasmids(self):
        assert set(mge._PLASMID_MARKERS) == {"huh_y1", "huh_y2", "ser_ce"}


def hit(contig, subfamily, start=100):
    return Recombinase(protein=f"{contig}_1", contig=contig, start=start,
                       stop=start + 500, model="m", subfamily=subfamily,
                       mge_class="IS_Tn", score=99.0)


class TestNovelSubfamilies:
    def test_a_subfamily_no_relative_has_is_novel(self):
        q = GenomeMge("query", {}, (hit("c1", "ser_ce"), hit("c2", "huh_y2")))
        r = GenomeMge("R1", {}, (hit("x", "huh_y2"),))
        assert mge.novel_subfamilies(q, [r]) == {"ser_ce"}

    def test_nothing_is_novel_when_relatives_share_everything(self):
        q = GenomeMge("query", {}, (hit("c1", "ser_ce"),))
        r = GenomeMge("R1", {}, (hit("x", "ser_ce"),))
        assert mge.novel_subfamilies(q, [r]) == set()

    def test_with_no_relatives_everything_is_novel(self):
        q = GenomeMge("query", {}, (hit("c1", "ser_ce"),))
        assert mge.novel_subfamilies(q, []) == {"ser_ce"}


class TestContigsOfInterest:
    def test_gained_genes_and_novel_recombinases_stay_apart(self):
        q = GenomeMge("query", {}, (hit("c2", "ser_ce"), hit("c3", "huh_y1")))
        contexts = {"blaKPC-2": MgeContext("query", "blaKPC-2", "c1",
                                           "plasmid", "none", "", -1)}
        gained, novel = mge.contigs_of_interest(
            q, ["blaKPC-2"], contexts, {"ser_ce"})
        assert gained == {"c1": ["blaKPC-2"]}
        assert novel == {"c2": ["ser_ce"]}

    def test_a_gained_gene_with_no_context_is_skipped(self):
        q = GenomeMge("query", {}, ())
        gained, _ = mge.contigs_of_interest(q, ["ghost"], {}, set())
        assert gained == {}

    def test_several_gained_genes_on_one_contig_are_grouped(self):
        contexts = {s: MgeContext("query", s, "c1", "plasmid", "none", "", -1)
                    for s in ("sul1", "aadA2")}
        gained, _ = mge.contigs_of_interest(
            GenomeMge("query", {}, ()), ["sul1", "aadA2"], contexts, set())
        assert gained == {"c1": ["aadA2", "sul1"]}


class TestWriteContigs:
    def test_only_the_named_contigs_are_written_with_their_reason(self,
                                                                  tmp_path):
        fasta = tmp_path / "q.fna"
        fasta.write_text(">c1 desc\nAAAA\n>c2 desc\nCCCC\n>c3\nGGGG\n")
        dest = tmp_path / "out.fna"
        n = mge.write_contigs(fasta, {"c1": ["blaKPC-2"], "c3": ["sul1"]},
                              dest, "gained_amr")
        assert n == 2
        text = dest.read_text()
        assert ">c1 gained_amr=blaKPC-2" in text
        assert ">c3 gained_amr=sul1" in text
        assert "c2" not in text
        assert "CCCC" not in text
        assert "AAAA" in text and "GGGG" in text

    def test_nothing_wanted_writes_no_file_at_all(self, tmp_path):
        fasta = tmp_path / "q.fna"
        fasta.write_text(">c1\nAAAA\n")
        dest = tmp_path / "out.fna"
        assert mge.write_contigs(fasta, {}, dest, "x") == 0
        assert not dest.exists()

    def test_gzipped_assemblies_are_read(self, tmp_path):
        fasta = tmp_path / "q.fna.gz"
        with gzip.open(fasta, "wt") as handle:
            handle.write(">c1 d\nAAAA\n>c2\nCCCC\n")
        dest = tmp_path / "out.fna"
        assert mge.write_contigs(fasta, {"c2": ["x"]}, dest, "r") == 1
        assert "CCCC" in dest.read_text()

    def test_multi_line_sequence_is_kept_whole(self, tmp_path):
        fasta = tmp_path / "q.fna"
        fasta.write_text(">c1\nAAAA\nTTTT\n>c2\nGGGG\n")
        dest = tmp_path / "out.fna"
        mge.write_contigs(fasta, {"c1": ["x"]}, dest, "r")
        assert dest.read_text() == ">c1 r=x\nAAAA\nTTTT\n"


def located(symbol, contig, start, genome="G"):
    return MgeContext(genome, symbol, contig, "plasmid", "none", "", -1,
                      start=start)


class TestSharedContigs:
    def test_only_contigs_with_more_than_one_gene_are_returned(self):
        found = {"a": located("a", "c1", 10), "b": located("b", "c1", 90),
                 "c": located("c", "c2", 10)}
        assert mge.shared_contigs(found) == {"c1": ["a", "b"]}

    def test_genes_without_a_contig_are_ignored(self):
        found = {"a": located("a", "", 0), "b": located("b", "", 0)}
        assert mge.shared_contigs(found) == {}


class TestOrderColumns:
    def test_genes_sharing_a_contig_become_adjacent(self):
        cols = ["aadA2", "blaKPC-2", "sul1", "tet(A)"]
        ctx = {"G": {"aadA2": located("aadA2", "c1", 500),
                     "sul1": located("sul1", "c1", 100),
                     "blaKPC-2": located("blaKPC-2", "c2", 10),
                     "tet(A)": located("tet(A)", "c3", 10)}}
        order = mge.order_columns(cols, ctx)
        assert abs(order.index("sul1") - order.index("aadA2")) == 1

    def test_a_block_follows_order_along_the_contig(self):
        cols = ["aadA2", "sul1"]
        ctx = {"G": {"aadA2": located("aadA2", "c1", 900),
                     "sul1": located("sul1", "c1", 100)}}
        assert mge.order_columns(cols, ctx) == ["sul1", "aadA2"]

    def test_one_genome_anchors_the_order_not_an_average(self):
        # Coordinates in different assemblies describe different contigs.
        # The query holds all three, so its order along p1 is the one used;
        # R1's unrelated numbering must not reshuffle them.
        cols = ["aadA2", "qacEdelta1", "sul1"]
        ctx = {"query": {"sul1": located("sul1", "p1", 1000),
                         "qacEdelta1": located("qacEdelta1", "p1", 1800),
                         "aadA2": located("aadA2", "p1", 2600)},
               "R1": {"sul1": located("sul1", "x1", 10),
                      "aadA2": located("aadA2", "x1", 900)}}
        assert mge.order_columns(cols, ctx) == [
            "sul1", "qacEdelta1", "aadA2"]

    def test_the_query_anchors_a_tie(self):
        cols = ["a", "b"]
        ctx = {"R1": {"a": located("a", "x", 900),
                      "b": located("b", "x", 100)},
               "query": {"a": located("a", "p", 100),
                         "b": located("b", "p", 900)}}
        assert mge.order_columns(cols, ctx) == ["a", "b"]

    def test_a_gene_missing_from_the_anchor_goes_after(self):
        cols = ["a", "b", "c"]
        ctx = {"query": {"a": located("a", "p", 900),
                         "c": located("c", "p", 100)},
               "R1": {"a": located("a", "x", 1), "b": located("b", "x", 2)}}
        order = mge.order_columns(cols, ctx)
        assert order.index("c") < order.index("a") < order.index("b")

    def test_a_block_sits_where_its_leftmost_member_sat(self):
        cols = ["aaa", "bbb", "ccc", "ddd"]
        ctx = {"G": {"bbb": located("bbb", "c1", 10),
                     "ddd": located("ddd", "c1", 20)}}
        assert mge.order_columns(cols, ctx) == ["aaa", "bbb", "ddd", "ccc"]

    def test_co_location_in_any_genome_groups_the_pair(self):
        cols = ["aaa", "bbb", "ccc"]
        ctx = {"G1": {"aaa": located("aaa", "c1", 10),
                      "ccc": located("ccc", "c9", 10)},
               "G2": {"aaa": located("aaa", "x", 10),
                      "ccc": located("ccc", "x", 20)}}
        order = mge.order_columns(cols, ctx)
        assert abs(order.index("aaa") - order.index("ccc")) == 1

    def test_grouping_is_transitive_across_genomes(self):
        # a+b together in one genome, b+c in another: all three form a block.
        cols = ["a", "b", "c", "z"]
        ctx = {"G1": {"a": located("a", "p", 10), "b": located("b", "p", 20)},
               "G2": {"b": located("b", "q", 10), "c": located("c", "q", 20)}}
        order = mge.order_columns(cols, ctx)
        assert order[:3] == ["a", "b", "c"]

    def test_every_column_survives_exactly_once(self):
        cols = ["a", "b", "c", "d", "e"]
        ctx = {"G": {"a": located("a", "c1", 5), "e": located("e", "c1", 1)}}
        order = mge.order_columns(cols, ctx)
        assert sorted(order) == sorted(cols)
        assert len(order) == len(cols)

    def test_no_contexts_leaves_the_order_alone(self):
        cols = ["c", "a", "b"]
        assert mge.order_columns(cols, {}) == cols

    def test_a_context_for_an_unknown_symbol_is_ignored(self):
        cols = ["a"]
        ctx = {"G": {"ghost": located("ghost", "c1", 1),
                     "a": located("a", "c1", 2)}}
        assert mge.order_columns(cols, ctx) == ["a"]


class TestMgeTypes:
    """proMGE's recombinase subfamily -> MGE type associations."""

    def test_a_single_type_subfamily(self):
        assert mge.mge_types("ser_tn") == ("IS_Tn",)

    def test_a_shared_subfamily_keeps_both_possibilities(self):
        # proMGE separates CE from mobility island by conjugation
        # machinery in the neighbourhood, which this tool does not seek.
        assert mge.mge_types("ser_ce") == ("Conjugative_element",
                                           "Mobility_island")
        assert mge.mge_types("ser_lsr") == ("Phage", "Phage_like")

    def test_the_comparison_class_is_the_first_type(self):
        # SUBFAMILIES carries the class that genome comparisons key on; it
        # must be one of the types the subfamily is associated with.
        for subfamily, mge_class in mge.SUBFAMILIES.values():
            types = mge.mge_types(subfamily)
            assert types, f"{subfamily} has no MGE types"
            assert mge_class == types[0]

    def test_an_unknown_subfamily_has_no_types(self):
        assert mge.mge_types("not_a_subfamily") == ()


class TestCellular:
    """Host recombinases are not mobile-element evidence."""

    def test_none_of_the_shipped_profiles_is_cellular(self):
        for subfamily, _ in mge.SUBFAMILIES.values():
            assert not mge.is_cellular(subfamily)

    def test_a_cellular_subfamily_is_recognised(self, monkeypatch):
        monkeypatch.setitem(mge.SUBFAMILY_TYPES, "xer", (mge.CELLULAR,))
        assert mge.is_cellular("xer")

    def test_an_unknown_subfamily_is_not_called_cellular(self):
        # No information is not the same as "host function".
        assert not mge.is_cellular("not_a_subfamily")


class TestRecombinaseIdentity:
    """Genes on one element are grouped by the recombinase beside them."""

    def _hit(self, protein, contig, start):
        return Recombinase(protein=protein, contig=contig, start=start,
                           stop=start + 300, model="c2_n1ser",
                           subfamily="ser_ce",
                           mge_class="Conjugative_element", score=200.0)

    def _element(self, symbol, contig, start):
        return AmrElement(symbol=symbol, contig=contig, start=start,
                          stop=start + 800)

    def test_the_nearest_recombinase_is_recorded(self):
        genome = GenomeMge(
            accession="G", recombinases=[self._hit("p1", "c1", 1_000)],
            replicons={"c1": Replicon(name="c1", length=200_000,
                                      kind="plasmid", basis="defline")})
        found = mge.contexts(genome, [self._element("blaKPC-2", "c1", 3_000)])
        assert found[0].recombinase == "p1"

    def test_genes_beside_different_recombinases_group_apart(self):
        genome = GenomeMge(
            accession="G",
            recombinases=[self._hit("p1", "c1", 1_000),
                          self._hit("p2", "c1", 90_000)],
            replicons={"c1": Replicon(name="c1", length=200_000,
                                      kind="plasmid", basis="defline")})
        found = mge.contexts(genome, [self._element("a", "c1", 3_000),
                                      self._element("b", "c1", 4_000),
                                      self._element("c", "c1", 92_000)])
        by_symbol = {c.symbol: c.recombinase for c in found}
        assert by_symbol["a"] == by_symbol["b"] == "p1"
        assert by_symbol["c"] == "p2"

    def test_no_recombinase_in_range_leaves_it_empty(self):
        genome = GenomeMge(
            accession="G", recombinases=[self._hit("p1", "c1", 1_000)],
            replicons={"c1": Replicon(name="c1", length=500_000,
                                      kind="plasmid", basis="defline")})
        found = mge.contexts(genome, [self._element("far", "c1", 400_000)])
        assert found[0].recombinase == ""

    def test_association_is_plasmid_and_class(self):
        genome = GenomeMge(
            accession="G", recombinases=[self._hit("p1", "c1", 1_000)],
            replicons={"c1": Replicon(name="c1", length=200_000,
                                      kind="plasmid", basis="defline")})
        found = mge.contexts(genome, [self._element("a", "c1", 3_000)])
        assert mge.association(found[0]) == (True, "Conjugative_element")
