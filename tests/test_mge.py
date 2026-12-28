"""Mobile-element context: parsing, plasmid rules, association, comparison."""

from __future__ import annotations

import functools
import gzip
import hashlib
import io
from pathlib import Path

import pyhmmer
import pytest

from inspector_clusteau import mge
from inspector_clusteau.models import (
    AmrElement,
    GenomeMge,
    Marker,
    MgeContext,
    Recombinase,
    Replicon,
)

#: IntegronFinder's intI_Cterm as published: HMMER3/b [3.0], CRLF endings,
#: and the file mge.INTI_MD5 pins. Redistributed under GPL-3, as this is.
LEGACY_INTI = Path(__file__).parent / "data" / "integron_integrase_hmmer3b.hmm"

#: A real assembly, for gene calling. Prodigal needs 20 kb to train.
GENOME = Path(__file__).parent / "data" / "camp_query.fna"

_ALPHABET = pyhmmer.easel.Alphabet.amino()


@functools.lru_cache(maxsize=1)
def _template() -> pyhmmer.plan7.HMM:
    """One real profile, built once and copied per fixture.

    The profiles are parsed by HMMER itself now, so a stub of a few
    plausible lines is no longer enough: a fixture has to be a real model.
    """
    sequences = [
        pyhmmer.easel.TextSequence(name=f"s{i}".encode(), sequence=seq)
        for i, seq in enumerate((
            "MKAVLITGASSGIGKATALEFAKRGYNVIATARRLDVLEELSKETGNLHVMQLDVTDQ",
            "MKAVLITGASSGIGKATALEFAKRGYNVIATARKLDVLEELSKETGNLHVMQLDVTDQ",
            "MKAVLVTGASSGIGKATALEFAKRGYNVIATARRLDVLEELSKDTGNLHVMQLDVTDE",
        ))
    ]
    msa = pyhmmer.easel.TextMSA(name=b"fixture",
                                sequences=sequences).digitize(_ALPHABET)
    builder = pyhmmer.plan7.Builder(_ALPHABET)
    hmm, _, _ = builder.build_msa(msa, pyhmmer.plan7.Background(_ALPHABET))
    return hmm


def write_profile(path, name, cutoff=None, *, line_ending=b"\n",
                  final_newline=True):
    """Write a real HMM named `name`, with `cutoff` as its GA threshold.

    `cutoff` left out writes a profile with no GA line at all, which is
    what a profile the search cannot threshold looks like.
    """
    hmm = _template().copy()
    hmm.name = name.encode()
    if cutoff is not None:
        hmm.cutoffs.gathering = (cutoff, cutoff)
    blob = io.BytesIO()
    hmm.write(blob)
    written = blob.getvalue()
    if line_ending != b"\n":
        written = written.replace(b"\n", line_ending)
    if not final_newline:
        written = written.rstrip(b"\r\n")
    path.write_bytes(written)
    return path


def recombinase(contig="c1", start=1000, stop=2000, *, subfamily="ser_ce",
                mge_class="Conjugative_element", score=200.0, model=None,
                protein=None):
    return Recombinase(
        protein=protein or f"{contig}_{start}", contig=contig, start=start,
        stop=stop, model=model or "c2_n1ser", subfamily=subfamily,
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

    def test_transposase_alone_does_not_make_a_plasmid(self, tmp_path):
        f = tmp_path / "a.fna"
        f.write_text(">c1 contig\n" + "A" * 500 + "\n")
        found = mge.replicons(f, [recombinase(contig="c1", subfamily="ser_tn")])
        assert found["c1"].kind == "unplaced"

    def test_chromosome_sized_contig_is_never_plasmid_like(self, tmp_path):
        f = tmp_path / "a.fna"
        f.write_text(">c1 contig\n" + "A" * (mge.MAX_PLASMID_BP + 10) + "\n")
        found = mge.replicons(f, [recombinase(contig="c1", subfamily="huh_y2")])
        assert found["c1"].kind == "chromosome"
        assert found["c1"].basis == "length"

    def test_length_beats_a_silent_defline(self, tmp_path):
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
        # Both are conjugative-element recombinases, so neither is subject
        # to the flanking rule and the nearer one simply wins.
        g = genome([recombinase(start=100, stop=900),
                    recombinase(start=6500, stop=7000,
                                mge_class="Phage")])
        [ctx] = mge.contexts(g, [element(start=5000, stop=6000)])
        assert ctx.mge_class == "Phage"
        assert ctx.distance == 500
        assert ctx.distance == 500

    def test_recombinase_beyond_the_window_is_not_context(self):
        g = genome([recombinase(start=90_000, stop=91_000)])
        [ctx] = mge.contexts(g, [element()], window=10_000)
        assert ctx.mge_class == "none"
        assert ctx.distance == -1

    def test_overlapping_recombinase_is_distance_zero(self):
        g = genome([recombinase(start=5500, stop=5600)])
        [ctx] = mge.contexts(g, [element(start=5000, stop=6000)])
        assert ctx.distance == 0

    def test_recombinase_on_another_contig_is_ignored(self):
        g = genome([recombinase(contig="other", start=5100, stop=5200)])
        [ctx] = mge.contexts(g, [element(contig="c1")])
        assert ctx.mge_class == "none"

    def test_replicon_is_carried_through(self):
        [ctx] = mge.contexts(genome(kind="plasmid"), [element()])
        assert ctx.replicon == "plasmid"
        assert ctx.label == "plasmid/none"

    def test_gene_on_an_unknown_contig_is_unplaced(self):
        [ctx] = mge.contexts(genome(), [element(contig="missing")])
        assert ctx.replicon == "unplaced"


class TestPerSymbol:
    def test_most_mobile_copy_wins(self):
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

    def test_modal_relative_context_is_the_comparator(self):
        q = {"x": context("x", "plasmid", "IS_Tn")}
        rels = {"R1": {"x": context("x", "plasmid", "IS_Tn")},
                "R2": {"x": context("x", "plasmid", "IS_Tn")},
                "R3": {"x": context("x", "chromosome", "none")}}
        [d] = mge.compare(q, rels)
        assert d.verdict == "same"
        assert d.relative_contexts.startswith("plasmid/IS_Tn x2")

    def test_draft_relatives_do_not_fake_a_move(self):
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

    def test_relative_order_does_not_decide_the_verdict(self):
        # Two relatives either way: whichever happened to be listed first
        # used to become the comparator, and with it the answer.
        q = {"x": context("x", "plasmid", "IS_Tn")}
        rels = {"R1": {"x": context("x", "plasmid", "IS_Tn")},
                "R2": {"x": context("x", "plasmid", "IS_Tn")},
                "R3": {"x": context("x", "chromosome", "Integron")},
                "R4": {"x": context("x", "chromosome", "Integron")}}
        verdicts = {mge.compare(q, dict(reversed(list(rels.items()))))[0]
                    .verdict, mge.compare(q, rels)[0].verdict}
        assert verdicts == {"same"}

    def test_tie_the_query_does_not_share_is_a_difference(self):
        q = {"x": context("x", "plasmid", "Conjugative_element")}
        rels = {"R1": {"x": context("x", "plasmid", "IS_Tn")},
                "R2": {"x": context("x", "chromosome", "Integron")}}
        [d] = mge.compare(q, rels)
        assert d.verdict == "different"

    def test_summary_lists_contexts_in_a_fixed_order(self):
        q = {"x": context("x", "plasmid", "IS_Tn")}
        rels = {"R1": {"x": context("x", "unplaced", "none")},
                "R2": {"x": context("x", "plasmid", "Integron")}}
        [one] = mge.compare(q, rels)
        [other] = mge.compare(q, dict(reversed(list(rels.items()))))
        assert one.relative_contexts == other.relative_contexts
        assert one.relative_contexts == "plasmid/Integron x1; unplaced/none x1"

    def test_gene_no_relative_carries_cannot_be_compared(self):
        q = {"newgene": context("newgene", "plasmid", "IS_Tn")}
        [d] = mge.compare(q, {"R1": {"other": context("other", "chromosome",
                                                      "none")}})
        assert d.verdict == "query only"
        assert d.relatives_with_gene == 0
        assert d.relatives_compared == 1

    def test_no_query_genes_gives_no_rows(self):
        assert mge.compare({}, {"R1": {}}) == []


class TestProfiles:
    def test_download_that_fails_its_checksum_is_refused(self, tmp_path,
                                                           monkeypatch):
        def fake_download(session, url, dest):
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(b"not the proMGE archive")
            return dest

        monkeypatch.setattr(mge, "download", fake_download)
        with pytest.raises(mge.ExternalToolError, match="published MD5"):
            mge.profiles(object(), tmp_path)
        assert not (tmp_path / "promge" / "hmms.tgz").exists()

    def test_cutoffs_are_read_from_each_profile(self, tmp_path, monkeypatch):
        # Read from the profile's own record rather than by counting GA
        # lines in a file, so nothing can shift the pairing.
        monkeypatch.setattr(mge, "_fetch_pfam", lambda session, home: None)
        monkeypatch.setattr(mge, "_fetch_inti", lambda session, home: None)
        home = tmp_path / "promge" / "hmm"
        home.mkdir(parents=True)
        write_profile(home / "a.hmm", "huh_y2", 50.42)
        write_profile(home / "b.hmm", "c2_n1ser", 106.90)
        prof = mge.profiles(object(), tmp_path)
        assert prof.cutoffs == pytest.approx({"huh_y2": 50.42,
                                              "c2_n1ser": 106.90})

    def test_added_profiles_are_searched_with_the_promge_ones(
            self, tmp_path, monkeypatch):
        monkeypatch.setattr(mge, "_fetch_inti", lambda session, home: None)

        def fake_pfam(session, home):
            write_profile(home / "PF01609.hmm", "DDE_Tnp_1", 23.0)
            write_profile(home / "PF03354.hmm", "TerL_ATPase", 21.0)

        monkeypatch.setattr(mge, "_fetch_pfam", fake_pfam)
        home = tmp_path / "promge" / "hmm"
        home.mkdir(parents=True)
        write_profile(home / "a.hmm", "huh_y2", 50.42)
        prof = mge.profiles(object(), tmp_path)
        assert prof.cutoffs == pytest.approx({"huh_y2": 50.42,
                                              "DDE_Tnp_1": 23.0,
                                              "TerL_ATPase": 21.0})
        # The marker is flagged as such; the transposase is not.
        assert prof.markers == {"TerL_ATPase"}
        assert prof.digest
        assert len(prof.paths) == 3

    def test_digest_changes_when_a_profile_is_added(self, tmp_path,
                                                        monkeypatch):
        # The digest is the search's cache key, so a set that gained a
        # profile must not read back an answer found without it.
        monkeypatch.setattr(mge, "_fetch_inti", lambda session, home: None)
        monkeypatch.setattr(mge, "_fetch_pfam", lambda session, home: None)
        home = tmp_path / "promge" / "hmm"
        home.mkdir(parents=True)
        write_profile(home / "a.hmm", "huh_y2", 50.42)
        before = mge.profiles(object(), tmp_path).digest
        write_profile(home / "b.hmm", "c2_n1ser", 106.90)
        assert mge.profiles(object(), tmp_path).digest != before

    def test_integron_model_is_stored_in_the_current_format(
            self, tmp_path, monkeypatch):
        # IntegronFinder publishes intI_Cterm as HMMER3/b [3.0], which
        # HMMER 3.4 will not read beside current models, and with CRLF
        # line endings. The real published file is the fixture, so this
        # covers the format and the line endings at once.
        published = LEGACY_INTI.read_bytes()
        assert published.startswith(b"HMMER3/b [3.0")
        assert b"\r\n" in published

        def fake_download(session, url, dest):
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(published)
            return dest

        monkeypatch.setattr(mge, "download", fake_download)
        home = tmp_path / "extra"
        home.mkdir(parents=True)
        mge._fetch_inti(object(), home)
        stored = (home / "intI.hmm").read_bytes()
        assert stored.startswith(b"HMMER3/f")
        with pyhmmer.plan7.HMMFile(io.BytesIO(stored)) as handle:
            assert [mge._profile_name(h) for h in handle] == [mge.INTI_PROFILE]

    def test_integron_model_is_pinned_by_md5(self, tmp_path, monkeypatch):
        # The fixture is the file the pinned MD5 names, unmonkeypatched.
        assert (hashlib.md5(LEGACY_INTI.read_bytes()).hexdigest()
                == mge.INTI_MD5)

    def test_integron_model_that_will_not_parse_is_skipped(
            self, tmp_path, monkeypatch):
        # Losing one profile should cost coverage, not the whole run.
        def fake_download(session, url, dest):
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(b"not an HMM")
            return dest

        monkeypatch.setattr(mge, "download", fake_download)
        monkeypatch.setattr(mge, "INTI_MD5",
                            hashlib.md5(b"not an HMM").hexdigest())
        home = tmp_path / "extra"
        home.mkdir(parents=True)
        mge._fetch_inti(object(), home)
        assert not (home / "intI.hmm").exists()
        assert not (home / "intI.hmm.part").exists()

    def test_awkward_bytes_in_a_profile(self, tmp_path,
                                                         monkeypatch):
        # These profiles were once concatenated into one file, and that
        # made two hazards out of nothing: a model with CRLF endings and
        # one with no trailing newline each produced a file HMMER refused
        # while hmmstat still read it. Each file is now parsed on its own,
        # so both load.
        monkeypatch.setattr(mge, "_fetch_pfam", lambda session, home: None)
        monkeypatch.setattr(mge, "_fetch_inti", lambda session, home: None)
        home = tmp_path / "promge" / "hmm"
        home.mkdir(parents=True)
        write_profile(home / "a.hmm", "huh_y2", 50.42, line_ending=b"\r\n")
        write_profile(home / "b.hmm", "c2_n1ser", 106.90, final_newline=False)
        prof = mge.profiles(object(), tmp_path)
        assert set(prof.cutoffs) == {"huh_y2", "c2_n1ser"}

    def test_profile_without_a_cutoff_is_refused(self, tmp_path,
                                                   monkeypatch):
        # Without a GA line the search has no threshold for that profile
        # and would report nothing from it, which is a silent blind spot.
        monkeypatch.setattr(mge, "_fetch_inti", lambda session, home: None)
        monkeypatch.setattr(
            mge, "_fetch_pfam",
            lambda session, home: write_profile(home / "x.hmm", "DDE_Tnp_1"))
        home = tmp_path / "promge" / "hmm"
        home.mkdir(parents=True)
        write_profile(home / "a.hmm", "huh_y2", 50.42)
        with pytest.raises(mge.ExternalToolError, match="gathering"):
            mge.profiles(object(), tmp_path)


class TestCallingGenes:
    def test_defline_is_prodigals_own(self, tmp_path):
        faa = tmp_path / "out.faa"
        mge._translate(GENOME, faa)
        deflines = [line for line in faa.read_text().splitlines()
                    if line.startswith(">")]
        assert deflines, "no proteins called"
        # <id> # <start> # <stop> # <strand> # ID=<seq>_<gene>;...
        assert mge._PRODIGAL_COORDS.match(deflines[0][1:])
        assert ";partial=" in deflines[0]

    def test_sequence_serial_counts_from_one(self, tmp_path):
        # pyrodigal takes it from a counter on the GeneFinder, so it
        # depends on how many sequences that finder has seen. The search
        # cache is keyed on this file's digest, so the value has to come
        # from the contig's position instead and stay put.
        faa = tmp_path / "out.faa"
        mge._translate(GENOME, faa)
        serials = {line.split("ID=")[1].split("_")[0]
                   for line in faa.read_text().splitlines()
                   if line.startswith(">")}
        contigs = len(mge._sequences(GENOME))
        assert serials == {str(i) for i in range(1, contigs + 1)}

    def test_translating_twice_gives_the_same_bytes(self, tmp_path):
        first, second = tmp_path / "a.faa", tmp_path / "b.faa"
        mge._translate(GENOME, first)
        mge._translate(GENOME, second)
        assert first.read_bytes() == second.read_bytes()

    def test_genome_too_short_to_train_on_is_reported(self, tmp_path):
        tiny = tmp_path / "tiny.fna"
        tiny.write_text(">c1\n" + "ATGC" * 100 + "\n")
        with pytest.raises(mge.ExternalToolError, match="cannot call genes"):
            mge._translate(tiny, tmp_path / "out.faa")

    def test_empty_fasta_is_reported(self, tmp_path):
        empty = tmp_path / "empty.fna"
        empty.write_text("")
        with pytest.raises(mge.ExternalToolError, match="no sequence"):
            mge._translate(empty, tmp_path / "out.faa")

    def test_contig_is_the_deflines_first_token(self, tmp_path):
        fasta = tmp_path / "x.fna"
        fasta.write_text(">c1 Escherichia coli plasmid p1\nACGT\n")
        assert mge._sequences(fasta) == [("c1", "ACGT")]


class TestSubfamilyMap:
    def test_every_profile_proMGE_ships_is_mapped(self):
        assert {"huh_y1", "huh_y2", "c1_n1ser", "c2_n1ser", "c3_n1ser",
                "Casposons"} <= set(mge.SUBFAMILIES)

    def test_every_added_profile_is_mapped_too(self):
        # A profile searched but unmapped would be reported under its raw
        # Pfam name as "Unclassified", which is how a silent gap in the
        # map would look in the output.
        added = {name for name, _ in mge.PFAM_ENZYMES.values()}
        assert added <= set(mge.SUBFAMILIES)
        assert mge.INTI_PROFILE in mge.SUBFAMILIES

    def test_markers_are_not_in_the_subfamily_map(self):
        # Markers are evidence about elements, not mobility genes, and
        # must never be reported as recombinases.
        for name, _ in mge.PFAM_MARKERS.values():
            assert name not in mge.SUBFAMILIES

    def test_relaxases_and_ce_recombinases_mark_plasmids(self):
        assert set(mge._PLASMID_MARKERS) == {"huh_y1", "huh_y2", "ser_ce"}


def hit(contig, subfamily, start=100):
    return Recombinase(protein=f"{contig}_1", contig=contig, start=start,
                       stop=start + 500, model="m", subfamily=subfamily,
                       mge_class="IS_Tn", score=99.0)


class TestNovelSubfamilies:
    def test_subfamily_no_relative_has_is_novel(self):
        q = GenomeMge("query", {}, (hit("c1", "ser_ce"), hit("c2", "huh_y2")))
        r = GenomeMge("R1", {}, (hit("x", "huh_y2"),))
        assert mge.novel_subfamilies(q, [r]) == {"ser_ce"}

    def test_nothing_novel_when_relatives_share_everything(self):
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

    def test_gained_gene_with_no_context_is_skipped(self):
        q = GenomeMge("query", {}, ())
        gained, _ = mge.contigs_of_interest(q, ["ghost"], {}, set())
        assert gained == {}

    def test_gained_genes_on_one_contig_are_grouped(self):
        contexts = {s: MgeContext("query", s, "c1", "plasmid", "none", "", -1)
                    for s in ("sul1", "aadA2")}
        gained, _ = mge.contigs_of_interest(
            GenomeMge("query", {}, ()), ["sul1", "aadA2"], contexts, set())
        assert gained == {"c1": ["aadA2", "sul1"]}


class TestWriteContigs:
    def test_named_contigs_are_written_with_their_reason(self,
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
    def test_only_multi_gene_contigs_are_returned(self):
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

    def test_block_follows_order_along_the_contig(self):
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

    def test_query_anchors_a_tie(self):
        cols = ["a", "b"]
        ctx = {"R1": {"a": located("a", "x", 900),
                      "b": located("b", "x", 100)},
               "query": {"a": located("a", "p", 100),
                         "b": located("b", "p", 900)}}
        assert mge.order_columns(cols, ctx) == ["a", "b"]

    def test_gene_missing_from_the_anchor_goes_after(self):
        cols = ["a", "b", "c"]
        ctx = {"query": {"a": located("a", "p", 900),
                         "c": located("c", "p", 100)},
               "R1": {"a": located("a", "x", 1), "b": located("b", "x", 2)}}
        order = mge.order_columns(cols, ctx)
        assert order.index("c") < order.index("a") < order.index("b")

    def test_block_sits_where_its_leftmost_member_sat(self):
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

    def test_context_for_an_unknown_symbol_is_ignored(self):
        cols = ["a"]
        ctx = {"G": {"ghost": located("ghost", "c1", 1),
                     "a": located("a", "c1", 2)}}
        assert mge.order_columns(cols, ctx) == ["a"]


class TestMgeTypes:
    """proMGE's recombinase subfamily -> MGE type associations."""

    def test_single_type_subfamily(self):
        assert mge.mge_types("ser_tn") == ("IS_Tn",)

    def test_shared_subfamily_keeps_both_possibilities(self):
        # proMGE separates CE from mobility island by conjugation
        # machinery in the neighbourhood, which this tool does not seek.
        assert mge.mge_types("ser_ce") == ("Conjugative_element",
                                           "Mobility_island")
        assert mge.mge_types("ser_lsr") == ("Phage", "Phage_like")

    def test_single_type_subfamily_is_classed_by_its_enzyme(self):
        # Where a subfamily has one possible type the enzyme settles it,
        # and that type is the class comparisons key on.
        for subfamily, mge_class in mge.SUBFAMILIES.values():
            types = mge.mge_types(subfamily)
            assert types, f"{subfamily} has no MGE types"
            if len(types) == 1:
                assert mge_class == types[0]
                assert subfamily in mge.SETTLED_BY_ENZYME

    def test_multi_type_subfamily_claims_nothing(self):
        # These are the hits V2 showed the old map got wrong; they carry
        # no type until classify() finds marker evidence for one.
        for subfamily, mge_class in mge.SUBFAMILIES.values():
            if len(mge.mge_types(subfamily)) > 1:
                assert mge_class == mge.UNRESOLVED
                assert subfamily not in mge.SETTLED_BY_ENZYME

    def test_subfamilies_needing_context_are_ambiguous(self):
        needs = {sf for sf in mge.SUBFAMILY_TYPES
                 if sf not in mge.SETTLED_BY_ENZYME}
        assert needs == {"ser_ce", "ser_lsr", "tyr_rec"}

    def test_unknown_subfamily_has_no_types(self):
        assert mge.mge_types("not_a_subfamily") == ()


class TestCellular:
    """Host recombinases are not mobile-element evidence."""

    def test_none_of_the_shipped_profiles_is_cellular(self):
        for subfamily, _ in mge.SUBFAMILIES.values():
            assert not mge.is_cellular(subfamily)

    def test_cellular_subfamily_is_recognised(self, monkeypatch):
        monkeypatch.setitem(mge.SUBFAMILY_TYPES, "xer", (mge.CELLULAR,))
        assert mge.is_cellular("xer")

    def test_unknown_subfamily_is_not_called_cellular(self):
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

    def test_nearest_recombinase_is_recorded(self):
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


def marker(contig, kind, start=100, model="TerL_ATPase"):
    return Marker(protein=f"{contig}_{start}", contig=contig, start=start,
                  stop=start + 300, model=model, kind=kind, score=100.0)


class TestTypingAnElementFromItsNeighbours:
    """classify() decides the element type from context, not the subfamily."""

    def test_self_settling_enzyme_is_left_alone(self):
        # A DDE transposase is an IS or a Tn whatever sits beside it, so
        # a phage gene in range must not relabel it.
        hits = [hit("c1", "dde_tnp", start=1000)]
        typed = mge.classify(hits, [marker("c1", "phage", start=2000)])
        assert typed[0].mge_class == "IS_Tn"
        assert typed[0].basis == "enzyme class"

    def test_conjugation_machinery_names_a_conjugative_element(self):
        hits = [hit("c1", "ser_ce", start=1000)]
        typed = mge.classify(
            hits, [marker("c1", "conjugation", start=5000,
                          model="T4SS-DNA_transf")])
        assert typed[0].mge_class == "Conjugative_element"
        assert typed[0].basis == "conjugation genes nearby"

    def test_phage_structural_genes_name_a_phage(self):
        hits = [hit("c1", "ser_lsr", start=1000)]
        typed = mge.classify(hits, [marker("c1", "phage", start=5000)])
        assert typed[0].mge_class == "Phage"
        assert typed[0].basis == "phage genes nearby"

    def test_no_marker_stays_unresolved(self):
        # The central change: the tool no longer names the subfamily's
        # usual type when nothing supports it.
        typed = mge.classify([hit("c1", "ser_ce", start=1000)], [])
        assert typed[0].mge_class == mge.UNRESOLVED
        assert typed[0].basis == "no marker in range"

    def test_marker_too_far_away_does_not_count(self):
        hits = [hit("c1", "ser_ce", start=1000)]
        far = marker("c1", "conjugation", start=1000 + mge.MARKER_WINDOW * 2)
        assert mge.classify(hits, [far])[0].mge_class == mge.UNRESOLVED

    def test_marker_on_another_contig_does_not_count(self):
        hits = [hit("c1", "ser_ce", start=1000)]
        typed = mge.classify(hits, [marker("c2", "conjugation", start=1100)])
        assert typed[0].mge_class == mge.UNRESOLVED

    def test_mixed_markers_take_the_better_supported_side(self):
        # An ICE inside a prophage region puts both in range. Picking
        # silently would hide that; the basis records the split.
        hits = [hit("c1", "tyr_rec", start=10_000)]
        markers = [marker("c1", "phage", start=11_000),
                   marker("c1", "phage", start=12_000),
                   marker("c1", "conjugation", start=13_000,
                          model="TraG_N")]
        typed = mge.classify(hits, markers)
        assert typed[0].mge_class == "Phage"
        assert typed[0].basis == "phage genes nearby (2 of 3 markers)"

    def test_tyrosine_recombinase_alone_claims_nothing(self):
        # Tyrosine recombinases serve phages, integrons and ICEs alike,
        # which is why the catalytic domain alone cannot type an element.
        typed = mge.classify([hit("c1", "tyr_rec", start=1000)], [])
        assert typed[0].mge_class == mge.UNRESOLVED

    def test_integron_integrase_needs_no_marker(self):
        # intI is integron-specific by construction, so it needs no help.
        typed = mge.classify([hit("c1", "intI", start=1000)], [])
        assert typed[0].mge_class == "Integron"
        assert typed[0].basis == "enzyme class"


class TestChoosingBetweenProfilesThatHitOneProtein:
    """A more specific model wins even when it scores lower."""

    def test_integron_model_beats_the_bare_domain(self):
        # Phage_integrase is the domain every tyrosine recombinase has, so
        # it outscores intI_Cterm on an integron integrase. Taking the
        # better score reported every integron as an unidentified
        # tyrosine recombinase.
        assert (mge.SUBFAMILY_SPECIFICITY["intI"]
                > mge.SUBFAMILY_SPECIFICITY["tyr_rec"])

    def test_family_level_call_beats_the_bare_domain(self):
        for subfamily in ("dde_tnp", "huh_y1", "ser_ce"):
            assert (mge.SUBFAMILY_SPECIFICITY.get(subfamily,
                                                  mge.DEFAULT_SPECIFICITY)
                    > mge.SUBFAMILY_SPECIFICITY["tyr_rec"])

    def test_nothing_outranks_the_integron_model(self):
        assert mge.SUBFAMILY_SPECIFICITY["intI"] > mge.DEFAULT_SPECIFICITY


def transposase(start, stop, *, contig="c1", model="DDE_Tnp_1"):
    return recombinase(contig=contig, start=start, stop=stop,
                       subfamily="dde_tnp", mge_class="IS_Tn", model=model)


class TestWhatCountsAsContext:
    """The three V9 rules: per-type windows, flanking pairs, exclusions."""

    def test_lone_transposase_beside_a_gene_is_not_context(self):
        # Present, but not the arrangement that would have moved the gene.
        g = genome([transposase(6500, 7000)])
        [ctx] = mge.contexts(g, [element(start=5000, stop=6000)])
        assert ctx.mge_class == "none"
        assert ctx.subfamily == ""

    def test_transposase_each_side_is_a_composite_transposon(self):
        g = genome([transposase(1000, 2000), transposase(6500, 7000)])
        [ctx] = mge.contexts(g, [element(start=5000, stop=6000)])
        assert ctx.mge_class == "IS_Tn"
        assert ctx.distance == 500

    def test_flanking_copies_must_be_the_same_element(self):
        # Two different IS families either side are not one transposon.
        g = genome([transposase(1000, 2000, model="DDE_Tnp_1"),
                    transposase(6500, 7000, model="DDE_Tnp_IS1")])
        [ctx] = mge.contexts(g, [element(start=5000, stop=6000)])
        assert ctx.mge_class == "none"

    def test_flanking_copy_beyond_the_is_window_does_not_pair(self):
        # 8 kb for IS/Tn, so a copy 20 kb away brackets nothing.
        g = genome([transposase(6500, 7000), transposase(27_000, 28_000)])
        [ctx] = mge.contexts(g, [element(start=5000, stop=6000)])
        assert ctx.mge_class == "none"

    def test_integron_integrase_reaches_further_than_an_is(self):
        # intI is allowed 60 kb; a transposase would be cut off at 8 kb.
        far = 50_000
        g = genome([recombinase(start=far, stop=far + 500, subfamily="intI",
                                mge_class="Integron", model="intI_Cterm")])
        [ctx] = mge.contexts(g, [element(start=5000, stop=6000)])
        assert ctx.mge_class == "Integron"

    def test_same_distance_too_far_for_a_transposase_pair(self):
        far = 50_000
        g = genome([transposase(1000, 2000), transposase(far, far + 500)])
        [ctx] = mge.contexts(g, [element(start=5000, stop=6000)])
        assert ctx.mge_class == "none"

    def test_excluded_profile_is_never_context(self):
        # rve finds real IS elements but says little about one gene, so it
        # is reported and withheld from association. A flanking pair of it
        # still does not count.
        g = genome([transposase(1000, 2000, model="rve"),
                    transposase(6500, 7000, model="rve")])
        [ctx] = mge.contexts(g, [element(start=5000, stop=6000)])
        assert ctx.mge_class == "none"

    def test_explicit_window_overrides_every_per_type_value(self):
        # A flat window, as the validation sweeps pass, applies to every
        # type, IS/Tn included -- which still need their pair.
        g = genome([transposase(1000, 2000), transposase(27_000, 28_000)])
        [ctx] = mge.contexts(g, [element(start=5000, stop=6000)],
                             window=30_000)
        assert ctx.mge_class == "IS_Tn"

    def test_flat_window_can_also_narrow_a_wide_type(self):
        far = 50_000
        g = genome([recombinase(start=far, stop=far + 500, subfamily="intI",
                                mge_class="Integron", model="intI_Cterm")])
        [ctx] = mge.contexts(g, [element(start=5000, stop=6000)],
                            window=10_000)
        assert ctx.mge_class == "none"

    def test_window_for_falls_back_to_the_default(self):
        assert mge.window_for("tyr_rec") == mge.DEFAULT_WINDOW
        assert mge.window_for("dde_tnp") == 8_000
        assert mge.window_for("intI") == 60_000
        assert mge.window_for("dde_tnp", 25_000) == 25_000
