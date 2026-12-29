"""Pooling relatives from more than one source."""

from __future__ import annotations

import argparse
from pathlib import Path

import requests

from inspector_clusteau import quality, sources
from inspector_clusteau.models import Isolate, Relative
from inspector_clusteau.sources import Neighbour, SourceResult


def neighbour(name: str, ani: float, *, source: str = "atb",
              biosample: str = "", asm: str = "", af: float = 0.0,
              fasta: Path = Path("/tmp/x.fna"),
              stats: quality.Quality | None = None) -> Neighbour:
    return Neighbour(
        relative=Relative(
            isolate=Isolate(pds_acc="", target_acc=name,
                            biosample_acc=biosample, asm_acc=asm or name),
            ani=ani, af_ref=0.0, af_query=af, stage=source, source=source),
        fasta=fasta, stats=stats)


class TestNeighbour:
    """The one shape every source reduces its answer to."""

    def test_name_is_the_key_the_run_uses(self):
        assert neighbour("SAMN1", 99.0).name == "SAMN1"

    def test_published_statistics_are_preferred(self):
        stats = quality.Quality(accession="x", contigs=900, n50=200_000,
                                length=5_000_000)
        caveat = neighbour("x", 99.0, stats=stats).fragmented(
            min_n50=60_000, max_contigs=150)
        assert "900 contigs" in caveat

    def test_fasta_is_measured_when_the_source_has_none(self, tmp_path):
        fasta = tmp_path / "g.fna"
        fasta.write_text(">c1\n" + "ACGT" * 10 + "\n")
        caveat = neighbour("g", 99.0, fasta=fasta).fragmented(
            min_n50=60_000, max_contigs=150)
        assert "N50" in caveat


class TestMerge:
    """Several sources' answers as one ranking."""

    def test_everything_is_pooled_best_first(self):
        pooled = sources.merge([
            SourceResult([neighbour("a", 98.0), neighbour("b", 99.5)]),
            SourceResult([neighbour("c", 99.9, source="local")])])
        assert [n.name for n in pooled] == ["c", "b", "a"]

    def test_tie_is_broken_by_alignment_then_accession(self):
        pooled = sources.merge([SourceResult([
            neighbour("x", 99.9, asm="GCA_2", af=50.0),
            neighbour("y", 99.9, asm="GCA_1", af=90.0),
            neighbour("z", 99.9, asm="GCA_0", af=50.0)])])
        assert [n.name for n in pooled] == ["y", "z", "x"]

    def test_order_of_the_input_does_not_decide_the_output(self):
        made = [neighbour("a", 99.0), neighbour("b", 99.0, asm="GCA_9"),
                neighbour("c", 99.5)]
        one = sources.merge([SourceResult(list(made))])
        other = sources.merge([SourceResult(list(reversed(made)))])
        assert [n.name for n in one] == [n.name for n in other]

    def test_genome_in_two_databases_is_kept_once(self):
        # PD and ATB both key on a BioSample, so the overlap is visible.
        pooled = sources.merge([
            SourceResult([neighbour("PDT1", 99.9, source="pd",
                                    biosample="SAMN7", asm="GCA_1")]),
            SourceResult([neighbour("SAMN7", 99.9, source="atb",
                                    biosample="SAMN7")])])
        assert [n.name for n in pooled] == ["PDT1"]

    def test_first_source_asked_keeps_the_duplicate(self):
        pooled = sources.merge([
            SourceResult([neighbour("SAMN7", 99.9, source="atb",
                                    biosample="SAMN7")]),
            SourceResult([neighbour("PDT1", 99.9, source="pd",
                                    biosample="SAMN7", asm="GCA_1")])])
        assert [n.source for n in pooled] == ["atb"]

    def test_local_copy_cannot_be_recognised_so_it_is_kept(self):
        # Nothing in a file name says which database genome it is.
        pooled = sources.merge([
            SourceResult([neighbour("SAMN7", 99.9, source="atb",
                                    biosample="SAMN7")]),
            SourceResult([neighbour("my_isolate", 99.9, source="local")])])
        assert len(pooled) == 2

    def test_nothing_found_is_not_an_error_here(self):
        assert sources.merge([SourceResult([])]) == []


class TestBuild:
    """Which sources a --source list asks, and in what order."""

    def test_sources_are_asked_in_a_fixed_order(self, tmp_path):
        made = sources.build(_args(tmp_path, "local", "pd"),
                             requests.Session())
        assert [s.name for s in made] == ["pd", "local"]

    def test_only_what_was_asked_for_is_built(self, tmp_path):
        made = sources.build(_args(tmp_path, "atb"), requests.Session())
        assert [s.name for s in made] == ["atb"]

    def test_each_source_names_itself_and_what_it_holds(self, tmp_path):
        made = sources.build(_args(tmp_path, "pd", "atb", "local"),
                             requests.Session())
        assert [s.title for s in made] == [
            "Pathogen Detection", "AllTheBacteria", "Local"]
        assert [s.population for s in made] == [
            "Klebsiella", "all bacteria", "a local collection"]


class TestAtbMetadata:
    """ATB's columns under the field names the report reads."""

    def test_country_becomes_the_location_field(self):
        assert sources.atb_row({"country": "Peru"})["geo_loc_name"] == "Peru"

    def test_missing_column_is_empty_not_absent(self):
        row = sources.atb_row({})
        assert row["collection_date"] == ""
        assert set(row) >= {"scientific_name", "epi_type", "host_disease"}

    def test_statistics_fall_back_to_the_sketch_n50(self):
        stats = sources.atb_quality("SAMN1", {"number": "12"}, 50_000)
        assert (stats.contigs, stats.n50) == (12, 50_000)

    def test_published_n50_wins(self):
        stats = sources.atb_quality("SAMN1", {"N50": "123456"}, 50_000)
        assert stats.n50 == 123456

    def test_unparsable_number_is_not_fatal(self):
        stats = sources.atb_quality("SAMN1", {"number": "lots"})
        assert stats.contigs == 0


def _args(tmp_path: Path, *source: str) -> argparse.Namespace:
    """The options a source reads, as `cli.check_arguments` leaves them."""
    return argparse.Namespace(
        source=list(source), element_types=["AMR"], cache=tmp_path, seed=0,
        genomes=[tmp_path], top=10, threads=2, exclude=set(), min_ani=0.0,
        min_af=15.0, skani_preset=None, skani_memory=4.0, show_all=False,
        afp_db=None, pd_group="Klebsiella", pd_max_candidates=None,
        pd_rep_strategy="largest", pd_expand_clusters=3,
        pd_max_expand=600, pd_core_threshold=0.9)
