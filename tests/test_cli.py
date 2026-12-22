"""Command-line behaviour that does not need the network."""

from __future__ import annotations

from datetime import datetime
from pathlib import Path

import pytest

from inspector_clusteau.cli import (
    _best_context,
    _outdir_for,
    _tip_detail,
    build_parser,
    default_outdir,
    query_stem,
    resolve_queries,
)
from inspector_clusteau.errors import ClusteauError


class TestDefaultOutdir:
    """The generated results directory name."""

    WHEN = datetime(2026, 1, 31, 14, 5, 22)

    @pytest.mark.parametrize("query,expected", [
        ("isolate42.fna", "20260131-140522_isolate42"),
        ("isolate42.fna.gz", "20260131-140522_isolate42"),
        ("/data/runs/K_pneu_01.fasta", "20260131-140522_K_pneu_01"),
        ("no_extension", "20260131-140522_no_extension"),
        ("UPPER.FNA.GZ", "20260131-140522_UPPER"),
        ("dotted.name.v2.fna", "20260131-140522_dotted.name.v2"),
    ])
    def test_name_is_timestamp_then_query(self, query, expected):
        assert default_outdir(Path(query), self.WHEN) == Path(expected)

    def test_has_no_directory_part(self):
        """Named after the query, but written where the user is standing."""
        out = default_outdir(Path("/elsewhere/deep/q.fna"), self.WHEN)
        assert out.parent == Path(".")

    def test_sorts_chronologically(self):
        earlier = default_outdir(Path("q.fna"), datetime(2026, 1, 31, 9, 0, 0))
        later = default_outdir(Path("q.fna"), datetime(2026, 1, 31, 17, 0, 0))
        assert str(earlier) < str(later)


class TestParserDefaults:
    def test_outdir_is_not_fixed(self):
        """A static default would make every run overwrite the last."""
        args = build_parser().parse_args(["--query", "q.fna", "--group", "G"])
        assert args.outdir is None

    def test_explicit_outdir_is_kept(self):
        args = build_parser().parse_args(
            ["--query", "q.fna", "--group", "G", "--outdir", "chosen"])
        assert args.outdir == Path("chosen")


def _args(tmp_path, *argv):
    return build_parser().parse_args(["--group", "G", *argv])


class TestResolveQueries:
    """--query and --query-list, which may be combined."""

    def test_several_query_paths(self, tmp_path):
        made = [tmp_path / f"{n}.fna" for n in ("a", "b")]
        for path in made:
            path.write_text(">x\nACGT\n")
        args = _args(tmp_path, "--query", *[str(p) for p in made])
        assert resolve_queries(args) == made

    def test_list_file_skips_blanks_and_comments(self, tmp_path):
        genome = tmp_path / "g.fna"
        genome.write_text(">x\nACGT\n")
        listing = tmp_path / "queries.txt"
        listing.write_text(f"# a comment\n\n{genome}\n   \n")
        args = _args(tmp_path, "--query-list", str(listing))
        assert resolve_queries(args) == [genome]

    def test_duplicates_are_collapsed(self, tmp_path):
        genome = tmp_path / "g.fna"
        genome.write_text(">x\nACGT\n")
        listing = tmp_path / "queries.txt"
        listing.write_text(f"{genome}\n")
        args = _args(tmp_path, "--query", str(genome),
                     "--query-list", str(listing))
        assert resolve_queries(args) == [genome]

    def test_missing_genome_is_named(self, tmp_path):
        args = _args(tmp_path, "--query", str(tmp_path / "nope.fna"))
        with pytest.raises(ClusteauError, match=r"nope\.fna"):
            resolve_queries(args)

    def test_nothing_given(self, tmp_path):
        with pytest.raises(ClusteauError, match=r"--query"):
            resolve_queries(_args(tmp_path))


class TestBatchOutdirs:
    def test_explicit_outdir_gets_one_subdir_per_query(self):
        args = build_parser().parse_args(
            ["--group", "G", "--query", "a.fna", "--outdir", "out"])
        got = _outdir_for(args, Path("a.fna"), batch=True)
        assert got == Path("out/a")

    def test_single_query_uses_outdir_as_given(self):
        args = build_parser().parse_args(
            ["--group", "G", "--query", "a.fna", "--outdir", "out"])
        assert _outdir_for(args, Path("a.fna"), batch=False) == Path("out")

    def test_without_outdir_each_query_is_timestamped(self):
        args = build_parser().parse_args(["--group", "G", "--query", "a.fna"])
        got = _outdir_for(args, Path("a.fna"), batch=True)
        assert got.name.endswith("_a") and got.name[:8].isdigit()


def test_query_stem_strips_compression():
    assert query_stem(Path("/x/isolate.fna.gz")) == "isolate"


class TestTipLabels:
    """What goes under each tip on the phylogeny."""

    def test_picks_the_field_filled_in_most_often(self):
        rows = [{"epi_type": "clinical"},
                {"isolation_source": "stool", "host_disease": "d"},
                {"isolation_source": "blood", "host_disease": "d"},
                {"isolation_source": "urine"}]
        assert _best_context(rows) == "isolation_source"

    def test_ties_prefer_the_earlier_field(self):
        rows = [{"epi_type": "clinical", "host_disease": "sepsis"}]
        assert _best_context(rows) == "epi_type"

    def test_none_when_all_are_empty(self):
        assert _best_context([{"epi_type": "", "host_disease": None}]) is None
        assert _best_context([]) is None

    def test_detail_is_year_location_and_context(self):
        row = {"collection_date": "2017-06-14", "geo_loc_name": "USA:NM",
               "epi_type": "environmental/other"}
        assert _tip_detail(row, "epi_type") == (
            "2017 \u00b7 USA:NM \u00b7 environmental/other")

    def test_detail_skips_missing_parts(self):
        assert _tip_detail({"geo_loc_name": "Kenya"}, None) == "Kenya"
        assert _tip_detail({}, "epi_type") == ""

    def test_non_numeric_collection_date_is_dropped(self):
        assert _tip_detail({"collection_date": "missing"}, None) == ""

    def test_long_context_value_is_truncated(self):
        row = {"host_disease": "a" * 40}
        got = _tip_detail(row, "host_disease")
        assert got.endswith("\u2026") and len(got) == 26
