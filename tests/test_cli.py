"""Command-line behaviour that does not need the network."""

from __future__ import annotations

from datetime import datetime
from pathlib import Path

import pytest

from inspector_clusteau import rng
from inspector_clusteau.cli import (
    build_parser,
    check_arguments,
    csv_set,
    element_types,
    resolve_queries,
    source_names,
)
from inspector_clusteau.errors import ClusteauError
from inspector_clusteau.figure import best_context, tip_detail
from inspector_clusteau.pipeline import (
    MAX_ANNOTATION_JOBS,
    MIN_THREADS_PER_JOB,
    _annotation_jobs,
    _outdir_for,
    default_outdir,
)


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
        args = build_parser().parse_args(["--query", "q.fna", "--pd-group", "G"])
        assert args.outdir is None

    def test_explicit_outdir_is_kept(self):
        args = build_parser().parse_args(
            ["--query", "q.fna", "--pd-group", "G", "--outdir", "chosen"])
        assert args.outdir == Path("chosen")


class TestPdFlags:
    """Everything only Pathogen Detection reads carries a --pd- prefix."""

    #: the flag without its prefix, what is typed, what it becomes, default
    FLAGS = (("group", "Klebsiella", "Klebsiella", None),
             ("max-candidates", "400", 400, None),
             ("rep-strategy", "random", "random", "largest"),
             ("expand-clusters", "5", 5, 3),
             ("max-expand", "900", 900, 600),
             ("core-threshold", "0.5", 0.5, 0.90))

    @staticmethod
    def dest(flag: str) -> str:
        """Where --pd-max-expand lands: args.pd_max_expand, and nowhere else."""
        return f"pd_{flag}".replace("-", "_")

    @pytest.mark.parametrize(("flag", "given", "want", "default"), FLAGS)
    def test_prefixed_spelling_parses(self, flag, given, want, default):
        args = build_parser().parse_args(
            ["--query", "q.fna", f"--pd-{flag}", given])
        assert getattr(args, self.dest(flag)) == want
        # Typed, not left as the string it was typed as.
        assert isinstance(getattr(args, self.dest(flag)), type(want))

    @pytest.mark.parametrize(("flag", "given", "want", "default"), FLAGS)
    def test_unprefixed_spelling_is_gone(self, flag, given, want,
                                             default):
        # A deliberate break: the old name must fail loudly rather than
        # be quietly accepted or, worse, swallowed as a prefix of another.
        with pytest.raises(SystemExit):
            build_parser().parse_args(["--query", "q.fna", f"--{flag}",
                                       given])

    @pytest.mark.parametrize(("flag", "given", "want", "default"), FLAGS)
    def test_default_is_what_the_help_promises(self, flag, given, want,
                                                   default):
        bare = build_parser().parse_args(["--query", "q.fna"])
        assert getattr(bare, self.dest(flag)) == default

    def test_every_pd_flag_is_in_the_pd_group(self):
        parser = build_parser()
        named = {action.dest for group in parser._action_groups
                 if group.title == "Pathogen Detection"
                 for action in group._group_actions}
        assert named == {self.dest(flag) for flag, *_ in self.FLAGS}

    def test_invalid_choice_is_refused(self):
        with pytest.raises(SystemExit):
            build_parser().parse_args(["--query", "q.fna",
                                       "--pd-rep-strategy", "nonsense"])


class TestSeed:
    """One seed governs every random choice, whatever makes it."""

    def test_default_is_the_one_rng_uses(self):
        bare = build_parser().parse_args(["--query", "q.fna"])
        assert bare.seed == rng.DEFAULT

    def test_it_is_not_pd_s(self):
        # It was --pd-seed while only PD drew on it; anything random
        # added anywhere now uses the same one.
        args = build_parser().parse_args(["--query", "q.fna", "--seed", "7"])
        assert args.seed == 7
        with pytest.raises(SystemExit):
            build_parser().parse_args(["--query", "q.fna", "--pd-seed", "7"])

    def test_it_is_not_in_the_pd_group(self):
        parser = build_parser()
        named = {action.dest for group in parser._action_groups
                 if group.title == "Pathogen Detection"
                 for action in group._group_actions}
        assert "seed" not in named


class TestAmrfinderFlags:
    """What is handed to AMRFinderPlus is prefixed the same way."""

    def test_species_is_afp_s_not_pd_s(self):
        # --afp-organism is AMRFinderPlus's species; --pd-group is the
        # organism group. They were easy to confuse as --organism.
        args = build_parser().parse_args(
            ["--query", "q.fna", "--pd-group", "Klebsiella",
             "--afp-organism", "Klebsiella_pneumoniae"])
        assert args.afp_organism == "Klebsiella_pneumoniae"
        assert args.pd_group == "Klebsiella"

    def test_old_spelling_is_gone(self):
        with pytest.raises(SystemExit):
            build_parser().parse_args(["--query", "q.fna", "--organism",
                                       "Klebsiella_pneumoniae"])

    def test_no_species_by_default(self):
        bare = build_parser().parse_args(["--query", "q.fna"])
        assert bare.afp_organism is None

    @pytest.mark.parametrize(("flag", "dest", "default"),
                             (("--afp-db", "afp_db", None),
                              ("--afp-organism", "afp_organism", None),
                              ("--afp-arg", "afp_arg", [])))
    def test_each_flag_names_its_own_attribute(self, flag, dest, default):
        # --afp-db is args.afp_db: no dest= indirection to look up.
        args = build_parser().parse_args(["--query", "q.fna", flag, "x"])
        assert hasattr(args, dest)

    def test_old_spellings_are_gone(self):
        for flag in ("--amrfinder-db", "--amrfinder-arg"):
            with pytest.raises(SystemExit):
                build_parser().parse_args(["--query", "q.fna", flag, "x"])


def _args(tmp_path, *argv):
    return build_parser().parse_args(["--pd-group", "G", *argv])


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
            ["--pd-group", "G", "--query", "a.fna", "--outdir", "out"])
        got = _outdir_for(args, Path("a.fna"), batch=True)
        assert got == Path("out/a")

    def test_single_query_uses_outdir_as_given(self):
        args = build_parser().parse_args(
            ["--pd-group", "G", "--query", "a.fna", "--outdir", "out"])
        assert _outdir_for(args, Path("a.fna"), batch=False) == Path("out")

    def test_without_outdir_each_query_is_timestamped(self):
        args = build_parser().parse_args(["--pd-group", "G", "--query", "a.fna"])
        got = _outdir_for(args, Path("a.fna"), batch=True)
        assert got.name.endswith("_a") and got.name[:8].isdigit()


class TestTipLabels:
    """What goes under each tip on the phylogeny."""

    def test_picks_the_field_filled_in_most_often(self):
        rows = [{"epi_type": "clinical"},
                {"isolation_source": "stool", "host_disease": "d"},
                {"isolation_source": "blood", "host_disease": "d"},
                {"isolation_source": "urine"}]
        assert best_context(rows) == "isolation_source"

    def test_ties_prefer_the_earlier_field(self):
        rows = [{"epi_type": "clinical", "host_disease": "sepsis"}]
        assert best_context(rows) == "epi_type"

    def test_none_when_all_are_empty(self):
        assert best_context([{"epi_type": "", "host_disease": None}]) is None
        assert best_context([]) is None

    def test_detail_is_year_location_and_context(self):
        row = {"collection_date": "2017-06-14", "geo_loc_name": "USA:NM",
               "epi_type": "environmental/other"}
        assert tip_detail(row, "epi_type") == (
            "2017 \u00b7 USA:NM \u00b7 environmental/other")

    def test_detail_skips_missing_parts(self):
        assert tip_detail({"geo_loc_name": "Kenya"}, None) == "Kenya"
        assert tip_detail({}, "epi_type") == ""

    def test_non_numeric_collection_date_is_dropped(self):
        assert tip_detail({"collection_date": "missing"}, None) == ""

    def test_long_context_value_is_truncated(self):
        row = {"host_disease": "a" * 40}
        got = tip_detail(row, "host_disease")
        assert got.endswith("\u2026") and len(got) == 26


class TestSplittingAnnotationWork:
    """How --threads is divided between genomes annotated at once."""

    def test_default_budget_picks_the_fastest_split(self):
        # 8 threads over 8 genomes: 4 jobs of 2 took 184 s, 2 of 4 took
        # 191 s, 1 of 8 took 201 s, 8 of 1 took 240 s.
        assert _annotation_jobs(8, 11) == (4, 2)

    def test_no_job_is_left_on_one_thread(self):
        # One thread apiece measured worse than not splitting at all.
        for threads in range(2, 33):
            assert _annotation_jobs(threads, 11)[1] >= MIN_THREADS_PER_JOB

    def test_single_thread_runs_one_genome_at_a_time(self):
        assert _annotation_jobs(1, 11) == (1, 1)

    def test_nonsense_thread_counts_still_split(self):
        for threads in (0, -4):
            jobs, per_job = _annotation_jobs(threads, 11)
            assert jobs >= 1
            assert per_job >= 1

    def test_jobs_never_exceed_the_genomes_there_are(self):
        assert _annotation_jobs(32, 2)[0] == 2
        assert _annotation_jobs(32, 1)[0] == 1

    def test_jobs_are_capped_for_memory(self):
        # Each job holds its own AMRFinderPlus and the BLAST databases it
        # opens, so the ceiling is about memory, not about CPUs.
        assert _annotation_jobs(256, 100)[0] == MAX_ANNOTATION_JOBS

    def test_whole_budget_is_handed_out(self):
        for threads in (2, 4, 8, 16, 32):
            jobs, per_job = _annotation_jobs(threads, 11)
            assert jobs * per_job <= threads


class TestSourceNames:
    """--source, which now takes a list."""

    def test_one_source_is_a_list_of_one(self):
        assert source_names("pd") == ["pd"]

    def test_several_are_put_in_a_fixed_order(self):
        assert source_names("local,atb,pd") == ["pd", "atb", "local"]

    def test_repeats_and_spacing_do_not_matter(self):
        assert source_names(" ATB , atb,local ") == ["atb", "local"]

    def test_unknown_source_is_refused_by_name(self):
        with pytest.raises(ClusteauError, match="unknown --source: refseq"):
            source_names("pd,refseq")

    def test_no_source_at_all_is_refused(self):
        with pytest.raises(ClusteauError, match="at least one"):
            source_names(",")


class TestCheckArguments:
    """What each source needs before a run can start."""

    def parse(self, *argv):
        return build_parser().parse_args(["--query", "q.fna", *argv])

    def test_pd_needs_a_group(self):
        with pytest.raises(ClusteauError, match="--pd-group is required"):
            check_arguments(self.parse("--source", "pd"))

    def test_local_needs_genomes(self):
        with pytest.raises(ClusteauError, match="--genomes is required"):
            check_arguments(self.parse("--source", "local"))

    def test_atb_needs_neither(self):
        args = self.parse("--source", "atb")
        check_arguments(args)
        assert args.source == ["atb"]

    def test_mixture_needs_what_each_part_needs(self):
        args = self.parse("--source", "pd,local", "--pd-group", "Klebsiella",
                          "--genomes", "/tmp/genomes")
        check_arguments(args)
        assert args.source == ["pd", "local"]

    def test_group_without_pd_is_not_an_error(self):
        # Ignored, not fatal: a user moving between sources should not
        # have to strip the options the other one wanted.
        args = self.parse("--source", "atb", "--pd-group", "Klebsiella")
        check_arguments(args)
        assert args.source == ["atb"]

    def test_listed_options_leave_parsed(self):
        # The rest of the program reads these as collections, never text.
        args = self.parse("--source", "atb", "--element-types", "amr,stress",
                          "--exclude", "GCA_1.1, GCA_2.1")
        check_arguments(args)
        assert args.element_types == ["AMR", "STRESS"]
        assert args.exclude == {"GCA_1.1", "GCA_2.1"}

    def test_nothing_is_excluded_by_default(self):
        args = self.parse("--source", "atb")
        check_arguments(args)
        assert args.exclude == set()
        assert args.element_types == ["AMR", "BIOCIDE"]


class TestElementTypes:
    def test_unknown_type_is_refused_by_name(self):
        with pytest.raises(ClusteauError, match="unknown --element-types: X"):
            element_types("AMR,x")


class TestCsvSet:
    def test_splits_and_strips(self):
        assert csv_set(" a, b ,,c") == {"a", "b", "c"}

    def test_empty_is_empty(self):
        assert csv_set("") == set()
        assert csv_set(None) == set()
