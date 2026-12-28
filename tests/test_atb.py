"""The AllTheBacteria backend: parsing atb's output and shaping it."""

from __future__ import annotations

from pathlib import Path

import pytest

from inspector_clusteau import ani, atb, phylo

SKETCH_TSV = """\
query\tsample_accession\tani\tspecies\tN50\tcompleteness\tmlst_st
q.fa\tSAMEA1\t99.81\tKlebsiella pneumoniae\t250000\t99.5\t258
q.fa\tSAMEA2\t98.40\tKlebsiella pneumoniae\t60000\t98.1\t11
q.fa\tSAMEA3\t99.95\tKlebsiella pneumoniae\t310000\t99.9\t258
"""

QUERY_TSV = """\
sample_accession\tsylph_species\tN50\tnumber\ttotal_length\tcountry\tcollection_date\taws_url
SAMEA1\tKlebsiella pneumoniae\t250000\t45\t5300000\tUK\t2019\thttps://x/SAMEA1.fa.gz
SAMEA2\tKlebsiella pneumoniae\t60000\t320\t5100000\tKenya\t2020-03\thttps://x/SAMEA2.fa.gz
"""

class TestRowParsing:
    def test_tsv_becomes_dicts(self):
        rows = atb._rows(QUERY_TSV)
        assert len(rows) == 2
        assert rows[0]["sample_accession"] == "SAMEA1"
        assert rows[1]["country"] == "Kenya"

    def test_empty_output_is_no_rows(self):
        assert atb._rows("") == []

    def test_header_with_no_rows_is_no_rows(self):
        assert atb._rows("sample_accession\tani\n") == []


class TestSketchQuery:
    def _patch(self, monkeypatch, stdout):
        def fake(args, what, cache=None, timeout=3600, stream=False):
            class Proc:
                pass
            proc = Proc()
            proc.stdout = stdout
            return proc
        monkeypatch.setattr(atb, "_run", fake)

    def test_hits_are_parsed(self, monkeypatch):
        self._patch(monkeypatch, SKETCH_TSV)
        hits = atb.sketch_query(Path("q.fa"), Path("/cache"))
        assert [h.sample for h in hits] == ["SAMEA3", "SAMEA1", "SAMEA2"]

    def test_hits_are_sorted_by_ani_descending(self, monkeypatch):
        # The index returns nearest first, but the order is made explicit
        # rather than trusted.
        self._patch(monkeypatch, SKETCH_TSV)
        anis = [h.ani for h in atb.sketch_query(Path("q.fa"), Path("/cache"))]
        assert anis == sorted(anis, reverse=True)

    def test_fields_come_through(self, monkeypatch):
        self._patch(monkeypatch, SKETCH_TSV)
        best = atb.sketch_query(Path("q.fa"), Path("/cache"))[0]
        assert best.ani == 99.95
        assert best.n50 == 310000
        assert best.species == "Klebsiella pneumoniae"

    def test_row_with_no_sample_is_skipped(self, monkeypatch):
        self._patch(monkeypatch, "sample_accession\tani\n\t99.0\n")
        assert atb.sketch_query(Path("q.fa"), Path("/cache")) == []

    def test_unparsable_ani_does_not_crash(self, monkeypatch):
        self._patch(monkeypatch, "sample_accession\tani\nSAMEA9\tNA\n")
        assert atb.sketch_query(Path("q.fa"), Path("/cache"))[0].ani == 0.0


class TestMetadata:
    def test_rows_are_keyed_by_sample(self, monkeypatch):
        monkeypatch.setattr(atb, "_run",
                            lambda *a, **k: type("P", (), {"stdout": QUERY_TSV})())
        found = atb.metadata(["SAMEA1", "SAMEA2"], Path("/cache"))
        assert set(found) == {"SAMEA1", "SAMEA2"}
        assert found["SAMEA2"]["number"] == "320"

    def test_no_samples_makes_no_call(self, monkeypatch):
        def explode(*a, **k):
            raise AssertionError("should not shell out for nothing")
        monkeypatch.setattr(atb, "_run", explode)
        assert atb.metadata([], Path("/cache")) == {}


class TestDownloadFanOut:
    """--threads is a CPU budget; it must not become 64 open sockets."""

    def _call(self, tmp_path, monkeypatch, parallel):
        seen = []
        monkeypatch.setattr(atb, "_run",
                            lambda argv, *a, **k: seen.append(argv))
        atb.download({"SAMEA1": {"aws_url": "s3://b/SAMEA1.fa.gz"}},
                     tmp_path, Path("/cache"), parallel=parallel)
        [argv] = seen
        return int(argv[argv.index("--parallel") + 1])

    def test_modest_budget_is_passed_through(self, tmp_path, monkeypatch):
        assert self._call(tmp_path, monkeypatch, 8) == 8

    def test_large_budget_is_capped(self, tmp_path, monkeypatch):
        assert self._call(tmp_path, monkeypatch,
                          64) == atb.MAX_PARALLEL_DOWNLOADS

    def test_no_budget_still_downloads(self, tmp_path, monkeypatch):
        assert self._call(tmp_path, monkeypatch, 0) == 1


class TestPresent:
    def test_downloaded_assembly_is_found(self, tmp_path):
        (tmp_path / "SAMEA1.fa.gz").write_bytes(b"x")
        assert atb._present(["SAMEA1"], tmp_path) == {
            "SAMEA1": tmp_path / "SAMEA1.fa.gz"}

    def test_empty_file_does_not_count(self, tmp_path):
        (tmp_path / "SAMEA1.fa.gz").write_bytes(b"")
        assert atb._present(["SAMEA1"], tmp_path) == {}

    def test_missing_assembly_is_absent(self, tmp_path):
        assert atb._present(["SAMEA1"], tmp_path) == {}


class TestTriangleParsing:
    def test_skani_lower_triangle_becomes_a_matrix(self, tmp_path):
        out = tmp_path / "t.txt"
        out.write_text("3\n/p/a.fa\n/p/b.fa\t0.5\n/p/c.fa\t2.1\t2.0\n")
        names, rows = ani._read_triangle(
            out, {"/p/a.fa": "A", "/p/b.fa": "B", "/p/c.fa": "C"})
        assert names == ["A", "B", "C"]
        assert rows == [[0.0], [0.5, 0.0], [2.1, 2.0, 0.0]]

    def test_unknown_label_falls_back_to_file_name(self, tmp_path):
        out = tmp_path / "t.txt"
        out.write_text("1\n/elsewhere/x.fa\n")
        names, _ = ani._read_triangle(out, {})
        assert names == ["x.fa"]

    def test_empty_output_is_empty(self, tmp_path):
        out = tmp_path / "t.txt"
        out.write_text("")
        assert ani._read_triangle(out, {}) == ([], [])


class TestNeighbourJoining:
    MATRIX = ([ "query", "A", "B", "C"],
              [[0.0], [0.5, 0.0], [2.1, 2.0, 0.0], [2.2, 2.1, 0.4, 0.0]])

    def test_every_genome_becomes_a_tip(self):
        tree = phylo.neighbour_joining(*self.MATRIX)
        assert sorted(t.name for t in tree.get_terminals()) == [
            "A", "B", "C", "query"]

    def test_internal_nodes_are_unnamed(self):
        # Biopython's Inner1/Inner2 would otherwise be drawn as tips.
        tree = phylo.neighbour_joining(*self.MATRIX)
        assert all(c.name is None for c in tree.get_nonterminals())

    def test_no_branch_runs_backwards(self):
        tree = phylo.neighbour_joining(*self.MATRIX)
        assert all((c.branch_length or 0) >= 0 for c in tree.find_clades())

    def test_closest_pair_are_neighbours(self):
        tree = phylo.neighbour_joining(*self.MATRIX)
        # B and C are 0.4 apart, far closer than anything else.
        parents = {t.name: tree.get_path(t)[-2] for t in tree.get_terminals()}
        assert parents["B"] is parents["C"]

    def test_one_genome_is_not_a_tree(self):
        with pytest.raises(ValueError):
            phylo.neighbour_joining(["only"], [[0.0]])


class TestEnsureReady:
    """A first query downloads what it needs; later ones do not."""

    def test_data_dir_sits_under_the_cache(self, tmp_path):
        assert atb.data_dir(tmp_path) == tmp_path / "atb" / "data"

    def test_missing_tables_are_reported(self, tmp_path):
        assert set(atb._have_tables(tmp_path)) == set(atb.CORE_TABLES)

    def test_present_table_is_not_refetched(self, tmp_path):
        where = atb.data_dir(tmp_path)
        where.mkdir(parents=True)
        (where / "assembly.parquet").write_bytes(b"x")
        assert "assembly.parquet" not in atb._have_tables(tmp_path)

    def test_amr_table_is_never_wanted(self):
        # 1.2 GB that expands to ~35 GB of indexes, and it carries no
        # coordinates; relatives are called locally instead.
        assert "amrfinderplus.parquet" not in atb.CORE_TABLES

    def test_any_ena_release_counts(self, tmp_path):
        where = atb.data_dir(tmp_path)
        where.mkdir(parents=True)
        assert not atb._have_ena(tmp_path)
        (where / atb.ENA_TABLES[-1]).write_bytes(b"x")
        assert atb._have_ena(tmp_path)

    def test_sketch_index_needs_both_halves(self, tmp_path):
        where = atb.data_dir(tmp_path)
        where.mkdir(parents=True)
        (where / "atb.skm").write_bytes(b"x")
        assert not atb._have_sketch(tmp_path)
        (where / "atb.skd").write_bytes(b"x")
        assert atb._have_sketch(tmp_path)

    def test_ready_cache_downloads_nothing(self, tmp_path, monkeypatch):
        where = atb.data_dir(tmp_path)
        where.mkdir(parents=True)
        for table in (*atb.CORE_TABLES, atb.ENA_TABLES[0]):
            (where / table).write_bytes(b"x")
        (where / "a.skm").write_bytes(b"x")
        (where / "a.skd").write_bytes(b"x")

        def explode(*a, **k):
            raise AssertionError("nothing should be fetched twice")
        monkeypatch.setattr(atb, "_run", explode)
        monkeypatch.setattr(atb, "require", lambda: None)
        atb.ensure_ready(tmp_path)


class TestAniScaling:
    """atb reports identity as a fraction; the rest of the tool uses percent."""

    def test_fraction_becomes_a_percentage(self):
        assert atb._percent("1.0000") == 100.0
        assert atb._percent("0.9981") == pytest.approx(99.81)

    def test_percentage_is_left_alone(self):
        # Were atb ever to report percent, 99.81 must not become 9981.
        assert atb._percent("99.81") == pytest.approx(99.81)

    def test_nothing_is_zero(self):
        assert atb._percent("") == 0.0
        assert atb._percent("NA") == 0.0


class TestNeededTables:
    """atb names the tables a query needs; the fetch follows what it says."""

    MESSAGE = ("atb query failed:\nError: missing parquet table(s) in "
               "/cache/atb/data: run.parquet, ena_20250506.parquet\n\n"
               "These filters require additional tables.")

    def test_named_tables_are_extracted(self):
        assert atb._needed_tables(self.MESSAGE) == [
            "run.parquet", "ena_20250506.parquet"]

    def test_one_table(self):
        assert atb._needed_tables(
            "Error: missing parquet table(s) in /d: run.parquet") == [
                "run.parquet"]

    def test_unrelated_error_names_nothing(self):
        assert atb._needed_tables("Error: database is corrupt") == []
