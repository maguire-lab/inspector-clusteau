"""Finding assemblies in a directory on this machine."""

from __future__ import annotations

from pathlib import Path

import pytest

from inspector_clusteau import local
from inspector_clusteau.errors import ClusteauError


def write(path: Path, text: str = ">c1\nACGT\n") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


class TestGenomeName:
    """What a file is called once it is a genome in the report."""

    @pytest.mark.parametrize("name,expected", [
        ("GCF_000001.1_ASM1.fna", "GCF_000001.1_ASM1"),
        ("GCF_000001.1_ASM1.fna.gz", "GCF_000001.1_ASM1"),
        ("isolate.fasta", "isolate"),
        ("isolate.fa.gz", "isolate"),
        ("SAMEA123.fa", "SAMEA123"),
    ])
    def test_extension_and_compression_come_off(self, name,
                                                           expected):
        assert local.genome_name(Path(name)) == expected

    def test_name_with_no_extension_survives(self):
        assert local.genome_name(Path("isolate42")) == "isolate42"


class TestCollect:
    """Turning paths into a named set of assemblies."""

    def test_named_file_is_taken_whatever_it_is_called(self, tmp_path):
        odd = write(tmp_path / "assembly.genome")
        assert local.collect([odd]) == {"assembly": odd}

    def test_directory_is_searched_to_any_depth(self, tmp_path):
        # Assemblies arrive in per-accession subdirectories often enough
        # that a flat scan would usually find nothing.
        deep = write(tmp_path / "data" / "GCF_1.1" / "GCF_1.1_ASM.fna")
        shallow = write(tmp_path / "other.fa")
        assert local.collect([tmp_path]) == {
            "GCF_1.1_ASM": deep, "other": shallow}

    def test_non_assembly_file_is_passed_over(self, tmp_path):
        write(tmp_path / "genome.fna")
        write(tmp_path / "notes.txt", "not a genome\n")
        write(tmp_path / "table.tsv", "a\tb\n")
        assert set(local.collect([tmp_path])) == {"genome"}

    def test_gzipped_assembly_counts(self, tmp_path):
        found = write(tmp_path / "genome.fna.gz")
        assert local.collect([tmp_path]) == {"genome": found}

    def test_two_files_with_one_name_are_refused(self, tmp_path):
        write(tmp_path / "a" / "isolate.fna")
        write(tmp_path / "b" / "isolate.fa")
        with pytest.raises(ClusteauError, match="both named 'isolate'"):
            local.collect([tmp_path])

    def test_same_file_twice_is_not_a_collision(self, tmp_path):
        one = write(tmp_path / "isolate.fna")
        assert local.collect([one, tmp_path]) == {"isolate": one}

    def test_missing_path_is_refused(self, tmp_path):
        with pytest.raises(ClusteauError, match="not found"):
            local.collect([tmp_path / "nowhere"])

    def test_directory_with_no_assemblies_is_refused(self, tmp_path):
        write(tmp_path / "notes.txt", "nothing here\n")
        with pytest.raises(ClusteauError, match="no assemblies"):
            local.collect([tmp_path])


class TestWithout:
    """Which of the collection can serve as a relative for one query."""

    def test_query_is_not_its_own_relative(self, tmp_path):
        query = write(tmp_path / "query.fna")
        other = write(tmp_path / "other.fna")
        genomes = local.collect([tmp_path])
        assert local.without(genomes, query) == {"other": other}

    def test_query_is_matched_by_path_not_by_name(self, tmp_path):
        # The query is usually given as a path into the collection, and
        # may be spelled relatively or through a link.
        write(tmp_path / "deep" / "query.fna")
        genomes = local.collect([tmp_path])
        indirect = tmp_path / "deep" / ".." / "deep" / "query.fna"
        assert "query" not in local.without(genomes, indirect)

    def test_excluded_names_are_dropped(self, tmp_path):
        write(tmp_path / "a.fna")
        kept = write(tmp_path / "b.fna")
        genomes = local.collect([tmp_path])
        assert local.without(genomes, tmp_path / "query.fna",
                             ["a"]) == {"b": kept}
