"""Reading FASTA, plain or compressed."""

from __future__ import annotations

import gzip

from inspector_clusteau import fasta


class TestRecords:
    def test_sequence_lines_are_joined(self, tmp_path):
        path = tmp_path / "g.fna"
        path.write_text(">c1 first contig\nACGT\nAC\n>c2\nGG\n")
        assert list(fasta.records(path)) == [
            ("c1 first contig", "ACGTAC"), ("c2", "GG")]

    def test_gzip_is_read_like_plain_text(self, tmp_path):
        path = tmp_path / "g.fna.gz"
        with gzip.open(path, "wt") as handle:
            handle.write(">c1\nACGT\n")
        assert list(fasta.records(path)) == [("c1", "ACGT")]

    def test_blank_lines_are_not_sequence(self, tmp_path):
        path = tmp_path / "g.fna"
        path.write_text(">c1\nAC\n\nGT\n\n")
        assert list(fasta.records(path)) == [("c1", "ACGT")]

    def test_empty_file_has_no_records(self, tmp_path):
        path = tmp_path / "g.fna"
        path.write_text("")
        assert list(fasta.records(path)) == []


class TestContigName:
    def test_name_stops_at_the_first_space(self):
        assert fasta.contig_name("contig_7 len=5120 cov=31") == "contig_7"

    def test_bare_name_is_itself(self):
        assert fasta.contig_name("contig_7") == "contig_7"
