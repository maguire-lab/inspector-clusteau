"""Reuse of annotation output between runs."""

from __future__ import annotations

import pytest

from inspector_clusteau import artifacts


@pytest.fixture(autouse=True)
def _clear_tallies():
    artifacts.reused.clear()
    artifacts.computed.clear()
    yield
    artifacts.reused.clear()
    artifacts.computed.clear()


def genome(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text)
    return path


class TestDigest:
    def test_same_contents_same_digest(self, tmp_path):
        a = genome(tmp_path, "a.fna", ">c\nACGT\n")
        b = genome(tmp_path, "b.fna", ">c\nACGT\n")
        assert artifacts.digest(a) == artifacts.digest(b)

    def test_different_contents_differ(self, tmp_path):
        a = genome(tmp_path, "a.fna", ">c\nACGT\n")
        b = genome(tmp_path, "b.fna", ">c\nACGA\n")
        assert artifacts.digest(a) != artifacts.digest(b)


class TestKey:
    def test_parts_cannot_run_together(self):
        # Without length prefixes these two would collide.
        assert artifacts.key(["ab", "c"]) != artifacts.key(["a", "bc"])

    def test_order_matters(self):
        assert artifacts.key(["a", "b"]) != artifacts.key(["b", "a"])

    def test_same_parts_same_key(self):
        assert artifacts.key(["a", "b"]) == artifacts.key(["a", "b"])


class TestCachedRun:
    def _counting(self, text="out"):
        calls = []

        def produce(dest):
            calls.append(dest)
            dest.write_text(text)
        return produce, calls

    def test_the_first_call_produces(self, tmp_path):
        produce, calls = self._counting()
        out = artifacts.cached_run(tmp_path, "tool", "k1", ".tsv", produce)
        assert len(calls) == 1
        assert out.read_text() == "out"
        assert artifacts.computed["tool"] == 1

    def test_the_second_call_reuses(self, tmp_path):
        produce, calls = self._counting()
        first = artifacts.cached_run(tmp_path, "tool", "k1", ".tsv", produce)
        second = artifacts.cached_run(tmp_path, "tool", "k1", ".tsv", produce)
        assert len(calls) == 1          # not run again
        assert first == second
        assert artifacts.reused["tool"] == 1

    def test_a_different_key_is_a_different_entry(self, tmp_path):
        produce, calls = self._counting()
        artifacts.cached_run(tmp_path, "tool", "k1", ".tsv", produce)
        artifacts.cached_run(tmp_path, "tool", "k2", ".tsv", produce)
        assert len(calls) == 2

    def test_tools_do_not_share_a_namespace(self, tmp_path):
        produce, calls = self._counting()
        artifacts.cached_run(tmp_path, "one", "k", ".tsv", produce)
        artifacts.cached_run(tmp_path, "two", "k", ".tsv", produce)
        assert len(calls) == 2

    def test_an_empty_result_is_not_trusted(self, tmp_path):
        # A tool that wrote nothing should be re-run, not cached as empty.
        empty, _ = self._counting(text="")
        artifacts.cached_run(tmp_path, "tool", "k", ".tsv", empty)
        produce, calls = self._counting()
        artifacts.cached_run(tmp_path, "tool", "k", ".tsv", produce)
        assert len(calls) == 1

    def test_a_failed_run_leaves_nothing_behind(self, tmp_path):
        def explode(dest):
            dest.write_text("half")
            raise RuntimeError("tool died")

        with pytest.raises(RuntimeError):
            artifacts.cached_run(tmp_path, "tool", "k", ".tsv", explode)
        # The next run must not read the half-written file.
        produce, calls = self._counting()
        out = artifacts.cached_run(tmp_path, "tool", "k", ".tsv", produce)
        assert len(calls) == 1
        assert out.read_text() == "out"


class TestSummary:
    def test_nothing_reused_says_nothing(self, tmp_path):
        produce = lambda dest: dest.write_text("x")  # noqa: E731
        artifacts.cached_run(tmp_path, "tool", "k", ".tsv", produce)
        assert artifacts.summary() == ""

    def test_counts_are_out_of_the_total(self, tmp_path):
        produce = lambda dest: dest.write_text("x")  # noqa: E731
        artifacts.cached_run(tmp_path, "tool", "k", ".tsv", produce)
        artifacts.cached_run(tmp_path, "tool", "k", ".tsv", produce)
        artifacts.cached_run(tmp_path, "tool", "other", ".tsv", produce)
        assert artifacts.summary() == "tool 1/3"

