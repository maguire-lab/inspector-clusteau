"""Reuse of annotation output between runs."""

from __future__ import annotations

import threading
from concurrent.futures import ThreadPoolExecutor

import pytest

from inspector_clusteau import artifacts


@pytest.fixture
def store(tmp_path):
    """One run's store, as the pipeline makes it."""
    return artifacts.Store(tmp_path)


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


class TestStore:
    def test_output_lives_under_the_cache(self, store, tmp_path):
        out = store.run("tool", "k", ".tsv", lambda dest: dest.write_text("x"))
        assert out.parent == tmp_path / artifacts.STORE / "tool"

    def test_each_run_counts_from_nothing(self, tmp_path):
        # The tallies belong to a run, not to the process: a second store
        # over the same directory reuses the files and starts its own count.
        produce = lambda dest: dest.write_text("x")  # noqa: E731
        artifacts.Store(tmp_path).run("tool", "k", ".tsv", produce)
        again = artifacts.Store(tmp_path)
        again.run("tool", "k", ".tsv", produce)
        assert again.summary() == "tool 1/1"

    def _counting(self, text="out"):
        calls = []

        def produce(dest):
            calls.append(dest)
            dest.write_text(text)
        return produce, calls

    def test_first_call_produces(self, store):
        produce, calls = self._counting()
        out = store.run("tool", "k1", ".tsv", produce)
        assert len(calls) == 1
        assert out.read_text() == "out"
        assert store.computed["tool"] == 1

    def test_second_call_reuses(self, store):
        produce, calls = self._counting()
        first = store.run("tool", "k1", ".tsv", produce)
        second = store.run("tool", "k1", ".tsv", produce)
        assert len(calls) == 1          # not run again
        assert first == second
        assert store.reused["tool"] == 1

    def test_different_key_is_a_different_entry(self, store):
        produce, calls = self._counting()
        store.run("tool", "k1", ".tsv", produce)
        store.run("tool", "k2", ".tsv", produce)
        assert len(calls) == 2

    def test_tools_do_not_share_a_namespace(self, store):
        produce, calls = self._counting()
        store.run("one", "k", ".tsv", produce)
        store.run("two", "k", ".tsv", produce)
        assert len(calls) == 2

    def test_empty_result_is_not_trusted(self, store):
        # A tool that wrote nothing should be re-run, not cached as empty.
        empty, _ = self._counting(text="")
        store.run("tool", "k", ".tsv", empty)
        produce, calls = self._counting()
        store.run("tool", "k", ".tsv", produce)
        assert len(calls) == 1

    def test_failed_run_leaves_nothing_behind(self, store):
        def explode(dest):
            dest.write_text("half")
            raise RuntimeError("tool died")

        with pytest.raises(RuntimeError):
            store.run("tool", "k", ".tsv", explode)
        # The next run must not read the half-written file.
        produce, calls = self._counting()
        out = store.run("tool", "k", ".tsv", produce)
        assert len(calls) == 1
        assert out.read_text() == "out"


class TestSummary:
    def test_nothing_reused_says_nothing(self, store):
        produce = lambda dest: dest.write_text("x")  # noqa: E731
        store.run("tool", "k", ".tsv", produce)
        assert store.summary() == ""

    def test_counts_are_out_of_the_total(self, store):
        produce = lambda dest: dest.write_text("x")  # noqa: E731
        store.run("tool", "k", ".tsv", produce)
        store.run("tool", "k", ".tsv", produce)
        store.run("tool", "other", ".tsv", produce)
        assert store.summary() == "tool 1/3"


class TestConcurrentCalls:
    """Genomes are annotated at once, so the store is reached in parallel."""

    def test_one_key_wanted_at_once_is_produced_once(self, store):
        # A query can be in the database it is searched against, so two
        # genomes in one run can be the same assembly and reach the same
        # key together. Without a lock both would do the work and race to
        # move it into place.
        started = threading.Event()
        calls = []

        def produce(dest):
            calls.append(dest)
            started.set()
            dest.write_text("out")

        with ThreadPoolExecutor(8) as pool:
            results = list(pool.map(
                lambda _: store.run("tool", "same",
                                               ".tsv", produce),
                range(8)))
        assert len(calls) == 1
        assert {r.read_text() for r in results} == {"out"}
        assert len(set(results)) == 1

    def test_tallies_add_up_under_contention(self, store):
        def produce(dest):
            dest.write_text("out")

        with ThreadPoolExecutor(8) as pool:
            list(pool.map(
                lambda i: store.run("tool", f"k{i % 4}",
                                               ".tsv", produce),
                range(64)))
        # Four distinct keys produced once each, the rest reused, and no
        # increment lost to a read-modify-write race.
        assert store.computed["tool"] == 4
        assert store.reused["tool"] == 60

    def test_different_keys_do_not_block_each_other(self, store):
        # A lock per key, not one lock over the store: eight distinct keys
        # must be able to produce at the same time, or annotation would be
        # serialised by the cache rather than by the CPU.
        waiting = threading.Barrier(8, timeout=10)

        def produce(dest):
            waiting.wait()
            dest.write_text("out")

        with ThreadPoolExecutor(8) as pool:
            results = list(pool.map(
                lambda i: store.run("tool", f"k{i}",
                                               ".tsv", produce),
                range(8)))
        assert len(set(results)) == 8

    def test_failure_leaves_no_partial_behind(self, store):
        def produce(dest):
            dest.write_text("half")
            raise RuntimeError("tool died")

        with pytest.raises(RuntimeError):
            store.run("tool", "k1", ".tsv", produce)
        assert list((store.dir / "tool").iterdir()) == []
