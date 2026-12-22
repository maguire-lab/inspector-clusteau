"""The assembly cache, with the NCBI datasets CLI stubbed out.

The real CLI is exercised by running the tool; these pin the behaviour the
cache is responsible for: never re-downloading, batching, and surviving the
accessions PD lists that NCBI no longer serves.
"""

from __future__ import annotations

import gzip
import subprocess
import zipfile
from pathlib import Path

import pytest

from inspector_clusteau.assemblies import AssemblyCache
from inspector_clusteau.errors import ExternalToolError


class FakeDatasets:
    """Stands in for `datasets`, serving only `available` accessions."""

    def __init__(self, available: set[str] | None = None):
        self.available = available
        self.calls: list[list[str]] = []
        #: accessions asked for in each download call, captured before the
        #: staging directory is cleaned up
        self.requested: list[list[str]] = []

    def __call__(self, cmd, **kwargs):
        self.calls.append(cmd)
        args = cmd[1:]
        if args[0] == "download":
            return self._download(args)
        self._rehydrate(args)
        return subprocess.CompletedProcess(cmd, 0, "", "")

    def _wanted(self, args):
        listing = Path(args[args.index("--inputfile") + 1])
        asked = listing.read_text().split()
        self.requested.append(asked)
        if self.available is None:
            return asked
        return [a for a in asked if a in self.available]

    def _download(self, args):
        archive = Path(args[args.index("--filename") + 1])
        serving = self._wanted(args)
        if not serving:
            return subprocess.CompletedProcess(
                ["datasets"], 1, "",
                "Error: There are no genome assemblies that match your query.")
        with zipfile.ZipFile(archive, "w") as handle:
            handle.writestr("ncbi_dataset/fetch.txt",
                            "\n".join(f"url\t0\tdata/{a}/{a}_genomic.fna"
                                      for a in serving))
        return subprocess.CompletedProcess(["datasets"], 0, "", "")

    def _rehydrate(self, args):
        bag = Path(args[args.index("--directory") + 1])
        for line in (bag / "ncbi_dataset" / "fetch.txt").read_text().split("\n"):
            accession = line.split("\t")[-1].split("/")[1]
            out = bag / "ncbi_dataset" / "data" / accession
            out.mkdir(parents=True, exist_ok=True)
            with gzip.open(out / f"{accession}_genomic.fna.gz", "wt") as fh:
                fh.write(f">{accession}\nACGT\n")


@pytest.fixture
def cache(tmp_path, monkeypatch):
    fake = FakeDatasets()
    monkeypatch.setattr(subprocess, "run", fake)
    store = AssemblyCache(tmp_path, threads=4)
    return store, fake


class TestFetching:
    def test_downloads_and_caches(self, cache):
        store, _ = cache
        got = store.fetch(["GCA_1.1", "GCA_2.1"])
        assert set(got) == {"GCA_1.1", "GCA_2.1"}
        assert all(p.exists() for p in got.values())
        with gzip.open(got["GCA_1.1"], "rt") as handle:
            assert handle.read().startswith(">GCA_1.1")

    def test_cached_accessions_are_not_downloaded_again(self, cache):
        store, fake = cache
        store.fetch(["GCA_1.1"])
        calls = len(fake.calls)
        again = store.fetch(["GCA_1.1"])
        assert len(fake.calls) == calls, "a cached accession was re-fetched"
        assert again["GCA_1.1"].exists()

    def test_only_uncached_accessions_are_requested(self, cache):
        store, fake = cache
        store.fetch(["GCA_1.1"])
        fake.calls.clear()
        fake.requested.clear()
        store.fetch(["GCA_1.1", "GCA_2.1"])
        assert fake.requested == [["GCA_2.1"]]

    def test_whole_list_goes_in_one_request(self, cache):
        """datasets does its own chunking; we must not pre-split the list."""
        store, fake = cache
        wanted = [f"GCA_{i}.1" for i in range(25)]
        got = store.fetch(wanted)
        downloads = [c for c in fake.calls if c[1] == "download"]
        assert len(downloads) == 1
        assert fake.requested == [sorted(wanted)]
        assert len(got) == 25

    def test_rehydrate_worker_cap(self, tmp_path):
        assert AssemblyCache(tmp_path, threads=99).workers == 30
        assert AssemblyCache(tmp_path, threads=0).workers == 1


class TestUnavailable:
    def test_withdrawn_accessions_are_skipped_not_fatal(self, tmp_path,
                                                        monkeypatch):
        fake = FakeDatasets(available={"GCA_1.1"})
        monkeypatch.setattr(subprocess, "run", fake)
        got = AssemblyCache(tmp_path).fetch(["GCA_1.1", "GCA_gone.1"])
        assert set(got) == {"GCA_1.1"}

    def test_batch_with_nothing_available_is_not_an_error(self, tmp_path,
                                                          monkeypatch):
        fake = FakeDatasets(available=set())
        monkeypatch.setattr(subprocess, "run", fake)
        assert AssemblyCache(tmp_path).fetch(["GCA_gone.1"]) == {}

    def test_real_failure_raises(self, tmp_path, monkeypatch):
        def boom(cmd, **kwargs):
            return subprocess.CompletedProcess(cmd, 1, "", "network is down")
        monkeypatch.setattr(subprocess, "run", boom)
        with pytest.raises(ExternalToolError, match="network is down"):
            AssemblyCache(tmp_path).fetch(["GCA_1.1"])

    def test_missing_cli_is_reported(self, tmp_path, monkeypatch):
        def missing(cmd, **kwargs):
            raise FileNotFoundError(cmd[0])
        monkeypatch.setattr(subprocess, "run", missing)
        with pytest.raises(ExternalToolError, match="datasets not found"):
            AssemblyCache(tmp_path).fetch(["GCA_1.1"])
