"""How a run is put together, without running the tools."""

from __future__ import annotations

import argparse
from pathlib import Path

import pytest
import requests

from inspector_clusteau import artifacts, pipeline, report, sources
from inspector_clusteau.errors import ExternalToolError
from inspector_clusteau.models import AmrElement, Isolate, Relative
from inspector_clusteau.sources import Neighbour


def run_with(tmp_path: Path, *names: str, **options) -> pipeline.Run:
    args = argparse.Namespace(source=list(names), outdir=None, threads=4,
                              cache=tmp_path, pd_group="Klebsiella",
                              **options)
    session = requests.Session()
    return pipeline.Run(args=args, session=session,
                        finders=sources.build(args, session),
                        store=artifacts.Store(tmp_path))


def analysed(outdir: Path, name: str) -> report.Results:
    return report.Results(query=Path(f"{name}.fna"), outdir=outdir,
                          group="a local collection", element_types=["AMR"],
                          query_elements={}, relative_elements={})


class TestWhere:
    def test_one_source_is_named_alone(self, tmp_path):
        assert run_with(tmp_path, "local").where == "Local"

    def test_several_are_joined_in_the_order_asked(self, tmp_path):
        assert run_with(tmp_path, "local", "pd").where == (
            "Pathogen Detection + Local")


class TestSharedFigures:
    """Where a batch's shared figures go."""

    def written_to(self, monkeypatch, this, results) -> Path:
        seen = {}

        def fake_write(members, outdir, workdir, **kw):
            seen["outdir"] = outdir
            assert workdir.parent == outdir     # scratch sits in the results
            return []

        monkeypatch.setattr(pipeline.shared, "write", fake_write)
        pipeline._shared_figures(results, this)
        return seen["outdir"]

    def test_explicit_outdir_holds_them(self, tmp_path, monkeypatch):
        this = run_with(tmp_path, "local")
        this.args.outdir = tmp_path
        results = [analysed(tmp_path / "a", "a"), analysed(tmp_path / "b", "b")]
        assert self.written_to(monkeypatch, this, results) == tmp_path

    def test_without_one_they_go_beside_the_first_query(self, tmp_path,
                                                         monkeypatch):
        # Each query then has its own timestamped directory. Naming a new
        # one here would point at a directory nobody created.
        first = tmp_path / "20260131-140522_a"
        first.mkdir()
        results = [analysed(first, "a"), analysed(tmp_path / "later_b", "b")]
        assert self.written_to(
            monkeypatch, run_with(tmp_path, "local"), results) == first


class TestAnnotateEach:
    """Several genomes annotated out of one thread budget."""

    def test_results_keep_the_order_given(self):
        genomes = {name: Path(f"{name}.fna") for name in ("c", "a", "b")}
        done = pipeline._annotate_each(
            genomes, lambda name, path, threads: name.upper(),
            threads=8, tool="test")
        assert list(done.items()) == [("c", "C"), ("a", "A"), ("b", "B")]

    def test_each_job_gets_its_share_of_the_threads(self):
        genomes = {name: Path(f"{name}.fna") for name in "abcdefgh"}
        done = pipeline._annotate_each(
            genomes, lambda name, path, threads: threads,
            threads=8, tool="test")
        assert set(done.values()) == {2}

    def test_genome_that_fails_is_left_out_not_returned_empty(self):
        # Nothing called is not the same as nothing present.
        def annotate(name, path, threads):
            if name == "bad":
                raise ExternalToolError("tool died")
            return [name]

        done = pipeline._annotate_each(
            {"good": Path("g.fna"), "bad": Path("b.fna")}, annotate,
            threads=4, tool="test")
        assert done == {"good": ["good"]}

    def test_other_errors_are_not_swallowed(self):
        def annotate(name, path, threads):
            raise RuntimeError("a bug, not a failed tool")

        with pytest.raises(RuntimeError):
            pipeline._annotate_each({"g": Path("g.fna")}, annotate,
                                    threads=4, tool="test")


def element(symbol: str, *, type_: str = "AMR", subtype: str = "AMR"):
    return AmrElement(symbol=symbol, type=type_, subtype=subtype)


def relative(name: str, published: dict[str, str] | None) -> Neighbour:
    return Neighbour(
        relative=Relative(
            isolate=Isolate(pds_acc="", target_acc=name, biosample_acc="",
                            asm_acc=name),
            ani=99.9, af_ref=0.0, af_query=0.0, stage="test", source="pd"),
        fasta=Path(f"/tmp/{name}.fna"), elements=published)


class TestRelativeElements:
    """Which gene calls a relative is compared on."""

    def elements(self, tmp_path, monkeypatch, neighbours, calls, *,
                 mge: bool, core=()):
        """Run the step with AMRFinderPlus replaced by `calls`."""
        asked: list[str] = []

        def fake_amrfinder(fasta, outdir, this, *, threads, label):
            asked.append(label)
            if label not in calls:
                raise ExternalToolError("amrfinder died")
            return calls[label]

        monkeypatch.setattr(pipeline, "_amrfinder", fake_amrfinder)
        monkeypatch.setattr(pipeline.artifacts, "tool_version",
                            lambda *command: "test")
        this = run_with(tmp_path, "pd", mge=mge, element_types=["AMR"])
        found, _ = pipeline._relative_elements(
            neighbours, tmp_path, this, core=dict.fromkeys(core, 1))
        return found, asked

    def test_published_genotypes_are_taken_without_mge(self, tmp_path,
                                                       monkeypatch):
        found, asked = self.elements(
            tmp_path, monkeypatch, [relative("PDT1", {"tet(O)": "COMPLETE"})],
            {}, mge=False)
        assert found == {"PDT1": {"tet(O)": "COMPLETE"}}
        assert asked == []                  # nothing was annotated again

    def test_mge_compares_on_the_calls_made_here(self, tmp_path, monkeypatch):
        # --mge annotates every relative with the query's own settings, so
        # those calls are the comparison, not what the source published.
        found, asked = self.elements(
            tmp_path, monkeypatch,
            [relative("PDT1", {"tet(O)": "COMPLETE", "gyrA_T86I": "POINT"})],
            {"PDT1": [element("tet(O)"), element("blaOXA-61")]}, mge=True)
        assert asked == ["PDT1"]
        assert found == {"PDT1": {"tet(O)": "AMR", "blaOXA-61": "AMR"}}

    def test_calls_made_here_keep_only_the_types_compared(self, tmp_path,
                                                          monkeypatch):
        found, _ = self.elements(
            tmp_path, monkeypatch, [relative("PDT1", {})],
            {"PDT1": [element("tet(O)"),
                      element("arsC", type_="STRESS", subtype="METAL")]},
            mge=True)
        assert found == {"PDT1": {"tet(O)": "AMR"}}

    def test_intrinsic_elements_are_dropped_either_way(self, tmp_path,
                                                       monkeypatch):
        found, _ = self.elements(
            tmp_path, monkeypatch,
            [relative("PDT1", {"blaOXA-61": "COMPLETE"}),
             relative("PDT2", {"blaOXA-61": "COMPLETE"})],
            {"PDT1": [element("blaOXA-61"), element("tet(O)")]},
            mge=False, core=["blaOXA-61"])
        assert found == {"PDT1": {}, "PDT2": {}}

    def test_failed_call_falls_back_on_what_was_published(self, tmp_path,
                                                          monkeypatch):
        # Still comparable, so it is kept rather than dropped.
        found, _ = self.elements(
            tmp_path, monkeypatch, [relative("PDT1", {"tet(O)": "COMPLETE"})],
            {}, mge=True)
        assert found == {"PDT1": {"tet(O)": "COMPLETE"}}

    def test_relative_with_no_genes_from_anywhere_is_left_out(self, tmp_path,
                                                              monkeypatch):
        found, _ = self.elements(
            tmp_path, monkeypatch, [relative("local1", None)], {}, mge=False)
        assert found == {}
