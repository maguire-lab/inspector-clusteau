"""How the figure labels its tips: whose genome, from where, with what context."""

from __future__ import annotations

from io import StringIO
from pathlib import Path

from Bio import Phylo
from matplotlib import pyplot as plt

from inspector_clusteau import figure
from inspector_clusteau.models import Isolate, Relative
from inspector_clusteau.sources import Neighbour

ROW = {"collection_date": "2018-07-02", "geo_loc_name": "USA",
       "epi_type": "clinical"}


def relative(name: str, source: str, row=None) -> Neighbour:
    return Neighbour(
        relative=Relative(
            isolate=Isolate(pds_acc="", target_acc=name, biosample_acc="",
                            asm_acc=name),
            ani=99.9, af_ref=0.0, af_query=0.0, stage="x", source=source),
        fasta=Path(f"/tmp/{name}.fna"), row=row or {})


def panel(*sources: str) -> figure.Panel:
    tips = {"Q": figure.TipAnnotation(label="Q", elements={"tet(O)"},
                                      is_query=True)}
    tips.update(figure.relative_tips(
        [relative(f"R{i}", source, ROW) for i, source in enumerate(sources)],
        {}))
    return figure.Panel(tips=tips, columns=["tet(O)"])


class TestRelativeTips:
    """A relative's tip: its accession, its source, a line of context."""

    def test_pd_relatives_alone_say_where_the_sample_came_from(self):
        tips = figure.relative_tips([relative("PDT1", "pd", ROW),
                                     relative("PDT2", "pd", ROW)], {})
        assert tips["PDT1"].detail == "2018 \u00b7 USA \u00b7 clinical"

    def test_mixed_sources_keep_only_what_every_source_can_publish(self):
        # ATB has a year and a country but no epi type, and a local file
        # has nothing, so "clinical" beside the PD tips alone would read
        # as the others' data being missing.
        tips = figure.relative_tips([
            relative("PDT1", "pd", ROW),
            relative("SAMN1", "atb", {"collection_date": "2023",
                                      "geo_loc_name": "USA"}),
            relative("mine", "local")], {})
        assert tips["PDT1"].detail == "2018 \u00b7 USA"
        assert tips["SAMN1"].detail == "2023 \u00b7 USA"
        assert tips["mine"].detail == ""

    def test_tip_carries_its_source_and_its_elements(self):
        tips = figure.relative_tips([relative("SAMN1", "atb")],
                                    {"SAMN1": {"tet(O)": "AMR"}})
        assert tips["SAMN1"].source == "atb"
        assert tips["SAMN1"].elements == {"tet(O)"}
        assert not tips["SAMN1"].is_query


class TestLabels:
    """The name takes the ink; the context beneath it stays neutral."""

    def _texts(self, shown: figure.Panel, starred=()) -> dict[str, plt.Text]:
        fig, ax = plt.subplots()
        order = list(shown.tips)
        ax.set_ylim(len(order) + 0.5, 0.5)
        figure._draw_grid(ax, shown, order, shown.columns, list(starred))
        plt.close(fig)
        return {text.get_text(): text for text in ax.texts}

    def test_query_is_bold_and_relatives_are_not(self):
        texts = self._texts(panel("pd"))
        assert texts["Q"].get_fontweight() == "bold"
        assert texts["R0"].get_fontweight() != "bold"

    def test_each_source_has_its_own_ink(self):
        texts = self._texts(panel("pd", "atb", "local"))
        inks = [texts[name].get_color() for name in ("Q", "R0", "R1", "R2")]
        assert len(set(inks)) == 4

    def test_context_line_is_not_inked_by_source(self):
        texts = self._texts(panel("atb", "atb"))
        assert (texts["2018 \u00b7 USA"].get_color()
                != texts["R0"].get_color())

    def test_unannotated_genome_is_starred_on_its_last_line(self):
        texts = self._texts(panel("atb"), starred=["R0"])
        assert "2018 \u00b7 USA *" in texts
        assert "R0" in texts


class TestLegend:
    """The legend explains the inks only when there are inks to explain."""

    def _sections(self, shown: figure.Panel) -> dict[str, list[str]]:
        return {title: [entry.get_label() for entry in handles]
                for title, handles in figure._legend(shown, set(), [])}

    def _labels(self, shown: figure.Panel) -> list[str]:
        return [text for labels in self._sections(shown).values()
                for text in labels]

    def test_pd_alone_needs_no_key(self):
        assert not [text for text in self._labels(panel("pd", "pd"))
                    if text.startswith("from ")]

    def test_mixed_sources_are_keyed_in_source_order(self):
        assert [text for text in self._labels(panel("local", "pd", "atb"))
                if text.startswith("from ")] == [
            "from Pathogen Detection", "from AllTheBacteria",
            "from the local collection"]

    def test_only_the_sources_on_the_figure_are_keyed(self):
        assert [text for text in self._labels(panel("local", "local"))
                if text.startswith("from ")] == ["from the local collection"]

    def test_a_query_is_keyed_beside_the_sources(self):
        # The names are inked by source, so the bold one needs saying too.
        assert self._sections(panel("atb"))["genomes"][:2] == [
            "query, placed by ANI", "a query"]


class TestLegendSections:
    """Entries are grouped by the question they answer."""

    def test_sections_are_named_and_ordered(self):
        shown = panel("pd", "atb")
        shown.contexts = {"R0": {}}
        assert [title for title, _ in figure._legend(shown, {0}, [])] == [
            "elements", "genomes", "mobile-element context"]

    def test_a_section_with_nothing_to_say_is_dropped(self):
        # No --mge, so nothing to explain about an element's surroundings.
        assert [title for title, _ in
                figure._legend(panel("pd"), set(), [])] == ["genomes"]

    def test_headings_are_entries_of_their_own(self):
        sections = figure._legend(panel("pd", "atb"), {0, 1}, [])
        handles, headings = figure._headed(sections)
        labels = [h.get_label() for h in handles]
        assert [labels[i].strip() for i in sorted(headings)] == [
            "elements", "genomes"]
        assert labels[0] == "elements"

    def test_later_headings_open_with_a_blank_line(self):
        # Which is the gap between one section and the last.
        handles, headings = figure._headed(
            figure._legend(panel("pd", "atb"), {0, 1}, []))
        assert [handles[i].get_label().startswith("\n")
                for i in sorted(headings)] == [False, True]

    def test_one_section_is_left_unheaded(self):
        # A heading that groups everything groups nothing.
        handles, headings = figure._headed(
            figure._legend(panel("pd"), set(), []))
        assert not headings
        assert [h.get_label() for h in handles] == ["query, placed by ANI"]


class TestTitles:
    """Titles are punctuated without dashes."""

    def test_differences_figure_is_named_in_brackets(self, tmp_path,
                                                     monkeypatch):
        tree = Phylo.read(StringIO("((Q:1,R0:1):1,R1:2);"), "newick")
        shown = panel("pd", "atb")
        shown.tips["R1"].elements = {"blaOXA-61"}
        shown.columns = ["tet(O)", "blaOXA-61"]
        titles = []
        render = figure.render

        def spy(*args, title, **kwargs):
            titles.append(title)
            render(*args, title=title, **kwargs)

        monkeypatch.setattr(figure, "render", spy)
        figure.write(tree, shown, ["tet(O)"], stem="t", png_dir=tmp_path,
                     vector_dir=tmp_path, title="A: B", scale_unit="x")
        assert titles == ["A: B", "A: B (differences only)"]
        assert (tmp_path / "t_changes.png").exists()
