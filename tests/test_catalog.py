"""Classifying PD's stress symbols with AMRFinderPlus's gene catalogue."""

from __future__ import annotations

from inspector_clusteau import amr, catalog
from inspector_clusteau.cli import _relative_genotypes, differing_columns
from inspector_clusteau.models import AmrElement

KNOWN = {"qacE": "BIOCIDE", "qac": "BIOCIDE", "qacC": "BIOCIDE",
         "arsP": "METAL", "merT": "METAL", "clpL": "HEAT"}


def fam_tsv(tmp_path, rows):
    db = tmp_path / "db"
    db.mkdir()
    header = "gene_symbol\ttype\tsubtype\n"
    (db / "fam.tsv").write_text(header + "".join(rows))
    return db


class TestSubtypes:
    def test_reads_symbol_to_subtype(self, tmp_path):
        db = fam_tsv(tmp_path, ["qacC\tSTRESS\tBIOCIDE\n",
                                "arsP\tSTRESS\tMETAL\n",
                                "blaKPC\tAMR\tAMR\n"])
        assert catalog.subtypes(db) == {"qacC": "BIOCIDE", "arsP": "METAL",
                                        "blaKPC": "AMR"}

    def test_placeholder_and_blank_symbols_are_skipped(self, tmp_path):
        db = fam_tsv(tmp_path, ["-\tSTRESS\tBIOCIDE\n", "\tSTRESS\tMETAL\n",
                                "qacC\tSTRESS\t\n"])
        assert catalog.subtypes(db) == {}

    def test_a_missing_database_is_not_an_error(self, tmp_path):
        assert catalog.subtypes(tmp_path / "nowhere") == {}
        assert catalog.subtypes(None) == {}


class TestClassify:
    def test_an_exact_symbol_wins(self):
        assert catalog.classify("qacC", KNOWN) == "BIOCIDE"
        assert catalog.classify("arsP", KNOWN) == "METAL"

    def test_an_allele_falls_back_to_its_family(self):
        # PD reports qacEdelta1; the catalogue only names the qacE family.
        assert catalog.classify("qacEdelta1", KNOWN) == "BIOCIDE"

    def test_the_longest_family_prefix_wins(self):
        known = {"qac": "BIOCIDE", "qacE": "METAL"}   # contrived, to order
        assert catalog.classify("qacEdelta1", known) == "METAL"

    def test_an_unknown_symbol_classifies_as_nothing(self):
        assert catalog.classify("mysteryGene", KNOWN) == ""

    def test_no_catalogue_classifies_as_nothing(self):
        assert catalog.classify("qacC", {}) == ""


class TestWantedTypes:
    def _el(self, type_, subtype):
        return AmrElement(symbol="x", type=type_, subtype=subtype)

    def test_biocide_selects_the_subtype_not_all_stress(self):
        biocide = self._el("STRESS", "BIOCIDE")
        metal = self._el("STRESS", "METAL")
        assert amr.wanted(biocide, ["BIOCIDE"])
        assert not amr.wanted(metal, ["BIOCIDE"])

    def test_stress_still_takes_every_subtype(self):
        assert amr.wanted(self._el("STRESS", "METAL"), ["STRESS"])
        assert amr.wanted(self._el("STRESS", "BIOCIDE"), ["STRESS"])

    def test_amr_and_biocide_together(self):
        types = ["AMR", "BIOCIDE"]
        assert amr.wanted(self._el("AMR", "AMR"), types)
        assert amr.wanted(self._el("STRESS", "BIOCIDE"), types)
        assert not amr.wanted(self._el("STRESS", "METAL"), types)
        assert not amr.wanted(self._el("VIRULENCE", "VIRULENCE"), types)

    def test_no_types_keeps_everything(self):
        assert amr.wanted(self._el("VIRULENCE", "VIRULENCE"), [])


ROW = {"AMR_genotypes": "blaOXA-61,tet(O)",
       "stress_genotypes": "qacEdelta1,arsP,merT",
       "virulence_genotypes": "cdtA"}


class TestRelativeGenotypes:

    def test_biocide_is_separated_from_the_rest_of_stress(self):
        found = _relative_genotypes(ROW, ["BIOCIDE"], KNOWN)
        assert set(found) == {"qacEdelta1"}

    def test_amr_plus_biocide_is_the_union(self):
        found = _relative_genotypes(ROW, ["AMR", "BIOCIDE"], KNOWN)
        assert set(found) == {"blaOXA-61", "tet(O)", "qacEdelta1"}

    def test_stress_as_a_whole_is_unfiltered(self):
        found = _relative_genotypes(ROW, ["STRESS"], KNOWN)
        assert set(found) == {"qacEdelta1", "arsP", "merT"}

    def test_metal_selects_only_metal(self):
        found = _relative_genotypes(ROW, ["METAL"], KNOWN)
        assert set(found) == {"arsP", "merT"}

    def test_without_a_catalogue_no_subtype_is_guessed(self):
        assert _relative_genotypes(ROW, ["BIOCIDE"], {}) == {}

    def test_amr_is_unaffected_by_a_missing_catalogue(self):
        found = _relative_genotypes(ROW, ["AMR"], {})
        assert set(found) == {"blaOXA-61", "tet(O)"}


VERDICTS = {"blaOXA-61": "shared_all",
            "tet(O)": "relative_only",
            "qacG": "query_unique",
            "aadA2": "shared_some",
            "sul1": "absent_from_query_universal_in_relatives"}


class TestDifferingColumns:
    """Which elements belong on the differences-only figure."""


    def test_a_gene_everyone_carries_is_dropped(self):
        assert "blaOXA-61" not in differing_columns(
            list(VERDICTS), VERDICTS)

    def test_gains_and_losses_are_kept(self):
        kept = differing_columns(list(VERDICTS), VERDICTS)
        assert set(kept) == {"tet(O)", "qacG", "aadA2", "sul1"}

    def test_column_order_is_preserved(self):
        cols = ["sul1", "blaOXA-61", "tet(O)"]
        assert differing_columns(cols, VERDICTS) == ["sul1", "tet(O)"]

    def test_a_context_change_keeps_an_otherwise_shared_gene(self):
        # Same presence everywhere, but it has moved: still a finding.
        kept = differing_columns(["blaOXA-61"], VERDICTS,
                                 context_changed={"blaOXA-61"})
        assert kept == ["blaOXA-61"]

    def test_an_unknown_symbol_is_kept(self):
        # No verdict is not the same as "shared by all".
        assert differing_columns(["mystery"], VERDICTS) == ["mystery"]

    def test_everything_shared_leaves_nothing(self):
        assert differing_columns(["blaOXA-61"], VERDICTS) == []
