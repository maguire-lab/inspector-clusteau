"""Normalising AMRFinderPlus output across versions."""

from __future__ import annotations

from inspector_clusteau.amr import _element, by_symbol
from inspector_clusteau.models import AmrElement

V4_ROW = {
    "Element symbol": "blaKPC-2", "Element name": "carbapenemase KPC-2",
    "Type": "AMR", "Subtype": "AMR", "Class": "BETA-LACTAM",
    "Subclass": "CARBAPENEM", "% Identity to reference": "100.00",
    "% Coverage of reference": "100.00", "Method": "ALLELEX",
}
V3_ROW = {
    "Gene symbol": "blaKPC-2", "Sequence name": "carbapenemase KPC-2",
    "Element type": "AMR", "Element subtype": "AMR", "Class": "BETA-LACTAM",
    "Subclass": "CARBAPENEM",
    "% Identity to reference sequence": "100.00",
    "% Coverage of reference sequence": "100.00", "Method": "ALLELEX",
}


def test_version_4_and_3_columns_agree():
    assert _element(V4_ROW) == _element(V3_ROW)


def test_fields_are_populated():
    element = _element(V4_ROW)
    assert element.symbol == "blaKPC-2"
    assert element.drug_class == "BETA-LACTAM"
    assert element.subclass == "CARBAPENEM"


def test_missing_columns_default_to_empty():
    assert _element({"Element symbol": "x"}) == AmrElement(symbol="x")


def test_by_symbol_filters_on_type():
    elements = [AmrElement("blaKPC-2", type="AMR"),
                AmrElement("silA", type="STRESS"),
                AmrElement("", type="AMR")]
    assert set(by_symbol(elements, ["AMR"])) == {"blaKPC-2"}
    assert set(by_symbol(elements, ["AMR", "STRESS"])) == {"blaKPC-2", "silA"}
    assert set(by_symbol(elements)) == {"blaKPC-2", "silA"}
