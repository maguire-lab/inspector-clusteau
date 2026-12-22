"""Parsing of PD's packed metadata fields."""

from __future__ import annotations

import pytest

from inspector_clusteau.metadata import parse_ast, parse_genotypes
from inspector_clusteau.tsv import is_null


@pytest.mark.parametrize("value", ["", "NULL", "null", "-", "NA", "N/A", None])
def test_null_markers(value):
    assert is_null(value)


def test_genotypes_split_qualifiers():
    parsed = parse_genotypes('"blaSHV-11,gyrA_S83I=POINT,arsC=HMM,x=PARTIAL"')
    assert parsed == {"blaSHV-11": "", "gyrA_S83I": "POINT",
                      "arsC": "HMM", "x": "PARTIAL"}


def test_genotypes_empty():
    assert parse_genotypes("NULL") == {}
    assert parse_genotypes(None) == {}


def test_ast_handles_spaces_and_hyphens():
    parsed = parse_ast('"amikacin=I,polymyxin B=R,'
                       'trimethoprim-sulfamethoxazole=S"')
    assert parsed == {"amikacin": "I", "polymyxin B": "R",
                      "trimethoprim-sulfamethoxazole": "S"}


def test_ast_uppercases_phenotype():
    assert parse_ast("ampicillin=r") == {"ampicillin": "R"}
