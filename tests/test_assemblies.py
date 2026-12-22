"""Assembly URL construction."""

from __future__ import annotations

import pytest

from inspector_clusteau.assemblies import assembly_dir_url


@pytest.mark.parametrize("accession,expected", [
    ("GCA_002261665.1", "GCA/002/261/665/"),
    ("GCF_000009885.1", "GCF/000/009/885/"),
    ("GCA_011022255.1", "GCA/011/022/255/"),
])
def test_digits_split_into_triples(accession, expected):
    assert assembly_dir_url(accession).endswith(expected)


def test_version_suffix_is_ignored():
    assert assembly_dir_url("GCA_002261665.3") == assembly_dir_url(
        "GCA_002261665.1")


@pytest.mark.parametrize("bad", ["junk", "GCA_123", "", "GCA_"])
def test_rejects_non_accessions(bad):
    with pytest.raises(ValueError):
        assembly_dir_url(bad)
