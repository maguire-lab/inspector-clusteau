"""AMRFinderPlus's gene catalogue, for classifying PD's symbols.

PD's stress_genotypes column lumps biocide, metal, heat and acid resistance
into one list of bare symbols. fam.tsv, which ships with the AMRFinderPlus
database, gives the subtype per family, and that is what separates a
relative's biocide genes from its metal genes. Query genes need none of
this: AMRFinderPlus reports type and subtype directly.
"""

from __future__ import annotations

import csv
import logging
import os
import subprocess
from pathlib import Path

log = logging.getLogger(__name__)

#: The file inside an AMRFinderPlus database holding family annotations.
FAMILIES = "fam.tsv"


def database_dir(explicit: str | None = None) -> Path | None:
    """Where the AMRFinderPlus database lives, asking the tool if need be."""
    if explicit:
        return Path(explicit)
    env = os.environ.get("AMRFINDER_DB")
    if env:
        return Path(env)
    try:
        proc = subprocess.run(["amrfinder", "-V"], capture_output=True,
                              text=True, check=False, timeout=120)
    except (FileNotFoundError, subprocess.SubprocessError):
        return None
    for line in proc.stdout.splitlines():
        # "Database directory: '/path/to/data/2026-10-29.1'"
        if line.lower().startswith("database directory:"):
            return Path(line.split(":", 1)[1].strip().strip("'\""))
    return None


def subtypes(database: Path | None) -> dict[str, str]:
    """Gene symbol -> AMRFinderPlus subtype, from the database's fam.tsv."""
    if database is None:
        return {}
    path = database / FAMILIES
    if not path.exists():
        log.debug("no %s under %s", FAMILIES, database)
        return {}
    found: dict[str, str] = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            symbol = (row.get("gene_symbol") or "").strip()
            subtype = (row.get("subtype") or "").strip().upper()
            if symbol and symbol != "-" and subtype:
                found[symbol] = subtype
    log.debug("read %d gene families from %s", len(found), path)
    return found


def classify(symbol: str, known: dict[str, str]) -> str:
    """The subtype of one symbol, falling back to its family.

    PD names some alleles more finely than the catalogue does: `qacEdelta1`
    is a `qacE` family member with no row of its own. The family is the
    longest catalogue symbol that begins the reported one, so `qacE` wins
    over `qac`.
    """
    exact = known.get(symbol)
    if exact:
        return exact
    best = ""
    for candidate in known:
        if symbol.startswith(candidate) and len(candidate) > len(best):
            best = candidate
    return known[best] if best else ""
