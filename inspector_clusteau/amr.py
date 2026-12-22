"""Running AMRFinderPlus on the query genome and reading its output."""

from __future__ import annotations

import logging
import os
import subprocess
from collections.abc import Mapping, Sequence
from pathlib import Path

from inspector_clusteau.errors import ExternalToolError
from inspector_clusteau.models import AmrElement
from inspector_clusteau.tsv import read_rows

log = logging.getLogger(__name__)

#: AMRFinderPlus renamed its columns at version 4; accept either spelling.
_COLUMNS: dict[str, tuple[str, ...]] = {
    "symbol": ("Element symbol", "Gene symbol"),
    "name": ("Element name", "Sequence name"),
    "type": ("Type", "Element type"),
    "subtype": ("Subtype", "Element subtype"),
    "drug_class": ("Class",),
    "subclass": ("Subclass",),
    "pct_identity": ("% Identity to reference",
                     "% Identity to reference sequence"),
    "pct_coverage": ("% Coverage of reference",
                     "% Coverage of reference sequence"),
    "method": ("Method",),
    "contig": ("Contig id",),
    "strand": ("Strand",),
}



def _text(row: Mapping[str, str], names: tuple[str, ...]) -> str:
    return (next((row[n] for n in names if n in row), "") or "").strip()


def _coord(row: Mapping[str, str], name: str) -> int:
    try:
        return int(_text(row, (name,)))
    except ValueError:
        return 0


def _element(row: Mapping[str, str]) -> AmrElement:
    values = {field: _text(row, names) for field, names in _COLUMNS.items()}
    return AmrElement(**values, start=_coord(row, "Start"),
                      stop=_coord(row, "Stop"))


def run(query: Path, outdir: Path, *,
        threads: int = 8, organism: str | None = None,
        database: str | None = None,
        extra_args: Sequence[str] = ()) -> list[AmrElement]:
    """Run AMRFinderPlus on a nucleotide FASTA and parse the results."""
    outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / "query_amrfinder.tsv"
    cmd = ["amrfinder", "-n", str(query.resolve()), "--plus",
           "--threads", str(threads), "-o", str(out)]
    if organism:
        cmd += ["--organism", organism]
    if database:
        cmd += ["-d", database]
    cmd += list(extra_args)

    env = dict(os.environ)
    if database:
        env["AMRFINDER_DB"] = database

    log.info("running AMRFinderPlus on the query%s",
             f" (--organism {organism})" if organism else "")
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True,
                              env=env, check=False)
    except FileNotFoundError as exc:
        raise ExternalToolError(
            "amrfinder not found on PATH; `pixi install` provides it, or "
            "`conda install -c bioconda ncbi-amrfinderplus`") from exc
    if proc.returncode != 0:
        raise ExternalToolError(
            f"AMRFinderPlus failed:\n{proc.stderr.strip()}\n\n"
            f"If it reports no valid database, set --amrfinder-db (or the "
            f"AMRFINDER_DB environment variable) to the data/latest directory.")

    return [_element(row) for row in read_rows(out)]


def by_symbol(elements: Sequence[AmrElement],
              types: Sequence[str] = ()) -> dict[str, AmrElement]:
    """Index elements by symbol, optionally keeping only certain types."""
    wanted = {t.upper() for t in types}
    return {e.symbol: e for e in elements
            if e.symbol and (not wanted or e.type.upper() in wanted)}
