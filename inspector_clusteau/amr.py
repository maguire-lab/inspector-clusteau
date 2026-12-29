"""Run AMRFinderPlus and read its output."""

from __future__ import annotations

import logging
import os
import shutil
from collections.abc import Mapping, Sequence
from pathlib import Path

from inspector_clusteau import artifacts, tools
from inspector_clusteau.errors import ExternalToolError
from inspector_clusteau.models import AmrElement
from inspector_clusteau.tsv import read_rows

log = logging.getLogger(__name__)

#: The subtypes of AMRFinderPlus's STRESS type. Selectable on their own, so
#: biocide resistance can be compared without dragging in metal, heat and
#: acid tolerance.
STRESS_SUBTYPES = ("BIOCIDE", "METAL", "HEAT", "ACID")

#: What `--element-types` accepts: AMRFinderPlus's types, then the STRESS
#: subtypes.
ELEMENT_TYPES = ("AMR", "STRESS", "VIRULENCE", *STRESS_SUBTYPES)

#: Compared by default: acquired resistance, and the biocide genes that
#: travel with it on the same elements.
DEFAULT_ELEMENT_TYPES = ("AMR", "BIOCIDE")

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


def run(fasta: Path, outdir: Path, *,
        threads: int = 8, organism: str | None = None,
        database: str | None = None,
        extra_args: Sequence[str] = (),
        label: str = "the query",
        store: artifacts.Store | None = None) -> list[AmrElement]:
    """Run AMRFinderPlus on a nucleotide FASTA and parse the results.

    The raw table is left in `outdir` as `query_amrfinder.tsv`. `label`
    names the genome in the log, since relatives come through here as well
    as the query. With `store`, output for a genome already annotated by
    the same tool, database and settings is read back instead of
    recomputed.
    """
    outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / "query_amrfinder.tsv"

    def produce(dest: Path) -> None:
        cmd = ["amrfinder", "-n", str(fasta.resolve()), "--plus",
               "--threads", str(threads), "-o", str(dest)]
        env = dict(os.environ)
        if organism:
            cmd += ["--organism", organism]
        if database:
            cmd += ["-d", database]
            env["AMRFINDER_DB"] = database
        cmd += list(extra_args)
        log.info("amrfinder: annotating %s%s", label,
                 f" (--organism {organism})" if organism else "")
        proc = tools.run(cmd, env=env, install=(
            "`pixi install` provides it, or "
            "`conda install -c bioconda ncbi-amrfinderplus`"))
        if proc.returncode != 0:
            raise ExternalToolError(
                f"AMRFinderPlus failed:\n{proc.stderr.strip()}\n\n"
                f"If it reports no valid database, set --afp-db (or "
                f"the AMRFINDER_DB environment variable) to the data/latest "
                f"directory.")

    if store is None:
        produce(out)
    else:
        stored = store.run(
            "amrfinder",
            artifacts.key([
                artifacts.digest(fasta),
                artifacts.tool_version("amrfinder", "-V"),
                organism or "", database or "", *extra_args]),
            ".tsv", produce, what=label)
        shutil.copyfile(stored, out)

    return [_element(row) for row in read_rows(out)]


def wanted(element: AmrElement, types: Sequence[str]) -> bool:
    """Whether this element is one of the kinds asked for.

    A name matches AMRFinderPlus's type or its subtype: AMR takes everything
    acquired, BIOCIDE takes only that part of STRESS.
    """
    if not types:
        return True
    names = {t.upper() for t in types}
    return element.type.upper() in names or element.subtype.upper() in names


def by_symbol(elements: Sequence[AmrElement],
              types: Sequence[str] = ()) -> dict[str, AmrElement]:
    """Index elements by symbol, optionally keeping only certain types."""
    return {e.symbol: e for e in elements if e.symbol and wanted(e, types)}
