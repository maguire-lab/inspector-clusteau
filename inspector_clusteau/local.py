"""Relatives taken from assemblies already on this machine.

No network, no index, no accessions: skani ranks whatever FASTA is in the
directories given. What a directory cannot supply is metadata, so these
relatives have no year, country or isolation source, their figure tips show
the file name alone, and they add nothing to the report's context section.
Downstream they are treated like any other genome.
"""

from __future__ import annotations

import logging
from collections.abc import Iterable, Sequence
from pathlib import Path

from inspector_clusteau.errors import ClusteauError

log = logging.getLogger(__name__)

#: Named in the report header, with the genome count appended.
SOURCE = "local collection"

#: Compression suffixes stripped before the extension, since skani, the
#: gene caller and the quality check all read gzip directly.
PACKED = (".gz", ".bz2", ".xz", ".zst")

#: What counts as an assembly when a directory is scanned. A file named
#: on the command line is taken whatever it is called, so an unusual
#: extension costs the user a path rather than the file.
SUFFIXES = (".fna", ".fa", ".fasta", ".fas", ".fsa", ".seq")


def genome_name(path: Path) -> str:
    """`GCF_1.2_ASM.fna.gz` -> `GCF_1.2_ASM`, compression suffix included.

    This name is the genome's identity for the whole run: it keys the
    tables, labels the figure tip and names the MGE annotation, where a PD
    target accession or an ATB sample accession would otherwise sit.
    """
    name = path.name
    for suffix in PACKED:
        if name.lower().endswith(suffix):
            name = name[:-len(suffix)]
            break
    return Path(name).stem or path.name


def is_assembly(path: Path) -> bool:
    """Whether a file found by scanning a directory looks like an assembly."""
    name = path.name.lower()
    for suffix in PACKED:
        if name.endswith(suffix):
            name = name[:-len(suffix)]
            break
    return path.is_file() and Path(name).suffix in SUFFIXES


def collect(paths: Sequence[Path]) -> dict[str, Path]:
    """Every assembly named or found under `paths`, keyed by genome name.

    A path may be one FASTA or a directory, searched to any depth:
    assemblies arrive in per-accession subdirectories often enough
    (`ncbi_dataset/data/GCF_.../GCF_....fna`) that a flat scan would
    usually find nothing.

    Two files reducing to one name is an error, not something to resolve.
    The name travels into the tables, the figure and the MGE annotation,
    so keeping one of the two would put one genome's AMR genes beside
    another's contigs.
    """
    found: dict[str, Path] = {}
    where: dict[str, Path] = {}
    for path in paths:
        if not path.exists():
            raise ClusteauError(f"--genomes path not found: {path}")
        files = (sorted(p for p in path.rglob("*") if is_assembly(p))
                 if path.is_dir() else [path])
        if path.is_dir() and not files:
            log.warning("local: no assembly found under %s (looked for %s)",
                        path, ", ".join(SUFFIXES))
        for file in files:
            name = genome_name(file)
            previous = where.get(name)
            if previous is not None and previous.resolve() != file.resolve():
                raise ClusteauError(
                    f"two local genomes are both named {name!r}: "
                    f"{previous} and {file}. Rename one, or point "
                    f"--genomes at them separately.")
            found[name] = file
            where[name] = file
    if not found:
        raise ClusteauError(
            "--source local found no assemblies; --genomes should name "
            "FASTA files or directories holding them")
    return found


def without(genomes: dict[str, Path], query: Path,
            exclude: Iterable[str] = ()) -> dict[str, Path]:
    """The collection as references for one query: not the query itself.

    A query is often a member of the collection it is compared against,
    and a genome is its own closest relative, which would spend a --top
    slot on a tautology.
    """
    dropped = set(exclude)
    here = query.resolve()
    kept = {}
    for name, path in genomes.items():
        if name in dropped:
            continue
        if path.resolve() == here:
            log.info("local: %s is the query itself, so it is not also "
                     "ranked as a relative", name)
            continue
        kept[name] = path
    return kept
