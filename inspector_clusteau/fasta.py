"""Reading assemblies, plain or gzipped."""

from __future__ import annotations

import gzip
from collections.abc import Iterator
from pathlib import Path
from typing import IO


def open_text(path: Path) -> IO[str]:
    """Open a plain or gzipped FASTA for reading."""
    return gzip.open(path, "rt") if path.suffix == ".gz" else open(path)


def records(path: Path) -> Iterator[tuple[str, str]]:
    """(defline, sequence) per record, in the order the file gives them.

    The defline comes without its `>`. Sequence ahead of the first defline
    is yielded under an empty one, so a caller counting bases misses none.
    """
    defline, chunks = "", []  # type: str, list[str]
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if defline or chunks:
                    yield defline, "".join(chunks)
                defline, chunks = line[1:].strip(), []
            else:
                chunks.append(line.strip())
    if defline or chunks:
        yield defline, "".join(chunks)


def contig_name(defline: str) -> str:
    """A defline's first token, which is how every tool here names a contig.

    Prodigal names its proteins after it and AMRFinderPlus reports it, so
    the two agree on where a gene is.
    """
    return defline.split(" ", 1)[0]
