"""Reuse of annotation output across runs.

AMRFinderPlus, Prodigal and HMMER are the slow part of a run, and they are
deterministic: the same genome, the same tool version and the same settings
give the same answer. Their output is therefore kept under the cache
directory, keyed by all three, and a later run reads it instead of calling
the tool again.

The key covers the genome's *contents*, not its path, so editing a query in
place produces a new key and re-annotation, while renaming or moving one
does not. It also covers the tool's version and the arguments that change
the result -- the AMRFinderPlus database version and `--organism`, the
proMGE profile set -- so an upgraded database invalidates what it should.
"""

from __future__ import annotations

import hashlib
import logging
import os
import subprocess
from collections import Counter
from collections.abc import Callable, Iterable
from functools import cache
from pathlib import Path

log = logging.getLogger(__name__)

#: Where annotation output lives under the cache directory.
STORE = "annotations"

#: Enough hex for the key to be unique without unwieldy filenames.
_KEY_CHARS = 20

_CHUNK = 1 << 20

#: How much work this run reused and how much it had to do, per tool, so a
#: run can say so once at the end instead of line by line per genome.
reused: Counter[str] = Counter()
computed: Counter[str] = Counter()


def summary() -> str:
    """What was reused this run, as "amrfinder 9/10, prodigal 10/10"."""
    return ", ".join(
        f"{tool} {reused[tool]}/{reused[tool] + computed[tool]}"
        for tool in sorted(set(reused) | set(computed)) if reused[tool])


def digest(path: Path) -> str:
    """The SHA-256 of a file's contents."""
    sha = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(_CHUNK):
            sha.update(chunk)
    return sha.hexdigest()


def key(parts: Iterable[str]) -> str:
    """A short, stable key over everything that changes the output."""
    sha = hashlib.sha256()
    for part in parts:
        # Length-prefixed, so ("ab", "c") and ("a", "bc") differ.
        sha.update(f"{len(part)}:{part}".encode())
    return sha.hexdigest()[:_KEY_CHARS]


@cache
def tool_version(command: str, *args: str) -> str:
    """A tool's version string, or "unknown" if it will not say.

    Cached per process: the answer cannot change mid-run, and each call is
    a subprocess.
    """
    try:
        proc = subprocess.run([command, *args], capture_output=True,
                              text=True, check=False, timeout=120)
    except (FileNotFoundError, subprocess.SubprocessError):
        return "unknown"
    text = (proc.stdout + proc.stderr).strip()
    return " ".join(text.split())[:200] or "unknown"


def cached_run(cache: Path | None, tool: str, fingerprint: str, suffix: str,
               produce: Callable[[Path], None], *, what: str = "") -> Path:
    """Return the stored output for this key, producing it if need be.

    `produce` is handed the path to write; it is called only on a miss.
    Without a cache directory the work is simply done in place.
    """
    if cache is None:
        raise ValueError("cached_run needs a cache directory")
    store = cache / STORE / tool
    store.mkdir(parents=True, exist_ok=True)
    final = store / f"{fingerprint}{suffix}"
    if final.exists() and final.stat().st_size > 0:
        reused[tool] += 1
        log.debug("%s: reusing cached output for %s", tool, what or fingerprint)
        return final
    computed[tool] += 1

    # Write beside the target, then move into place, so a killed run cannot
    # leave a half-written file that a later run would trust.
    partial = store / f".{fingerprint}.{os.getpid()}{suffix}"
    try:
        produce(partial)
        os.replace(partial, final)
    finally:
        partial.unlink(missing_ok=True)
    return final
