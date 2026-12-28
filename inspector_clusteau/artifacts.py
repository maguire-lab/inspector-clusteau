"""Reuse of annotation output across runs.

Annotation is the slow part of a run and is deterministic, so its output is
cached under a key covering the genome's contents, the tool versions and
the settings that change the result: the AMRFinderPlus database and
--afp-organism, the pyrodigal and pyhmmer versions, the profile set.
Editing a query in place gives a new key; moving or renaming it does not.
"""

from __future__ import annotations

import hashlib
import logging
import os
import subprocess
import threading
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

#: Work reused against work done, per tool, so the run can say so once at
#: the end instead of per genome. Locked because genomes are annotated
#: concurrently and `+=` on a Counter is a read then a write.
reused: Counter[str] = Counter()
computed: Counter[str] = Counter()
_tally = threading.Lock()

#: One lock per cache key. Two genomes in a run can be the same assembly
#: (a query that is itself in the database) and so produce the same key at
#: the same time. Without this both do the work and race to move it into
#: place.
_locks: dict[str, threading.Lock] = {}
_locks_guard = threading.Lock()


def _lock_for(fingerprint: str) -> threading.Lock:
    with _locks_guard:
        return _locks.setdefault(fingerprint, threading.Lock())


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

    Cached per process: each call is a subprocess and the answer cannot
    change mid-run.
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

    `produce` is handed the path to write and is called only on a miss.
    With no cache directory the work is just done in place.
    """
    if cache is None:
        raise ValueError("cached_run needs a cache directory")
    store = cache / STORE / tool
    store.mkdir(parents=True, exist_ok=True)
    final = store / f"{fingerprint}{suffix}"

    def ready() -> bool:
        return final.exists() and final.stat().st_size > 0

    if not ready():
        # Checked again under the lock: another thread may have produced it
        # while this one waited.
        with _lock_for(f"{tool}/{fingerprint}"):
            if not ready():
                with _tally:
                    computed[tool] += 1
                # Write beside the target, then rename: a killed run must
                # not leave a half-written file for a later run to trust.
                # Per thread as well as per process, so two writers of one
                # key never share a partial.
                partial = store / (f".{fingerprint}.{os.getpid()}"
                                   f".{threading.get_ident()}{suffix}")
                try:
                    produce(partial)
                    os.replace(partial, final)
                finally:
                    partial.unlink(missing_ok=True)
                return final
    with _tally:
        reused[tool] += 1
    log.debug("%s: reusing cached output for %s", tool, what or fingerprint)
    return final
