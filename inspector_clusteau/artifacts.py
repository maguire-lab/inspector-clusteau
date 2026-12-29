"""Reuse of annotation output across runs.

Annotation is the slow part of a run and is deterministic, so its output is
kept under a key covering the genome's contents, the tool versions and the
settings that change the result: the AMRFinderPlus database and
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


def digest(path: Path) -> str:
    """The SHA-256 of a file's contents."""
    sha = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(1 << 20):
            sha.update(chunk)
    return sha.hexdigest()


def key(parts: Iterable[str]) -> str:
    """A short, stable key over everything that changes the output."""
    sha = hashlib.sha256()
    for part in parts:
        # Length-prefixed, so ("ab", "c") and ("a", "bc") differ.
        sha.update(f"{len(part)}:{part}".encode())
    # Enough hex to be unique without unwieldy filenames.
    return sha.hexdigest()[:20]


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


class Store:
    """Annotation output on disk, and a count of what one run reused.

    One per run, shared by every thread annotating a genome.
    """

    def __init__(self, cache_dir: Path) -> None:
        self.dir = cache_dir / STORE
        #: Work reused against work done, per tool, so the run can say so
        #: once instead of per genome.
        self.reused: Counter[str] = Counter()
        self.computed: Counter[str] = Counter()
        #: Guards the two counters and the table of locks below: genomes
        #: are annotated concurrently, and `+=` is a read then a write.
        self._guard = threading.Lock()
        #: One lock per key. Two genomes in a run can be the same assembly
        #: (a query that is itself in the database) and so ask for the same
        #: key at the same time. Without this both do the work and race to
        #: move it into place.
        self._locks: dict[str, threading.Lock] = {}

    def run(self, tool: str, fingerprint: str, suffix: str,
            produce: Callable[[Path], None], *, what: str = "") -> Path:
        """The stored output for this key, producing it if need be.

        `produce` is handed the path to write and is called only on a miss.
        """
        store = self.dir / tool
        store.mkdir(parents=True, exist_ok=True)
        final = store / f"{fingerprint}{suffix}"

        def ready() -> bool:
            return final.exists() and final.stat().st_size > 0

        with self._guard:
            lock = self._locks.setdefault(f"{tool}/{fingerprint}",
                                          threading.Lock())
        # Checked under the key's lock: another thread may be producing
        # this very file, and its result is then simply reused.
        with lock:
            if ready():
                with self._guard:
                    self.reused[tool] += 1
                log.debug("%s: reusing cached output for %s", tool,
                          what or fingerprint)
                return final
            with self._guard:
                self.computed[tool] += 1
            # Write beside the target, then rename: a killed run must not
            # leave a half-written file for a later run to trust. Named
            # per process and thread, so two runs never share a partial.
            partial = store / (f".{fingerprint}.{os.getpid()}"
                               f".{threading.get_ident()}{suffix}")
            try:
                produce(partial)
                os.replace(partial, final)
            finally:
                partial.unlink(missing_ok=True)
            return final

    def summary(self) -> str:
        """What was reused this run, as "amrfinder 9/10, prodigal 10/10"."""
        return ", ".join(
            f"{tool} {self.reused[tool]}/"
            f"{self.reused[tool] + self.computed[tool]}"
            for tool in sorted(set(self.reused) | set(self.computed))
            if self.reused[tool])
