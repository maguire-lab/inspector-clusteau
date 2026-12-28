"""One seed for the whole run.

`use()` is called once, by the CLI. Callers ask for a generator by name,
and streams are derived from the seed and that name, so they are
independent: a random step added in one place cannot shift what another
place draws.
"""

from __future__ import annotations

import hashlib
import random

#: What the run uses when --seed is not given.
DEFAULT = 0


class _Run:
    """The seed in force. One instance, written once by `use()`."""

    seed: int = DEFAULT


_run = _Run()


def use(seed: int) -> None:
    """Set the run's seed. Called once, as the run starts."""
    _run.seed = int(seed)


def seed() -> int:
    """The run's seed, for the record and for anything reporting it."""
    return _run.seed


def stream(purpose: str) -> random.Random:
    """A generator for one named purpose, fixed by the run's seed.

    `purpose` names where the randomness is used, e.g.
    "pd-representatives". Two purposes never draw the same sequence; one
    purpose draws the same sequence on every run of a seed.
    """
    key = f"{_run.seed}:{purpose}".encode()
    digest = hashlib.blake2b(key, digest_size=8).digest()
    return random.Random(int.from_bytes(digest, "big"))
