"""Random streams derived from the run's one seed.

Each caller asks for a generator by name. Streams are derived from the seed
and that name, so they are independent: a random step added in one place
cannot shift what another place draws.
"""

from __future__ import annotations

import hashlib
import random

#: What the run uses when --seed is not given.
DEFAULT = 0


def stream(seed: int, purpose: str) -> random.Random:
    """A generator for one named purpose, fixed by `seed`.

    `purpose` names where the randomness is used, e.g.
    "pd-representatives". Two purposes never draw the same sequence; one
    purpose draws the same sequence on every run of a seed.
    """
    key = f"{int(seed)}:{purpose}".encode()
    digest = hashlib.blake2b(key, digest_size=8).digest()
    return random.Random(int.from_bytes(digest, "big"))
