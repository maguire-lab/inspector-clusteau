"""Running the external programs this tool shells out to."""

from __future__ import annotations

import subprocess
from collections.abc import Mapping, Sequence

from inspector_clusteau.errors import ExternalToolError


def run(command: Sequence[str], *, install: str,
        env: Mapping[str, str] | None = None,
        timeout: float | None = None) -> subprocess.CompletedProcess[str]:
    """Run a program and capture its output as text.

    A missing binary raises `ExternalToolError` ending in `install`, which
    says how to get it. A non-zero exit is returned rather than raised:
    callers differ on which failures are fatal and what to say about them.
    """
    try:
        return subprocess.run(list(command), capture_output=True, text=True,
                              check=False, env=env, timeout=timeout)
    except FileNotFoundError as exc:
        raise ExternalToolError(
            f"{command[0]} not found on PATH; {install}") from exc
    except subprocess.TimeoutExpired as exc:
        raise ExternalToolError(f"{command[0]} timed out") from exc
