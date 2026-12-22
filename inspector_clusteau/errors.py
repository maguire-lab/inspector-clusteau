"""Exception types. Library code raises; only the CLI decides how to exit."""

from __future__ import annotations


class ClusteauError(Exception):
    """Any condition that should stop the run with a readable message."""


class ExternalToolError(ClusteauError):
    """An external tool (skani, AMRFinderPlus) failed or is missing."""
