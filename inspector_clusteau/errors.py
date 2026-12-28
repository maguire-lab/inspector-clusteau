"""Exception types. Library code raises them; the CLI sets the exit status."""

from __future__ import annotations


class ClusteauError(Exception):
    """Any condition that should stop the run with a readable message."""


class ExternalToolError(ClusteauError):
    """An external tool (skani, AMRFinderPlus) failed or is missing."""
