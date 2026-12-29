"""Running external programs."""

from __future__ import annotations

import sys

import pytest

from inspector_clusteau import tools
from inspector_clusteau.errors import ExternalToolError


class TestRun:
    def test_output_comes_back_as_text(self):
        proc = tools.run([sys.executable, "-c", "print('hello')"],
                         install="install python")
        assert proc.returncode == 0
        assert proc.stdout == "hello\n"

    def test_failure_is_returned_not_raised(self):
        # Callers differ on which failures are fatal, so they decide.
        proc = tools.run([sys.executable, "-c", "raise SystemExit(3)"],
                         install="install python")
        assert proc.returncode == 3

    def test_missing_program_says_how_to_get_it(self):
        with pytest.raises(ExternalToolError,
                           match="no-such-tool not found on PATH; "
                                 "install it with pixi"):
            tools.run(["no-such-tool"], install="install it with pixi")

    def test_timeout_is_an_error_of_ours(self):
        with pytest.raises(ExternalToolError, match="timed out"):
            tools.run([sys.executable, "-c", "import time; time.sleep(5)"],
                      install="install python", timeout=0.2)
