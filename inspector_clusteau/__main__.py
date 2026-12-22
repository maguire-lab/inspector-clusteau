"""Allow `python -m inspector_clusteau`."""

from __future__ import annotations

import sys

from inspector_clusteau.cli import main

if __name__ == "__main__":
    sys.exit(main())
