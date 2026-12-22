"""Find the closest NCBI Pathogen Detection relatives of a local genome.

Compares metadata, AMRFinderPlus gene content and measured AST phenotypes.
All data comes from the public NCBI FTP site.
"""

from __future__ import annotations

from inspector_clusteau.errors import ClusteauError, ExternalToolError

__version__ = "0.0.2"
__all__ = ["ClusteauError", "ExternalToolError", "__version__"]
