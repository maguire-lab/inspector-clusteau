"""Find the closest relatives of a genome and compare what they carry.

Relatives come from NCBI Pathogen Detection, AllTheBacteria or a directory
of local assemblies. Compares metadata, AMRFinderPlus gene content, AST
phenotypes where they exist, and mobile-element context.
"""

from __future__ import annotations

from inspector_clusteau.errors import ClusteauError, ExternalToolError

__version__ = "0.1.0"
__all__ = ["ClusteauError", "ExternalToolError", "__version__"]
