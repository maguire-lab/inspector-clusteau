"""Pathogen Detection resources on the NCBI FTP site.

Everything this tool needs is published here as flat files. The run's
amr.metadata.tsv carries the isolate metadata, the AMR/stress/virulence
genotype summaries and the AST phenotypes in a single table.
"""

from __future__ import annotations

import logging
import re
from pathlib import Path

import requests

from inspector_clusteau.constants import PD_RESULTS
from inspector_clusteau.errors import ClusteauError
from inspector_clusteau.fetch import content_length, download, list_dir
from inspector_clusteau.models import Isolate
from inspector_clusteau.tsv import read_rows

log = logging.getLogger(__name__)

_CLUSTER_LIST = re.compile(
    r"(PDG\d+\.\d+)\.reference_target\.cluster_list\.tsv$")


def list_groups(session: requests.Session) -> list[str]:
    """Organism group names, i.e. the directories under pathogen/Results."""
    return sorted(name.rstrip("/")
                  for name in list_dir(session, f"{PD_RESULTS}/")
                  if name.endswith("/"))


def latest_run(session: requests.Session, group: str) -> str:
    """PDG accession of the group's latest SNP pipeline run."""
    url = f"{PD_RESULTS}/{group}/latest_snps/Clusters/"
    try:
        names = list_dir(session, url)
    except requests.RequestException as exc:
        raise ClusteauError(
            f"could not read {url}\n  {exc}\n"
            f"Check the name with --list-groups: these are PD *group* names, "
            f"e.g. 'Klebsiella', not 'Klebsiella_pneumoniae'.") from exc
    for name in names:
        match = _CLUSTER_LIST.match(name)
        if match:
            return match.group(1)
    raise ClusteauError(
        f"no cluster_list.tsv found for organism group {group!r}")


def _cached(session: requests.Session, url: str, dest: Path, what: str) -> Path:
    if not dest.exists():
        log.info("downloading %s", what)
        download(session, url, dest, compress=True)
    return dest


def cluster_list(session: requests.Session, group: str, run: str,
                 cache: Path) -> list[Isolate]:
    """Every isolate in the run, with its SNP cluster and assembly accession."""
    dest = _cached(
        session,
        f"{PD_RESULTS}/{group}/latest_snps/Clusters/"
        f"{run}.reference_target.cluster_list.tsv",
        cache / "pd" / group / f"{run}.cluster_list.tsv.gz",
        f"cluster list for {group} ({run})",
    )
    return [Isolate.from_row(row) for row in read_rows(dest)]


def metadata_table(session: requests.Session, group: str, run: str,
                   cache: Path) -> Path:
    """Local gzipped copy of the run's amr.metadata.tsv, downloading if needed."""
    return _cached(
        session,
        f"{PD_RESULTS}/{group}/latest_snps/AMR/{run}.amr.metadata.tsv",
        cache / "pd" / group / f"{run}.amr.metadata.tsv.gz",
        f"PD metadata + AMR + AST table for {group} "
        f"(large on first run, then cached)",
    )


def cluster_tree(session: requests.Session, group: str, pds_acc: str,
                 cache: Path) -> Path | None:
    """Newick tree and VCF bundle for one SNP cluster, if published.

    Bundles scale with cluster size: a few kB for a small cluster, but hundreds
    of MB for one with thousands of members, so the result is cached and
    later runs against the same cluster reuse it.
    """
    base = f"{PD_RESULTS}/{group}/latest_snps/SNP_trees/"
    try:
        names = list_dir(session, base)
    except requests.RequestException:
        return None
    stem = pds_acc.split(".", maxsplit=1)[0]
    candidates = [n for n in names if n.startswith(stem)]
    if not candidates:
        return None
    # Prefer the exact cluster version, else the highest available.
    exact = [n for n in candidates if n.startswith(pds_acc + ".")]
    pick = max(exact or candidates)
    url = base + pick

    dest = cache / "pd" / group / "trees" / pick
    if dest.exists():
        log.info("tree: SNP bundle for %s is cached", pds_acc)
        return dest

    size = content_length(session, url)
    if size:
        log.info("tree: fetching the SNP bundle for %s (%.0f MB)",
                 pds_acc, size / 1e6)
    try:
        # Already a .tar.gz, so it is stored as served.
        return download(session, url, dest)
    except requests.RequestException:
        return None
