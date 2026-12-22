"""Fetching genome assemblies from the NCBI genomes FTP area."""

from __future__ import annotations

import json
import logging
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests

from inspector_clusteau.constants import GENOMES_ALL
from inspector_clusteau.fetch import download, list_dir

log = logging.getLogger(__name__)

#: NCBI asks for modest concurrency; downloads are the pipeline's bottleneck.
MAX_PARALLEL_DOWNLOADS = 8


def assembly_dir_url(accession: str) -> str:
    """genomes/all directory holding an assembly, e.g. GCA_002261665.1.

    The accession digits are split into groups of three:
    GCA_002261665.1 -> genomes/all/GCA/002/261/665/
    """
    prefix, _, rest = accession.partition("_")
    digits = rest.split(".")[0]
    if not prefix or len(digits) < 9:
        raise ValueError(f"not an assembly accession: {accession!r}")
    groups = [digits[i:i + 3] for i in range(0, 9, 3)]
    return f"{GENOMES_ALL}/{prefix}/{'/'.join(groups)}/"


class AssemblyCache:
    """Resolves assembly URLs and keeps downloaded FASTA on disk.

    The cache is the point: downloading is far more expensive than sketching,
    so repeated runs against the same organism group get much cheaper.
    """

    def __init__(self, session: requests.Session, cache: Path,
                 threads: int = 6) -> None:
        self.session = session
        self.dir = cache / "assemblies"
        self.dir.mkdir(parents=True, exist_ok=True)
        self.threads = max(1, min(threads, MAX_PARALLEL_DOWNLOADS))
        self._url_file = cache / "asm_url_map.json"
        self._urls: dict[str, str | None] = self._load_urls()

    def _load_urls(self) -> dict[str, str | None]:
        try:
            return json.loads(self._url_file.read_text())
        except (OSError, ValueError):
            return {}

    def _save_urls(self) -> None:
        try:
            self._url_file.write_text(json.dumps(self._urls))
        except OSError:  # a non-writable cache must not fail the run
            log.debug("could not write %s", self._url_file)

    def path_for(self, accession: str) -> Path:
        return self.dir / f"{accession}.fna.gz"

    def _resolve(self, accession: str) -> str | None:
        """Find the genomic FASTA URL, listing the parent directory once."""
        if accession in self._urls:
            return self._urls[accession]
        base = assembly_dir_url(accession)
        try:
            names = [n for n in list_dir(self.session, base)
                     if n.startswith(accession + "_") and n.endswith("/")]
        except requests.RequestException:
            return None  # transient: do not cache the failure
        url = None
        if names:
            directory = min(names).rstrip("/")
            url = f"{base}{directory}/{directory}_genomic.fna.gz"
        self._urls[accession] = url
        return url

    def _fetch_one(self, accession: str) -> Path | None:
        dest = self.path_for(accession)
        if dest.exists() and dest.stat().st_size > 0:
            return dest
        url = self._resolve(accession)
        if not url:
            return None
        try:
            return download(self.session, url, dest)
        except requests.RequestException:
            return None

    def fetch(self, accessions: list[str], label: str = "assemblies",
              ) -> dict[str, Path]:
        """Download any accessions not already cached; return what is on disk."""
        have = {a: self.path_for(a) for a in accessions
                if self.path_for(a).exists()}
        todo = [a for a in accessions if a not in have]
        if not todo:
            return have

        log.info("fetching %d %s from NCBI FTP (%d already cached)",
                 len(todo), label, len(have))
        done, failed = dict(have), 0
        with ThreadPoolExecutor(max_workers=self.threads) as pool:
            futures = {pool.submit(self._fetch_one, a): a for a in todo}
            for index, future in enumerate(as_completed(futures), start=1):
                path = future.result()
                if path:
                    done[futures[future]] = path
                else:
                    failed += 1
                if index % 50 == 0 or index == len(todo):
                    log.info("  %d/%d fetched (%d unavailable)",
                             index, len(todo), failed)
        self._save_urls()
        if failed:
            log.warning("%d %s could not be retrieved (suppressed or withdrawn)",
                        failed, label)
        return done
