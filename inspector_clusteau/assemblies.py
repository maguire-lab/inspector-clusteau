"""Fetching genome assemblies with the NCBI datasets CLI.

NCBI asks large downloads to go through a *dehydrated* data package: one
request returns a small manifest of per-genome URLs, which `datasets
rehydrate` then fetches in parallel. That is one API call per batch instead
of one directory listing per accession, and it is the route NCBI recommends
for bulk retrieval.
"""

from __future__ import annotations

import logging
import shutil
import subprocess
import tempfile
import zipfile
from pathlib import Path

from inspector_clusteau.errors import ExternalToolError

log = logging.getLogger(__name__)

#: `datasets rehydrate --max-workers` accepts 1-30.
MAX_REHYDRATE_WORKERS = 30

#: What datasets says when every accession in a batch is unavailable. PD
#: lists isolates whose assemblies were later suppressed or withdrawn, so a
#: batch of nothing but those is normal, not a failure.
_NO_RECORDS = "no genome assemblies that match"


class AssemblyCache:
    """Downloads assemblies once and keeps the FASTA on disk.

    The cache is the point: downloading is far more expensive than sketching,
    so repeated runs against the same organism group get much cheaper.
    """

    def __init__(self, cache: Path, threads: int = 6) -> None:
        self.dir = cache / "assemblies"
        self.dir.mkdir(parents=True, exist_ok=True)
        self.workers = max(1, min(threads, MAX_REHYDRATE_WORKERS))

    def path_for(self, accession: str) -> Path:
        return self.dir / f"{accession}.fna.gz"

    def fetch(self, accessions: list[str], label: str = "assemblies",
              ) -> dict[str, Path]:
        """Download any accessions not already cached; return what is on disk."""
        have = {a: self.path_for(a) for a in accessions
                if self.path_for(a).exists()}
        todo = sorted(a for a in accessions if a not in have)
        if not todo:
            return have

        log.info("fetching %d %s with NCBI datasets (%d already cached)",
                 len(todo), label, len(have))
        # One request for the whole list: datasets handles the chunking,
        # retries and parallelism of a bulk download better than we can.
        done = dict(have)
        done.update(self._download(todo))

        missing = len(todo) - (len(done) - len(have))
        if missing:
            log.warning("%d %s could not be retrieved (suppressed or "
                        "withdrawn in NCBI)", missing, label)
        return done

    def _download(self, accessions: list[str]) -> dict[str, Path]:
        """Dehydrate, rehydrate, and move the results into the cache."""
        # Staged inside the cache directory so the final move is a rename
        # rather than a copy of several GB across filesystems.
        work = Path(tempfile.mkdtemp(prefix=".datasets-", dir=self.dir))
        try:
            listing = work / "accessions.txt"
            listing.write_text("\n".join(accessions) + "\n")
            archive = work / "dehydrated.zip"
            if not self._run_datasets([
                    "download", "genome", "accession",
                    "--inputfile", str(listing), "--dehydrated",
                    "--include", "genome", "--no-progressbar",
                    "--filename", str(archive)]):
                return {}

            bag = work / "bag"
            with zipfile.ZipFile(archive) as handle:
                handle.extractall(bag)
            self._run_datasets([
                "rehydrate", "--directory", str(bag), "--gzip",
                "--max-workers", str(self.workers), "--no-progressbar"])

            found = {}
            for source in sorted((bag / "ncbi_dataset" / "data").glob(
                    "*/*_genomic.fna.gz")):
                accession = source.parent.name
                destination = self.path_for(accession)
                shutil.move(str(source), destination)
                found[accession] = destination
            return found
        finally:
            shutil.rmtree(work, ignore_errors=True)

    @staticmethod
    def _run_datasets(args: list[str]) -> bool:
        """Run the CLI. False when a batch simply held no available genome."""
        try:
            proc = subprocess.run(["datasets", *args], capture_output=True,
                                  text=True, check=False)
        except FileNotFoundError as exc:
            raise ExternalToolError(
                "datasets not found on PATH; `pixi install` provides it, or "
                "`conda install -c conda-forge ncbi-datasets-cli`") from exc
        if proc.returncode == 0:
            return True
        detail = (proc.stderr or proc.stdout or "").strip()
        if _NO_RECORDS in detail.lower():
            return False
        raise ExternalToolError(f"datasets {args[0]} failed:\n{detail}")
