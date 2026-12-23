"""AllTheBacteria as the source of relatives, in place of Pathogen Detection.

PD gives SNP clusters, a per-cluster tree and AST phenotypes for one
organism group. AllTheBacteria gives none of those, but it gives far more
genomes -- 2.76M assemblies across all bacteria -- and a sketch index that
answers "what is closest to this?" in one step, without PD's two-stage ANI
screen.

Everything here shells out to `atb`, the AllTheBacteria CLI
(https://github.com/AllTheBacteria/atb-cli, MIT). It is a single Go binary
and is not on conda, so it is not a pixi dependency; `require()` explains
how to install it when it is missing.
"""

from __future__ import annotations

import csv
import io
import logging
import re
import shutil
import subprocess
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from inspector_clusteau.errors import ClusteauError, ExternalToolError

log = logging.getLogger(__name__)

#: The binary. A single file, usually on PATH as this.
ATB = "atb"

#: Named in the report header, so a reader knows what was searched.
SOURCE = "AllTheBacteria (2.76M assemblies, sketch index)"

#: The metadata tables this tool reads, and nothing else. `atb fetch` with
#: no --tables also pulls amrfinderplus.parquet, 1.2 GB that expands to
#: ~35 GB of per-genus indexes; the relatives' AMR genes are called locally
#: instead, which costs about a second a genome, is cached, and gives the
#: coordinates --mge needs. So that table is never fetched.
CORE_TABLES = ("assembly.parquet", "assembly_stats.parquet",
               "checkm2.parquet", "mlst.parquet")

#: Country and collection date live in an ENA table whose name carries the
#: release date, so the newest that exists is taken. Losing it costs the
#: figure's tip labels, not the analysis, so a miss is not fatal.
ENA_TABLES = ("ena_20250506.parquet", "ena_20240801.parquet",
              "ena_20240625.parquet", "ena_661k.parquet")

#: Roughly what a first run downloads, for the warning before it starts.
SKETCH_GB = 4.2
TABLES_MB = 550

#: Metadata columns worth having for every relative. The starred ones in
#: `atb columns` are parquet-only and slower, but they carry the fields the
#: report shows, so they are asked for anyway.
COLUMNS = ("sample_accession", "run_accession", "sylph_species",
           "scientific_name", "hq_filter", "aws_url",
           "total_length", "number", "N50",
           "Completeness_General", "Contamination",
           "mlst_scheme", "mlst_st",
           "country", "collection_date", "instrument_platform")

#: Columns served by tables beyond the core set. They carry the figure's
#: tip labels, not the analysis, so when their tables cannot be fetched
#: the run goes on without them.
OPTIONAL_COLUMNS = frozenset({"country", "collection_date",
                              "instrument_platform", "run_accession"})


@dataclass(frozen=True)
class Hit:
    """One AllTheBacteria genome near the query, as the sketch index ranks it."""

    sample: str
    ani: float
    species: str = ""
    n50: int = 0
    completeness: float = 0.0
    mlst_st: str = ""


@dataclass
class Relatives:
    """The sketch search's answer, with whatever metadata came back."""

    hits: list[Hit] = field(default_factory=list)
    rows: dict[str, dict[str, str]] = field(default_factory=dict)

    @property
    def samples(self) -> list[str]:
        return [h.sample for h in self.hits]


def data_dir(cache: Path) -> Path:
    """Where atb's tables and sketch index live, under our own cache.

    Keeping them here rather than in atb's default ~/.local/share means
    --cache governs every byte this tool downloads, and deleting the cache
    really does reset it.
    """
    return cache / "atb" / "data"


def _run(args: Sequence[str], what: str, *, cache: Path | None = None,
         timeout: int = 3600,
         stream: bool = False) -> subprocess.CompletedProcess[str]:
    """Run an `atb` subcommand, turning its failures into our errors."""
    full = [ATB, *args]
    if cache is not None:
        full += ["--data-dir", str(data_dir(cache))]
    try:
        proc = subprocess.run(full, capture_output=True, text=True,
                              check=False, timeout=timeout)
    except FileNotFoundError as exc:
        raise ExternalToolError(_missing()) from exc
    except subprocess.TimeoutExpired as exc:
        raise ExternalToolError(f"atb {what} timed out") from exc
    if proc.returncode != 0:
        detail = (proc.stderr or proc.stdout).strip()
        raise ExternalToolError(f"atb {what} failed:\n{detail}")
    return proc


def _missing() -> str:
    return (
        "atb not found on PATH. AllTheBacteria's CLI is a single Go binary "
        "and is not packaged for conda, so install it with one of:\n"
        "  go install github.com/allthebacteria/atb-cli/cmd/atb@latest\n"
        "  download a release from "
        "https://github.com/AllTheBacteria/atb-cli/releases/latest\n"
        "then run `atb fetch` for the metadata tables."
    )


def _have_tables(cache: Path) -> list[str]:
    """Which of the tables we read are not on disk yet."""
    where = data_dir(cache)
    return [t for t in CORE_TABLES if not (where / t).exists()]


def _have_ena(cache: Path) -> bool:
    return any((data_dir(cache) / t).exists() for t in ENA_TABLES)


def _have_sketch(cache: Path) -> bool:
    """Whether the sketch index has been downloaded."""
    where = data_dir(cache)
    return (any(where.rglob("*.skd")) and any(where.rglob("*.skm")))


def ensure_ready(cache: Path, *, timeout: int = 10800) -> None:
    """Download whatever AllTheBacteria needs, once, into the cache.

    A first run fetches about 550 MB of metadata tables and a 4.2 GB
    sketch index; later runs find them and do nothing. Each piece is
    checked separately, so an interrupted first run resumes rather than
    starting over.
    """
    require()
    where = data_dir(cache)
    where.mkdir(parents=True, exist_ok=True)

    missing = _have_tables(cache)
    if missing:
        log.info("atb: fetching %d metadata table(s), about %d MB "
                 "(first run only)", len(missing), TABLES_MB)
        _run(["fetch", "--tables", ",".join(missing), "--yes"],
             "fetch", cache=cache, timeout=timeout)

    if not _have_ena(cache):
        # Country and date only; the analysis stands without them.
        for table in ENA_TABLES:
            try:
                log.info("atb: fetching %s for country and collection date",
                         table)
                _run(["fetch", "--tables", table, "--yes"], "fetch",
                     cache=cache, timeout=timeout)
                break
            except ExternalToolError as exc:
                log.debug("atb: %s unavailable (%s)", table, exc)
        else:
            log.warning("atb: no ENA table could be fetched, so relatives "
                        "will have no country or collection date")

    if not _have_sketch(cache):
        log.info("atb: installing sketchlib")
        _run(["sketch", "install"], "sketch install", cache=cache,
             timeout=timeout)
        log.info("atb: fetching the sketch index, about %.1f GB "
                 "(first run only; this takes a while)", SKETCH_GB)
        _run(["sketch", "fetch"], "sketch fetch", cache=cache,
             timeout=timeout)
    log.info("atb: database ready in %s", where)


def available() -> bool:
    """Whether the atb binary can be found."""
    return shutil.which(ATB) is not None


def require() -> None:
    """Fail now, with instructions, rather than deep in a run."""
    if not available():
        raise ClusteauError(_missing())


def version() -> str:
    """The atb version string, for the run's provenance."""
    proc = _run(["version"], "version", timeout=120)
    for line in proc.stdout.splitlines():
        if ":" in line:
            return line.split(":", 1)[1].strip()
    return proc.stdout.strip() or "unknown"


def _rows(text: str) -> list[dict[str, str]]:
    """Parse `--format tsv` output, which is a header plus rows."""
    stream = io.StringIO(text)
    return [ {(k or "").strip(): (v or "").strip() for k, v in row.items()}
             for row in csv.DictReader(stream, delimiter="\t") ]


def _number(value: str, default: float = 0.0) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def _percent(value: str) -> float:
    """ANI as a percentage, whichever way atb expressed it.

    `atb sketch query` reports identity as a fraction (1.0000 for a
    perfect match), while the rest of this tool, and PD, speak in percent.
    No real match sits at 1% identity, so a value at or below 1 is a
    fraction.
    """
    ani = _number(value)
    return ani * 100.0 if 0.0 < ani <= 1.0 else ani


#: atb names the tables a query needs when they are missing, so the fetch
#: can be driven by what it asks for rather than by a guess that goes
#: stale every release.
_MISSING_TABLES = re.compile(
    r"missing parquet table\(s\)[^:]*:\s*([^\n]+)")


def _needed_tables(message: str) -> list[str]:
    """The table names atb says are missing, from its error text."""
    found = _MISSING_TABLES.search(message)
    if not found:
        return []
    return [t.strip() for t in found.group(1).split(",") if t.strip()]


def sketch_query(query: Path, cache: Path, *, knn: int = 10,
                 threads: int = 0) -> list[Hit]:
    """The `knn` AllTheBacteria genomes closest to the query, by sketch ANI.

    This replaces PD's two-stage skani screen outright: the sketch index
    covers every assembly, so there is no representative set to pick and no
    cluster to expand into.
    """
    args = ["sketch", "query", str(query.resolve()),
            "--knn", str(knn), "--format", "tsv"]
    if threads:
        args += ["--threads", str(threads)]
    log.info("atb: searching the sketch index for the %d closest genomes",
             knn)
    proc = _run(args, "sketch query", cache=cache)

    hits = []
    for row in _rows(proc.stdout):
        sample = (row.get("sample_accession") or row.get("sample") or "")
        if not sample:
            continue
        hits.append(Hit(
            sample=sample,
            ani=_percent(row.get("ani", "")),
            species=row.get("species", "") or row.get("sylph_species", ""),
            n50=int(_number(row.get("N50", "") or row.get("n50", ""))),
            completeness=_number(row.get("completeness", "")
                                 or row.get("Completeness_General", "")),
            mlst_st=row.get("mlst_st", "")))
    # The index returns nearest-first, but say so rather than assume it.
    hits.sort(key=lambda h: -h.ani)
    log.info("atb: %d relatives, best ANI %.2f%%", len(hits),
             hits[0].ani if hits else 0.0)
    return hits


def metadata(samples: Sequence[str], cache: Path,
             columns: Sequence[str] = COLUMNS) -> dict[str, dict[str, str]]:
    """Metadata for these samples, keyed by sample accession."""
    if not samples:
        return {}
    args = ["query", "--samples", ",".join(samples),
            "--columns", ",".join(columns),
            "--limit", str(len(samples)), "--format", "tsv"]
    try:
        proc = _run(args, "query", cache=cache)
    except ExternalToolError as exc:
        # The columns asked for live in tables that were not fetched. atb
        # names them, so fetch exactly those and ask again.
        wanted = _needed_tables(str(exc))
        if not wanted:
            raise
        proc = _retry_without(args, columns, wanted, samples, cache)
    found = {}
    for row in _rows(proc.stdout):
        sample = row.get("sample_accession", "")
        if sample:
            found[sample] = row
    missing = [s for s in samples if s not in found]
    if missing:
        log.debug("atb: no metadata row for %d sample(s)", len(missing))
    return found


def _retry_without(args: Sequence[str], columns: Sequence[str],
                   wanted: Sequence[str], samples: Sequence[str],
                   cache: Path) -> subprocess.CompletedProcess[str]:
    """Fetch the tables a query needs, or drop the columns that need them.

    Country and collection date come from tables held separately, and
    OSF serves them unreliably. They label the figure's tips; nothing in
    the comparison depends on them, so failing to get them must not lose
    the run.
    """
    log.info("atb: fetching %s for the metadata columns asked for",
             ", ".join(wanted))
    try:
        _run(["fetch", "--tables", ",".join(wanted), "--yes"], "fetch",
             cache=cache)
        return _run(list(args), "query", cache=cache)
    except ExternalToolError as exc:
        kept = [c for c in columns if c not in OPTIONAL_COLUMNS]
        dropped = sorted(set(columns) - set(kept))
        if not dropped:
            raise
        log.warning("atb: could not get %s (%s), so relatives will have no "
                    "%s; the comparison is unaffected",
                    ", ".join(wanted), _brief(exc), ", ".join(dropped))
        return _run(["query", "--samples", ",".join(samples),
                     "--columns", ",".join(kept),
                     "--limit", str(len(samples)), "--format", "tsv"],
                    "query", cache=cache)


def _brief(exc: Exception) -> str:
    """The most useful one line of a tool's complaint."""
    for line in reversed(str(exc).splitlines()):
        if line.strip().lower().startswith("error"):
            return line.strip()
    return str(exc).splitlines()[0] if str(exc) else "failed"


def download(rows: Mapping[str, Mapping[str, str]], dest: Path,
             cache: Path, *, parallel: int = 4) -> dict[str, Path]:
    """Fetch each sample's assembly FASTA, returning what landed.

    `atb download` takes a table with an `aws_url` column, which is what
    `metadata()` already returns, so no accession is resolved twice.
    """
    dest.mkdir(parents=True, exist_ok=True)
    wanted = {s: r.get("aws_url", "") for s, r in rows.items()
              if r.get("aws_url")}
    if not wanted:
        return {}

    have = _present(wanted, dest)
    todo = {s: url for s, url in wanted.items() if s not in have}
    if todo:
        listing = dest / "_urls.tsv"
        with listing.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["sample_accession", "aws_url"])
            writer.writerows(sorted(todo.items()))
        log.info("atb: downloading %d assemblies (%d already cached)",
                 len(todo), len(have))
        _run(["download", "--from", str(listing),
              "--output-dir", str(dest), "--parallel", str(parallel)],
             "download", cache=cache)
        listing.unlink(missing_ok=True)
        have = _present(wanted, dest)
    if len(have) < len(wanted):
        log.warning("atb: %d of %d assemblies did not download",
                    len(wanted) - len(have), len(wanted))
    return have


def _present(samples: Iterable[str], dest: Path) -> dict[str, Path]:
    """Which assemblies are already on disk, by sample accession."""
    found = {}
    for sample in samples:
        for name in (f"{sample}.fa.gz", f"{sample}.fa", f"{sample}.fasta.gz"):
            path = dest / name
            if path.exists() and path.stat().st_size > 0:
                found[sample] = path
                break
    return found
