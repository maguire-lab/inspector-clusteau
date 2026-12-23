"""Average nucleotide identity via skani."""

from __future__ import annotations

import csv
import logging
import subprocess
from collections.abc import Mapping
from pathlib import Path

from inspector_clusteau.errors import ExternalToolError
from inspector_clusteau.models import AniHit

log = logging.getLogger(__name__)

SKANI_PRESETS = ("fast", "medium", "slow")

#: Peak resident memory per reference genome in one `skani dist` call,
#: measured on ~5 Mb bacterial assemblies: RSS is linear in the number of
#: references (1k 566 MB, 2k 1049 MB, 4k 2312 MB, 8k 4840 MB) and barely
#: moves with thread count. Batching is therefore the only effective way to
#: cap memory, and it is exact: each query/reference comparison is
#: independent, so batched output is identical to one large call.
MB_PER_REFERENCE = 0.63

#: Memory a run is allowed to use for one skani call, in GiB.
DEFAULT_MEMORY_GB = 4.0


def batch_for_memory(memory_gb: float = DEFAULT_MEMORY_GB) -> int:
    """References per skani call that fit in `memory_gb`."""
    return max(1, int(memory_gb * 1024 / MB_PER_REFERENCE))


def compare(query: Path, references: dict[str, Path], workdir: Path, *,
            threads: int = 8, min_af: float = 15.0,
            preset: str | None = None,
            batch_size: int | None = None) -> list[AniHit]:
    """ANI of `query` against each reference, best match first.

    `references` maps assembly accession to a local FASTA (skani reads gzip
    natively). Accessions are recovered by path, so the caller controls naming.

    References are compared in batches of `batch_size` to bound peak memory;
    the default holds one call to about `DEFAULT_MEMORY_GB`. Results do not
    depend on the batching.
    """
    if not references:
        return []

    workdir.mkdir(parents=True, exist_ok=True)
    size = batch_size or batch_for_memory()
    # Sorted, so the split into batches is reproducible run to run.
    items = sorted(references.items())
    batches = [items[i:i + size] for i in range(0, len(items), size)]
    if len(batches) > 1:
        log.info("skani: %d references in %d batches of up to %d "
                 "(~%.1f GB peak)", len(items), len(batches), size,
                 size * MB_PER_REFERENCE / 1024)

    hits: list[AniHit] = []
    for index, batch in enumerate(batches):
        hits += _run_batch(query, dict(batch), workdir, index,
                           threads=threads, min_af=min_af, preset=preset)
    # Accession last, so an exact tie always resolves the same way.
    hits.sort(key=lambda h: (-h.ani, -h.af_query, h.asm_acc))
    return hits


def _run_batch(query: Path, references: dict[str, Path], workdir: Path,
               index: int, *, threads: int, min_af: float,
               preset: str | None) -> list[AniHit]:
    """One `skani dist` call over a single batch of references."""
    by_path = {str(path.resolve()): acc for acc, path in references.items()}
    ref_list = workdir / f"skani_refs_{index}.txt"
    ref_list.write_text("\n".join(by_path) + "\n")
    out = workdir / f"skani_out_{index}.tsv"

    cmd = ["skani", "dist", "-q", str(query.resolve()), "--rl", str(ref_list),
           "-t", str(threads), "-o", str(out), "--min-af", str(min_af)]
    if preset:
        cmd.append(f"--{preset}")

    try:
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL,
                       stderr=subprocess.PIPE)
    except FileNotFoundError as exc:
        raise ExternalToolError(
            "skani not found on PATH; `pixi install` provides it, or "
            "`conda install -c bioconda skani`") from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or b"").decode(errors="replace").strip()
        raise ExternalToolError(f"skani failed:\n{detail}") from exc

    hits = []
    with open(out) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            path = str(Path(row["Ref_file"]).resolve())
            hits.append(AniHit(
                asm_acc=by_path.get(path, Path(path).name.split(".fna")[0]),
                ani=float(row["ANI"]),
                af_ref=float(row["Align_fraction_ref"]),
                af_query=float(row["Align_fraction_query"]),
                ref_name=row.get("Ref_name", ""),
            ))
    return hits


def triangle(genomes: Mapping[str, Path], workdir: Path, *,
             threads: int = 3) -> tuple[list[str], list[list[float]]]:
    """All-against-all ANI distances, as a lower-triangular matrix.

    AllTheBacteria publishes no per-cluster tree, so the figure's tree has
    to be built from the genomes themselves. skani is already here for the
    PD screen, and `--distance` gives 100 - ANI, which is what a distance
    method wants. Returns the names in matrix order and the triangle,
    row i holding i + 1 values with 0.0 on the diagonal.
    """
    workdir.mkdir(parents=True, exist_ok=True)
    listing = workdir / "triangle_input.txt"
    order = list(genomes)
    # skani labels rows by file path, so keep a way back to the name.
    by_path = {str(genomes[name].resolve()): name for name in order}
    listing.write_text("".join(f"{path}\n" for path in by_path))

    out = workdir / "triangle.txt"
    cmd = ["skani", "triangle", "-l", str(listing), "-o", str(out),
           "--distance", "-t", str(threads)]
    log.info("skani: all-against-all over %d genomes, for the tree",
             len(order))
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True,
                              check=False)
    except FileNotFoundError as exc:
        raise ExternalToolError(
            "skani not found on PATH; `pixi install` provides it") from exc
    if proc.returncode != 0:
        raise ExternalToolError(
            f"skani triangle failed:\n{proc.stderr.strip()}")
    return _read_triangle(out, by_path)


def _read_triangle(path: Path,
                   by_path: Mapping[str, str],
                   ) -> tuple[list[str], list[list[float]]]:
    """Parse skani's lower-triangular output into names and rows."""
    lines = [line for line in path.read_text().splitlines() if line.strip()]
    if not lines:
        return [], []
    names: list[str] = []
    rows: list[list[float]] = []
    # The first line is the genome count; every later line is a label then
    # that row's distances.
    for line in lines[1:]:
        fields = line.split("\t")
        label = fields[0].strip()
        names.append(by_path.get(label, Path(label).name))
        values = [float(v) if v not in ("", "NA") else 100.0
                  for v in fields[1:]]
        rows.append([*values, 0.0])      # the diagonal skani leaves out
    return names, rows
