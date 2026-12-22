"""Average nucleotide identity via skani."""

from __future__ import annotations

import csv
import logging
import subprocess
from pathlib import Path

from inspector_clusteau.errors import ExternalToolError
from inspector_clusteau.models import AniHit

log = logging.getLogger(__name__)

SKANI_PRESETS = ("fast", "medium", "slow")


def compare(query: Path, references: dict[str, Path], workdir: Path, *,
            threads: int = 8, min_af: float = 15.0,
            preset: str | None = None) -> list[AniHit]:
    """ANI of `query` against each reference, best match first.

    `references` maps assembly accession to a local FASTA (skani reads gzip
    natively). Accessions are recovered by path, so the caller controls naming.
    """
    if not references:
        return []

    workdir.mkdir(parents=True, exist_ok=True)
    by_path = {str(path.resolve()): acc for acc, path in references.items()}
    ref_list = workdir / "skani_refs.txt"
    ref_list.write_text("\n".join(by_path) + "\n")
    out = workdir / "skani_out.tsv"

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
    # Accession last, so an exact tie always resolves the same way.
    hits.sort(key=lambda h: (-h.ani, -h.af_query, h.asm_acc))
    return hits
