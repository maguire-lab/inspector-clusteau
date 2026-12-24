"""Mobile-element context for AMR genes, using the proMGE recombinase HMMs.

The pipeline per genome is: call genes with Prodigal, search the translated
proteins against proMGE's recombinase profiles with HMMER, decide which
contigs look like plasmids, then ask, for each AMR gene, what sits next to
it. Comparing that answer between the query and its relatives is what says
whether a gene has moved.

Scope, stated plainly because it bounds every conclusion drawn here: the
proMGE download carries six profiles -- two HUH relaxase families, three
serine recombinase families and cas1. It has no tyrosine recombinase
models, and tyrosine recombinases are the largest group of MGE integrases,
so an element whose only recombinase is a tyrosine integrase is invisible
to this. Absence of a hit is therefore weak evidence; presence is strong.
"""

from __future__ import annotations

import gzip
import hashlib
import logging
import re
import subprocess
import tarfile
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

import requests

from inspector_clusteau import artifacts
from inspector_clusteau.errors import ExternalToolError
from inspector_clusteau.fetch import download
from inspector_clusteau.models import (
    AmrElement,
    GenomeMge,
    MgeContext,
    Recombinase,
    Replicon,
)

log = logging.getLogger(__name__)

#: proMGE's recombinase profiles. The MD5 is the one the site publishes
#: beside the file, checked on every fresh download.
HMM_URL = "https://promge.embl.de/data/hmms.tgz"
HMM_MD5 = "376b03ee2c4d19b9232da7c51cade8e9"

#: Profile name inside each HMM -> (proMGE subfamily, MGE class).
#: The classes follow proMGE's own vocabulary. proMGE resolves the ambiguous
#: subfamilies by also looking for phage structural genes and conjugation
#: machinery nearby; that second step is not reproduced here, so a class is
#: the recombinase's usual element type, not a finished MGE call.
SUBFAMILIES: dict[str, tuple[str, str]] = {
    "huh_y1": ("huh_y1", "IS_Tn"),
    "huh_y2": ("huh_y2", "IS_Tn"),
    "c1_n1ser": ("ser_tn", "IS_Tn"),
    "c2_n1ser": ("ser_ce", "Conjugative_element"),
    "c3_n1ser": ("ser_lsr", "Phage"),
    "Casposons": ("cas1", "Casposon"),
}

#: The MGE types proMGE associates with each recombinase subfamily.
#:
#: Some subfamilies serve more than one type, and proMGE tells those apart
#: by what sits beside the recombinase: phage from phage-like by whether
#: phage structural genes are in the neighbourhood, conjugative elements
#: from mobility islands by whether conjugation machinery is. This tool
#: looks for neither, so where proMGE would decide it reports both
#: possibilities rather than picking one. `mge_class` keeps the first,
#: which is what comparisons between genomes are made on.
SUBFAMILY_TYPES: dict[str, tuple[str, ...]] = {
    "huh_y1": ("IS_Tn",),
    "huh_y2": ("IS_Tn",),
    "ser_tn": ("IS_Tn",),
    "ser_ce": ("Conjugative_element", "Mobility_island"),
    "ser_lsr": ("Phage", "Phage_like"),
    "cas1": ("Casposon",),
}

#: proMGE's category for recombinases that do a job for the host rather
#: than move an element: "Recombinase subfamily protein (Xer-like)
#: associated with host cellular function". These are not mobile-element
#: evidence, so hits assigned to it are dropped rather than reported.
CELLULAR = "Cellular"


def mge_types(subfamily: str) -> tuple[str, ...]:
    """The MGE types proMGE associates with a recombinase subfamily."""
    return SUBFAMILY_TYPES.get(subfamily, ())


def is_cellular(subfamily: str) -> bool:
    """Whether this subfamily is a host function rather than an element."""
    types = mge_types(subfamily)
    return bool(types) and all(t == CELLULAR for t in types)

#: Relaxases and conjugative-element recombinases are the mobility genes a
#: plasmid is expected to carry; a transposase says nothing about replicon.
_PLASMID_MARKERS = frozenset({"huh_y1", "huh_y2", "ser_ce"})

#: A replicon longer than this is not treated as a candidate plasmid. Well
#: above the usual range, so it excludes only chromosomes.
MAX_PLASMID_BP = 1_000_000

#: How far from an AMR gene a recombinase still counts as its context.
#:
#: Swept over 909 AMR genes in 45 closed genomes, scored against whether
#: the gene is really plasmid-borne (validation/, V5):
#:
#:     window    10k     15k     20k     25k     30k     50k    100k
#:     sens    0.589   0.628   0.656   0.684   0.713   0.784   0.858
#:     spec    0.887   0.869   0.860   0.845   0.837   0.802   0.758
#:
#: 25 kb trades about 4 points of specificity for 10 of sensitivity
#: against the old 10 kb default, which is the right side of that trade
#: for a tool whose job is to raise candidates for a human to check.
#:
#: It is also still a proximity argument. A longer window stops being
#: one: at 50 kb the window already spans the entire replicon for 37% of
#: plasmid-borne genes, and at 100 kb for 72%, so the apparent accuracy
#: gain past 30 kb is the question quietly changing from "is a
#: recombinase nearby" to "does this replicon carry one at all". At
#: 25 kb that figure is 8%.
DEFAULT_WINDOW = 25_000

_NAME = re.compile(r"^NAME\s+(\S+)", re.MULTILINE)
_GA = re.compile(r"^GA\s+([\d.]+)", re.MULTILINE)
_PRODIGAL_COORDS = re.compile(r"^(\S+)\s+#\s+(\d+)\s+#\s+(\d+)\s+#\s+(-?1)")


class Profiles:
    """The proMGE profiles plus the score cutoff each one carries."""

    def __init__(self, path: Path, cutoffs: Mapping[str, float]) -> None:
        self.path = path
        self.cutoffs = dict(cutoffs)


def profiles(session: requests.Session, cache: Path) -> Profiles:
    """Fetch (once) and prepare the proMGE profiles for searching."""
    home = cache / "promge"
    combined = home / "promge.hmm"
    if not combined.exists():
        home.mkdir(parents=True, exist_ok=True)
        archive = home / "hmms.tgz"
        log.info("mge: fetching the proMGE recombinase HMMs "
                 "(first run only)")
        download(session, HMM_URL, archive)
        digest = hashlib.md5(archive.read_bytes()).hexdigest()
        if digest != HMM_MD5:
            archive.unlink(missing_ok=True)
            raise ExternalToolError(
                f"proMGE HMM download does not match the published MD5 "
                f"(got {digest}, expected {HMM_MD5}); not using it")
        # The archive is a third party's: unpack into its own directory and
        # take only the regular .hmm files, by name, never a path it chose.
        unpacked = home / "hmm"
        unpacked.mkdir(exist_ok=True)
        with tarfile.open(archive) as tar:
            for member in tar.getmembers():
                name = Path(member.name).name
                if not member.isfile() or not name.endswith(".hmm"):
                    continue
                handle = tar.extractfile(member)
                if handle is not None:
                    (unpacked / name).write_bytes(handle.read())
        text = "".join(sorted(
            p.read_text() for p in unpacked.glob("*.hmm")))
        combined.write_text(text)
        archive.unlink(missing_ok=True)

    text = combined.read_text()
    cutoffs = dict(zip(_NAME.findall(text),
                       (float(v) for v in _GA.findall(text)), strict=True))
    unknown = set(cutoffs) - set(SUBFAMILIES)
    if unknown:
        log.warning("mge: proMGE profiles not in the known subfamily "
                    "map: %s",
                    ", ".join(sorted(unknown)))
    return Profiles(combined, cutoffs)


def _run(cmd: list[str], tool: str, hint: str) -> None:
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    except FileNotFoundError as exc:
        raise ExternalToolError(
            f"{tool} not found on PATH; `pixi install` provides it, or "
            f"`conda install -c bioconda {hint}`") from exc
    if proc.returncode != 0:
        raise ExternalToolError(f"{tool} failed:\n{proc.stderr.strip()}")


def call_proteins(fasta: Path, workdir: Path,
                  cache: Path | None = None) -> Path:
    """Translate an assembly's genes with Prodigal.

    With `cache`, a genome already translated by the same Prodigal is read
    back instead of being translated again.
    """
    workdir.mkdir(parents=True, exist_ok=True)

    def produce(dest: Path) -> None:
        _run(["prodigal", "-i", str(fasta), "-a", str(dest), "-q",
              "-o", "/dev/null"], "prodigal", "prodigal")

    if cache is None:
        faa = workdir / f"{fasta.name}.faa"
        produce(faa)
        return faa
    return artifacts.cached_run(
        cache, "prodigal",
        artifacts.key([artifacts.digest(fasta),
                       artifacts.tool_version("prodigal", "-v")]),
        ".faa", produce, what=fasta.name)


def _proteins(faa: Path) -> dict[str, tuple[str, int, int]]:
    """Protein id -> (contig, start, stop), read from Prodigal's deflines."""
    found = {}
    for line in faa.read_text().splitlines():
        if not line.startswith(">"):
            continue
        match = _PRODIGAL_COORDS.match(line[1:])
        if not match:
            continue
        protein, start, stop, _ = match.groups()
        # Prodigal names a protein <contig>_<n>, and the contig is the
        # defline's first token, which is what AMRFinderPlus reports too.
        found[protein] = (protein.rsplit("_", 1)[0], int(start), int(stop))
    return found


def search(faa: Path, prof: Profiles, workdir: Path,
           cache: Path | None = None) -> list[Recombinase]:
    """Recombinase hits over the gathering cutoff each profile carries.

    The cutoff is applied to the full-sequence score. proMGE publishes no
    thresholds, but every profile stores a GA line, and its sequence and
    domain values are equal; requiring the domain score to clear it too (as
    `hmmsearch --cut_ga` does) would drop real multi-domain matches, so the
    sequence score is the one tested.
    """
    def produce(dest: Path) -> None:
        _run(["hmmsearch", "-E", "1e-3", "--tblout", str(dest),
              "-o", "/dev/null", str(prof.path), str(faa)],
             "hmmsearch", "hmmer")

    if cache is None:
        table = workdir / f"{faa.stem}.tbl"
        produce(table)
    else:
        table = artifacts.cached_run(
            cache, "hmmsearch",
            # The profile set is part of the answer, so its checksum is
            # part of the key: new proMGE HMMs mean a new search.
            artifacts.key([artifacts.digest(faa),
                           artifacts.tool_version("hmmsearch", "-h"),
                           HMM_MD5]),
            ".tbl", produce, what=faa.name)

    coords = _proteins(faa)
    hits: dict[str, Recombinase] = {}
    for line in table.read_text().splitlines():
        if line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) < 6:
            continue
        protein, model, score = fields[0], fields[2], float(fields[5])
        if score < prof.cutoffs.get(model, float("inf")):
            continue
        subfamily, mge_class = SUBFAMILIES.get(model, (model, "Unclassified"))
        if is_cellular(subfamily):
            # A host recombinase, not an element: proMGE classes these
            # apart from MGEs and they are no evidence of mobility.
            continue
        contig, start, stop = coords.get(protein, ("", 0, 0))
        # One protein can clear more than one profile; keep its best.
        if protein in hits and hits[protein].score >= score:
            continue
        hits[protein] = Recombinase(
            protein=protein, contig=contig, start=start, stop=stop,
            model=model, subfamily=subfamily, mge_class=mge_class, score=score)
    return sorted(hits.values(), key=lambda h: (h.contig, h.start))


def _contigs(fasta: Path) -> dict[str, tuple[int, str]]:
    """Contig -> (length, defline), reading the FASTA once."""
    found: dict[str, tuple[int, str]] = {}
    name, defline, length = "", "", 0
    opener = gzip.open if fasta.suffix == ".gz" else open
    with opener(fasta, "rt") as handle:  # type: ignore[operator]
        for line in handle:
            if line.startswith(">"):
                if name:
                    found[name] = (length, defline)
                defline = line[1:].strip()
                name, length = defline.split(" ", 1)[0], 0
            else:
                length += len(line.strip())
    if name:
        found[name] = (length, defline)
    return found


def replicons(fasta: Path,
              recombinases: Sequence[Recombinase]) -> dict[str, Replicon]:
    """Decide what each contig is.

    Two signals, kept apart so it is visible which one spoke. A defline that
    says "plasmid" is NCBI's own call and is taken as fact. Otherwise a short
    contig carrying a relaxase or a conjugative-element recombinase is called
    plasmid-like -- a heuristic, and one that reuses the very hits the AMR
    context is built from, so it is evidence of mobility, not an independent
    second opinion. Everything else on a draft assembly is simply unplaced.
    """
    mobility = {h.contig for h in recombinases
                if h.subfamily in _PLASMID_MARKERS}
    found = {}
    for name, (length, defline) in _contigs(fasta).items():
        lowered = defline.lower()
        if "plasmid" in lowered:
            kind, basis = "plasmid", "defline"
        elif length > MAX_PLASMID_BP:
            # Longer than any plasmid, so it is the chromosome however the
            # submitter worded the defline. Wording alone is too brittle:
            # "complete sequence" and "complete genome" both occur.
            kind, basis = "chromosome", "length"
        elif "complete genome" in lowered or "chromosome" in lowered:
            kind, basis = "chromosome", "defline"
        elif name in mobility and length <= MAX_PLASMID_BP:
            kind, basis = "plasmid-like", "mobility gene"
        else:
            kind, basis = "unplaced", ""
        found[name] = Replicon(name=name, length=length, kind=kind, basis=basis)
    return found


def annotate(accession: str, fasta: Path, prof: Profiles, workdir: Path,
             cache: Path | None = None) -> GenomeMge:
    """Call genes, find recombinases and classify contigs for one assembly."""
    faa = call_proteins(fasta, workdir, cache)
    hits = search(faa, prof, workdir, cache)
    found = replicons(fasta, hits)
    plasmids = sum(1 for r in found.values()
                   if r.kind in ("plasmid", "plasmid-like"))
    log.debug("%s: %d recombinase hits, %d plasmid(-like) contigs",
              accession, len(hits), plasmids)
    return GenomeMge(accession=accession, replicons=found,
                     recombinases=tuple(hits))


def contexts(genome: GenomeMge, elements: Iterable[AmrElement],
             window: int = DEFAULT_WINDOW) -> list[MgeContext]:
    """The nearest recombinase to each AMR gene, within `window` bases."""
    by_contig: dict[str, list[Recombinase]] = {}
    for hit in genome.recombinases:
        by_contig.setdefault(hit.contig, []).append(hit)

    found = []
    for element in elements:
        if not element.symbol:
            continue
        replicon = genome.replicons.get(element.contig)
        nearest, distance = None, -1
        for hit in by_contig.get(element.contig, ()):
            gap = max(hit.start - element.stop, element.start - hit.stop, 0)
            if gap <= window and (distance < 0 or gap < distance):
                nearest, distance = hit, gap
        # With no hit, check whether the window even fits on the contig:
        # a gene near a break has unexamined sequence beside it.
        length = replicon.length if replicon else 0
        edge = min(element.start, length - element.stop) if length else 0
        found.append(MgeContext(
            genome=genome.accession, symbol=element.symbol,
            contig=element.contig,
            replicon=replicon.kind if replicon else "unplaced",
            mge_class=nearest.mge_class if nearest else "none",
            subfamily=nearest.subfamily if nearest else "",
            recombinase=nearest.protein if nearest else "",
            distance=distance, start=element.start,
            near_edge=nearest is None and length > 0 and edge < window))
    return sorted(found, key=lambda c: c.symbol)


#: Replicon kinds from most to least telling, for picking which copy of a
#: multi-copy gene speaks for the genome.
_REPLICON_RANK = {"plasmid": 3, "plasmid-like": 2, "chromosome": 1,
                  "unplaced": 0}


def _strength(context: MgeContext) -> tuple[int, int, int]:
    """How informative one copy's context is; bigger wins."""
    return (_REPLICON_RANK.get(context.replicon, 0),
            1 if context.mge_class != "none" else 0,
            -context.distance if context.distance >= 0 else -10 ** 9)


def per_symbol(contexts: Iterable[MgeContext]) -> dict[str, MgeContext]:
    """One context per gene symbol: the most mobile copy in that genome."""
    best: dict[str, MgeContext] = {}
    for context in contexts:
        current = best.get(context.symbol)
        if current is None or _strength(context) > _strength(current):
            best[context.symbol] = context
    return best


@dataclass(frozen=True)
class ContextDiff:
    """One AMR gene of the query, set against the same gene in relatives."""

    symbol: str
    query_context: str
    relative_contexts: str
    relatives_with_gene: int
    relatives_compared: int
    verdict: str
    note: str = ""
    #: Empty when the finding stands on its own; otherwise why it does not.
    caveat: str = ""


def _plasmid(context: MgeContext) -> bool:
    return context.replicon in ("plasmid", "plasmid-like")


def association(context: MgeContext) -> tuple[bool, str]:
    """The element a gene is associated with, as comparisons judge it."""
    return _axis(context)


def _axis(context: MgeContext) -> tuple[bool, str]:
    """What the comparison actually turns on.

    Not the replicon word: a draft relative's chromosomal contig is only
    ever "unplaced", so comparing those words would mark every intrinsic
    chromosomal gene as different whenever the query is a complete genome.
    Plasmid-or-not and the element class are the parts that mean something.
    """
    return _plasmid(context), context.mge_class


def _uncertainty(contexts: Sequence[MgeContext],
                 fragmented: Mapping[str, str]) -> str:
    """Why these contexts may not mean what they appear to."""
    reasons = []
    if any(c.near_edge for c in contexts):
        reasons.append("gene near a contig end")
    poor = sorted({fragmented[c.genome] for c in contexts
                   if fragmented.get(c.genome)})
    if poor:
        reasons.append(f"fragmented assembly ({poor[0]})")
    return "; ".join(reasons)


def compare(query: Mapping[str, MgeContext],
            relatives: Mapping[str, Mapping[str, MgeContext]],
            fragmented: Mapping[str, str] | None = None,
            *, show_all: bool = False) -> list[ContextDiff]:
    """Flag query AMR genes whose MGE context differs from the relatives'.

    The comparison is per gene symbol, against the most common context among
    the relatives that carry it. Relatives annotated but lacking the gene say
    nothing about its context and are not counted.

    A difference that rests on an absence -- no recombinase found, or no
    relative carrying the gene -- is downgraded to "inconclusive" when the
    assemblies cannot support it: a fragmented draft, or a gene sitting close
    enough to a contig end that the window runs off the sequence.
    `show_all` keeps the confident verdict regardless.
    """
    fragmented = fragmented or {}
    diffs = []
    for symbol, context in sorted(query.items()):
        carried = [found[symbol] for found in relatives.values()
                   if symbol in found]
        counts = Counter(c.label for c in carried)
        summary = "; ".join(f"{label} x{n}" for label, n in counts.most_common())

        if not carried:
            verdict, note = "query only", "no annotated relative carries it"
        else:
            modal = Counter(_axis(c) for c in carried).most_common(1)[0][0]
            modal_plasmid, modal_class = modal
            if _axis(context) == modal:
                verdict, note = "same", ""
            else:
                verdict = "different"
                moved = []
                if _plasmid(context) != modal_plasmid:
                    moved.append("onto a plasmid" if _plasmid(context)
                                 else "off a plasmid")
                if context.mge_class != modal_class:
                    moved.append(f"{modal_class} -> {context.mge_class}")
                note = ", ".join(moved)

        caveat = ""
        if verdict != "same":
            # "same" needs no defending; the other verdicts assert an
            # absence somewhere, which is what poor assemblies undermine.
            looked_at = [context, *carried] if carried else [context]
            caveat = _uncertainty(looked_at, fragmented)
            if verdict == "query only" and not caveat:
                caveat = "; ".join(sorted(
                    {r for g in relatives
                     if (r := fragmented.get(g))})) or ""
            if caveat and not show_all:
                verdict = "inconclusive"

        diffs.append(ContextDiff(
            symbol=symbol, query_context=context.label,
            relative_contexts=summary or "-",
            relatives_with_gene=len(carried),
            relatives_compared=len(relatives),
            verdict=verdict, note=note, caveat=caveat))
    return diffs


def novel_subfamilies(query: GenomeMge,
                      relatives: Iterable[GenomeMge]) -> set[str]:
    """Recombinase subfamilies the query has and no annotated relative does."""
    theirs = {h.subfamily for g in relatives for h in g.recombinases}
    return {h.subfamily for h in query.recombinases} - theirs


def contigs_of_interest(
    query: GenomeMge, gained: Iterable[str],
    contexts: Mapping[str, MgeContext], novel: set[str],
) -> tuple[dict[str, list[str]], dict[str, list[str]]]:
    """Which query contigs to pull out, and why.

    Two sets, kept apart because they answer different questions: contigs
    carrying an AMR gene the query gained, and contigs carrying a
    recombinase subfamily no relative has.
    """
    with_gained: dict[str, list[str]] = {}
    for symbol in sorted(set(gained)):
        context = contexts.get(symbol)
        if context and context.contig:
            with_gained.setdefault(context.contig, []).append(symbol)

    with_novel: dict[str, list[str]] = {}
    for hit in query.recombinases:
        if hit.subfamily in novel and hit.contig:
            with_novel.setdefault(hit.contig, []).append(hit.subfamily)
    return with_gained, {k: sorted(set(v)) for k, v in with_novel.items()}


def write_contigs(fasta: Path, wanted: Mapping[str, Sequence[str]],
                  dest: Path, note: str) -> int:
    """Copy the named contigs out of an assembly, recording why each is here.

    Returns the number written. Nothing is written when none are wanted, so
    an empty file never suggests a search that found nothing.
    """
    if not wanted:
        return 0
    dest.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if fasta.suffix == ".gz" else open
    written = 0
    with opener(fasta, "rt") as handle, dest.open("w") as out:  # type: ignore[operator]
        keeping = False
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0] if len(line) > 1 else ""
                keeping = name in wanted
                if keeping:
                    written += 1
                    out.write(f">{name} {note}={','.join(wanted[name])}\n")
            elif keeping:
                out.write(line)
    log.info("mge: wrote %d query contig(s) to %s", written, dest.name)
    return written



def _root(parent: dict[str, str], item: str) -> str:
    while parent[item] != item:
        parent[item] = parent[parent[item]]
        item = parent[item]
    return item


def order_columns(columns: Sequence[str],
                  contexts: Mapping[str, Mapping[str, MgeContext]],
                  ) -> list[str]:
    """Column order that keeps genes sharing a contig side by side.

    Two genes are grouped when they sit on one contig in any annotated
    genome, which makes a cassette array or a plasmid's cargo read as one
    block in every row instead of being scattered across the matrix.

    A block sits where its leftmost member sat, so the order stays close to
    the one it was given. Within a block genes follow their order along the
    contig in a single anchor genome -- the one carrying most of the block,
    preferring the query -- because coordinates from different assemblies
    describe different contigs and cannot be averaged or compared.
    """
    order = list(columns)
    place = {symbol: i for i, symbol in enumerate(order)}
    parent = {symbol: symbol for symbol in order}

    for found in contexts.values():
        shared: dict[str, list[str]] = {}
        for symbol, context in found.items():
            if symbol in parent and context.contig:
                shared.setdefault(context.contig, []).append(symbol)
        for members in shared.values():
            for other in members[1:]:
                parent[_root(parent, other)] = _root(parent, members[0])

    blocks: dict[str, list[str]] = {}
    for symbol in order:
        blocks.setdefault(_root(parent, symbol), []).append(symbol)

    def anchor_for(block: Sequence[str]) -> Mapping[str, MgeContext]:
        """The genome carrying most of this block; the query wins ties."""
        best: Mapping[str, MgeContext] = {}
        best_n = 0
        for genome, found in contexts.items():
            n = sum(1 for symbol in block if symbol in found)
            if n > best_n or (n == best_n and genome == "query" and n):
                best, best_n = found, n
        return best

    ordered: list[str] = []
    for block in sorted(blocks.values(),
                        key=lambda b: min(place[s] for s in b)):
        if len(block) == 1:
            ordered += block
            continue
        anchor = anchor_for(block)

        def along_contig(symbol: str,
                         anchor: Mapping[str, MgeContext] = anchor,
                         ) -> tuple[int, str, int, int]:
            context = anchor.get(symbol)
            if context is None:
                # Not in the anchor: keep it after those that are, in the
                # order it came in, rather than invent a position for it.
                return 1, "", 0, place[symbol]
            return 0, context.contig, context.start, place[symbol]

        ordered += sorted(block, key=along_contig)
    return ordered


def shared_contigs(contexts: Mapping[str, MgeContext],
                   ) -> dict[str, list[str]]:
    """Contig -> the AMR genes on it, for contigs carrying more than one."""
    found: dict[str, list[str]] = {}
    for symbol, context in contexts.items():
        if context.contig:
            found.setdefault(context.contig, []).append(symbol)
    return {contig: sorted(symbols) for contig, symbols in found.items()
            if len(symbols) > 1}
