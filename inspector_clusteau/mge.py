"""Mobile-element context for AMR genes, using the proMGE recombinase HMMs.

Per genome: call genes with Prodigal, search the proteins against the
recombinase profiles with HMMER, type each hit from the context markers
around it, decide which contigs look like plasmids, then record what sits
next to each AMR gene. Comparing that between the query and its relatives
is what says whether a gene has moved.

Both tools run in-process, through pyrodigal and pyhmmer. They are the same
Prodigal 2.6.3 and HMMER and were checked to agree with the binaries (see
`call_proteins` and `_hmmsearch`). They are about three times quicker, and
profiles no longer go through a concatenated file, which is where this
module's worst bugs came from.

What proMGE gives is not enough on its own, and that bounds every
conclusion drawn here. The download carries six profiles -- two HUH
relaxase families, three serine recombinase families and cas1 -- with no
tyrosine recombinase and no DDE transposase. Measured against ISEScan over
16 closed genomes (validation/, V2), those six fall inside 6.3% of the IS
elements a dedicated tool calls, and find no integron at all. Two further
profile sets go into the same search:

* Pfam (CC0) for the missing enzyme classes: Phage_integrase for tyrosine
  recombinases, and thirteen DDE/DEDD transposase families. Over the same
  16 genomes this takes IS coverage from 6.3% to 73.0%.
* IntegronFinder's intI_Cterm (GPL-3, as this tool is), because a generic
  tyrosine recombinase model cannot pick an integron integrase out.

With them go a set of context markers -- phage structural genes,
conjugation machinery -- so an element's type can be argued from what sits
beside the recombinase, as proMGE itself argues it, rather than assumed
from the recombinase subfamily. Where no marker is in range the type is
reported as unresolved.

Absence of a hit is still weaker evidence than presence. 27% of the IS
elements ISEScan calls draw no protein hit here at all, because it also
calls elements from their terminal inverted repeats.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import logging
import re
import tarfile
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import cast

import pyhmmer
import pyrodigal
import requests

from inspector_clusteau import artifacts, fasta
from inspector_clusteau.errors import ExternalToolError
from inspector_clusteau.fetch import download
from inspector_clusteau.models import (
    QUERY,
    AmrElement,
    GenomeMge,
    Marker,
    MgeContext,
    Recombinase,
    Replicon,
)

log = logging.getLogger(__name__)

#: proMGE's recombinase profiles. The MD5 is the one the site publishes
#: beside the file, checked on every fresh download.
HMM_URL = "https://promge.embl.de/data/hmms.tgz"
HMM_MD5 = "376b03ee2c4d19b9232da7c51cade8e9"

#: InterPro serves one Pfam profile at a time, which is how the families
#: below are fetched: the whole of Pfam-A is 1.5 GB and all but a handful
#: of it is irrelevant here. Pfam is CC0 (Mistry et al. 2021, NAR 49:D412).
PFAM_URL = "https://www.ebi.ac.uk/interpro/api/entry/pfam/{accession}/?annotation=hmm"

#: IntegronFinder's integron-integrase profile, pinned to a release tag
#: and checked against its MD5. GPL-3, the same licence as this tool
#: (Neron et al. 2022, Microorganisms 10:700).
INTI_URL = ("https://raw.githubusercontent.com/gem-pasteur/Integron_Finder/"
            "v2.0.6/integron_finder/data/Models/integron_integrase.hmm")
INTI_MD5 = "60ab3c6b1afb88ef9bc03baf83485f60"

#: Pfam accession -> (profile name, the subfamily we report it as).
#:
#: The two enzyme classes proMGE's distributed set omits.
#: `Phage_integrase` is the tyrosine recombinase catalytic domain, shared
#: by phage integrases, integron integrases and many ICEs, so it cannot
#: name an element type on its own; hence `intI_Cterm` as well. The rest
#: are DDE and DEDD transposases, the enzymes of insertion sequences and
#: the Tn3 family.
#:
#: Pfam's Y1_Tnp and Y2_Tnp map onto proMGE's huh_y1 and huh_y2 instead
#: of getting names of their own. They cover the same HUH families, and a
#: second label would split one finding in two.
PFAM_ENZYMES: dict[str, tuple[str, str]] = {
    "PF00589": ("Phage_integrase", "tyr_rec"),
    "PF01609": ("DDE_Tnp_1", "dde_tnp"),
    "PF13586": ("DDE_Tnp_1_2", "dde_tnp"),
    "PF13701": ("DDE_Tnp_1_4", "dde_tnp"),
    "PF13610": ("DDE_Tnp_IS240", "dde_tnp"),
    "PF13358": ("DDE_3", "dde_tnp"),
    "PF01548": ("DEDD_Tnp_IS110", "dde_tnp"),
    "PF02371": ("Transposase_20", "dde_tnp"),
    "PF00872": ("Transposase_mut", "dde_tnp"),
    "PF12762": ("DDE_Tnp_IS1595", "dde_tnp"),
    "PF03400": ("DDE_Tnp_IS1", "dde_tnp"),
    "PF01526": ("DDE_Tnp_Tn3", "dde_tnp"),
    "PF07592": ("DDE_Tnp_ISAZ013", "dde_tnp"),
    "PF00665": ("rve", "dde_tnp"),
    "PF01797": ("Y1_Tnp", "huh_y1"),
    "PF04986": ("Y2_Tnp", "huh_y2"),
}

#: Pfam accession -> (profile name, which kind of element it evidences).
#:
#: Not recombinases. These are the genes proMGE uses to tell a prophage
#: from a conjugative element: the structural proteins a phage needs to
#: build a particle, the machinery a plasmid needs to conjugate. A
#: recombinase with one in range can be typed, one without cannot.
PFAM_MARKERS: dict[str, tuple[str, str]] = {
    "PF03354": ("TerL_ATPase", "phage"),
    "PF03237": ("Terminase_6N", "phage"),
    "PF04860": ("Phage_portal", "phage"),
    "PF05065": ("Phage_capsid", "phage"),
    "PF06199": ("Phage_tail_2", "phage"),
    "PF03135": ("CagE_TrbE_VirB", "conjugation"),
    "PF02534": ("T4SS-DNA_transf", "conjugation"),
    "PF12696": ("TraG-D_C", "conjugation"),
    "PF07916": ("TraG_N", "conjugation"),
}

#: Which element type each kind of context marker argues for.
MARKER_TYPES: dict[str, str] = {
    "phage": "Phage",
    "conjugation": "Conjugative_element",
}

#: How far a context marker may sit from a recombinase and still speak for
#: it. Kept separate from DEFAULT_WINDOW, which is about AMR genes: this
#: one is about how far apart the parts of one element lie, and a prophage
#: or an ICE runs to tens of kilobases.
MARKER_WINDOW = 25_000

#: The profile name inside IntegronFinder's HMM.
INTI_PROFILE = "intI_Cterm"

#: Profile name inside each HMM -> the subfamily its hits are reported as.
#: A profile missing from here is reported under its own name, which is
#: how a gap in this map shows up in the output.
PROFILE_SUBFAMILY: dict[str, str] = {
    # proMGE's own six.
    "huh_y1": "huh_y1",
    "huh_y2": "huh_y2",
    "c1_n1ser": "ser_tn",
    "c2_n1ser": "ser_ce",
    "c3_n1ser": "ser_lsr",
    "Casposons": "cas1",
    # Added here, not from proMGE: see INTI_URL and PFAM_ENZYMES.
    INTI_PROFILE: "intI",
    **dict(PFAM_ENZYMES.values()),
}

#: Profiles that find elements well but say little about whether a given
#: AMR gene is mobile, so they are reported and not used as context.
#:
#: `rve` is the retroviral integrase core. It is the single most
#: productive profile in the set -- dropping it costs 21.6 points of IS
#: coverage, 76.8% to 55.2% -- because IS3-family transposases carry an
#: rve-like domain. It is also the least specific, matching retroelement
#: integrases and domesticated transposase relics, and excluding it from
#: AMR association alone gains 6 points of specificity (V9). So it is
#: kept for what it is good at and withheld from what it is not.
CONTEXT_EXCLUDED = frozenset({"rve"})

#: Reporting threshold for the profile search, as `hmmsearch -E` takes it.
#: Hits are then filtered on each profile's own gathering cutoff, so this
#: only bounds what the search bothers to report.
MAX_EVALUE = 1e-3

#: The element type of a recombinase with no context marker in range. It
#: is not a failure: it says the element is real and its type is
#: unestablished, which is more honest than naming the subfamily's usual
#: type.
UNRESOLVED = "Unresolved"

#: How far from an AMR gene a recombinase still counts as its context,
#: for a subfamily with no window of its own (see SUBFAMILIES).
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


@dataclass(frozen=True)
class Subfamily:
    """Everything the calling rules know about one recombinase subfamily."""

    #: How the report names the enzyme.
    enzyme: str
    #: The element types proMGE associates with the subfamily. Exactly one
    #: means the enzyme settles the type. Several means proMGE tells them
    #: apart by what sits beside the recombinase, and so does `classify`.
    types: tuple[str, ...]
    #: How far from an AMR gene a hit still counts as that gene's context.
    window: int = DEFAULT_WINDOW
    #: How specific a claim a hit makes, for choosing between two profiles
    #: that hit one protein. 1 is a family-level call.
    specificity: int = 1
    #: A mobility gene a plasmid is expected to carry: a relaxase or a
    #: conjugative-element recombinase. A transposase says nothing about
    #: the replicon it sits on.
    marks_plasmid: bool = False

    @property
    def settled(self) -> bool:
        """Whether the enzyme alone names the element type."""
        return len(self.types) == 1

    @property
    def is_tn(self) -> bool:
        """An insertion sequence or transposon enzyme, and nothing else."""
        return self.types == ("IS_Tn",)


#: The subfamilies hits are reported as, and the rules each one follows.
#:
#: Types. `ser_ce`, `ser_lsr` and `tyr_rec` serve several element types
#: and are typed from context markers. Measured over 16 closed genomes
#: (validation/, V2), reading their type off the subfamily was
#: corroborated for only 10 of 42 `ser_ce` hits and 1 of 8 `ser_lsr`,
#: which is why it is not done. For the rest the enzyme is the answer: a
#: DDE transposase belongs to an IS or a Tn and to nothing else, and
#: `intI` is integron-specific by construction, being the C-terminal
#: motif that distinguishes integron integrases from the tyrosine
#: recombinases they otherwise resemble.
#:
#: Windows. One window cannot serve every element: an IS is 0.7-2.5 kb
#: and an ICE 20-100+ kb, two orders of magnitude apart. Swept per
#: subfamily group over 909 AMR genes in 45 closed genomes (validation/,
#: V9), scored against real plasmid carriage:
#:
#:     group          best window   sens    spec    PPV
#:     IS_Tn                8 kb   0.830   0.777   0.626
#:     intI                60 kb   0.507   0.955   0.836
#:     ser_ce              60 kb   0.656   0.903   0.752
#:     tyr_rec             60 kb   0.638   0.662   0.459
#:
#: `intI` and `ser_ce` tolerate a wide window almost for free -- integron
#: specificity holds at 0.955 from 1 kb to 60 kb, because intI occurs in
#: nothing but integrons -- while IS_Tn pays for every extra kilobase.
#: IS_Tn is set to 8 kb rather than its nominal best of 20 kb: the two
#: score J +0.607 and +0.610, and 8 kb carries 6.5 points more precision.
#: The wide optimum is also an artefact worth distrusting -- plasmids are
#: IS-dense, so a wide window detects "IS-rich region" rather than "this
#: IS carries this gene". `tyr_rec` keeps the 25 kb default rather than
#: its nominal 60 kb: its PPV never passes 0.46 at any width, so buying
#: sensitivity there buys mostly noise.
#:
#: Specificity. Score alone is the wrong tie-break between two profiles
#: on one protein. `Phage_integrase` is the catalytic domain every
#: tyrosine recombinase carries, so it hits an integron integrase harder
#: than the integron-specific `intI_Cterm`: bit score 221 against 80 on
#: the same protein in testing. Taking the better score reported every
#: integron integrase as an unidentified tyrosine recombinase -- 497
#: `tyr_rec` hits and not one `intI`. So `intI`, which names one element
#: type on its own, outranks a family-level call, and the bare `tyr_rec`
#: domain ranks below one; score only separates equals.
SUBFAMILIES: dict[str, Subfamily] = {
    "huh_y1": Subfamily("HUH relaxase/transposase", ("IS_Tn",),
                        window=8_000, marks_plasmid=True),
    "huh_y2": Subfamily("HUH relaxase/transposase", ("IS_Tn",),
                        window=8_000, marks_plasmid=True),
    "ser_tn": Subfamily("serine recombinase", ("IS_Tn",), window=8_000),
    "dde_tnp": Subfamily("DDE transposase", ("IS_Tn",), window=8_000),
    "ser_ce": Subfamily("serine recombinase",
                        ("Conjugative_element", "Mobility_island"),
                        window=60_000, marks_plasmid=True),
    "ser_lsr": Subfamily("serine recombinase (large)",
                         ("Phage", "Phage_like")),
    "cas1": Subfamily("cas1", ("Casposon",)),
    "intI": Subfamily("integron integrase", ("Integron",),
                      window=60_000, specificity=2),
    "tyr_rec": Subfamily("tyrosine recombinase",
                         ("Phage", "Integron", "Conjugative_element",
                          "Mobility_island"),
                         specificity=0),
}


def rules_for(name: str) -> Subfamily:
    """The rules for a subfamily; one not in the table claims nothing."""
    return SUBFAMILIES.get(name) or Subfamily(enzyme="recombinase", types=())


#: A replicon longer than this is not treated as a candidate plasmid. Well
#: above the usual range, so it excludes only chromosomes.
MAX_PLASMID_BP = 1_000_000

_PRODIGAL_COORDS = re.compile(r"^(\S+)\s+#\s+(\d+)\s+#\s+(\d+)\s+#\s+(-?1)")
#: The sequence half of Prodigal's `ID=<sequence>_<gene>` attribute.
_ID_SERIAL = re.compile(r"ID=\d+_")


@dataclass(frozen=True)
class Profiles:
    """The HMM profiles to search with, and the cutoff each one carries."""

    #: The profile files as their publishers wrote them, one or more
    #: profiles each. They are never concatenated: pyhmmer reads each file
    #: in turn, so line endings and trailing newlines inside other people's
    #: files cannot combine into something a parser rejects.
    paths: tuple[Path, ...]
    #: Profile name -> the gathering score a hit has to clear.
    cutoffs: Mapping[str, float]
    #: Profile name -> kind, for the profiles that are context markers
    #: rather than recombinases. A hit on one is evidence about an
    #: element's type, not a mobility gene in its own right.
    markers: Mapping[str, str]
    #: Identifies the whole set. Part of the search's cache key, so adding
    #: a profile invalidates earlier results.
    digest: str

    def load(self) -> list[pyhmmer.plan7.HMM]:
        """Read every profile, as objects the caller alone owns.

        Fresh objects per call: genomes are annotated concurrently, and handing
        the same profiles to two searches would share state across threads.
        Parsing all of them costs about 20 ms.
        """
        return _load(self.paths)


def _load(paths: Iterable[Path]) -> list[pyhmmer.plan7.HMM]:
    found: list[pyhmmer.plan7.HMM] = []
    for path in paths:
        with pyhmmer.plan7.HMMFile(path) as handle:
            found.extend(handle)
    return found


def _profile_name(hmm: pyhmmer.plan7.HMM) -> str:
    """A profile's NAME, which pyhmmer hands back as bytes."""
    name = hmm.name
    return name.decode() if isinstance(name, bytes) else str(name)


def _fetch_pfam(session: requests.Session, home: Path) -> None:
    """Fetch one HMM per Pfam family into `home`, skipping any already there.

    One request per family: InterPro serves them individually, and the
    alternative is a 1.5 GB download for sixteen profiles. A family that
    cannot be fetched is warned about and skipped. The tool still works
    with fewer profiles, it just sees less.
    """
    wanted = {**PFAM_ENZYMES, **PFAM_MARKERS}
    missing = {acc: name for acc, (name, _) in wanted.items()
               if not (home / f"{acc}.hmm").exists()}
    if not missing:
        return
    log.info("mge: fetching %d Pfam profiles for transposases, integrases "
             "and element markers (first run only)", len(missing))
    for accession, name in sorted(missing.items()):
        target = home / f"{accession}.hmm"
        archive = home / f"{accession}.hmm.gz"
        try:
            download(session, PFAM_URL.format(accession=accession), archive)
            raw = gzip.decompress(archive.read_bytes())
            text = raw.decode(errors="replace")
        except (OSError, ValueError, requests.RequestException) as exc:
            log.warning("mge: could not fetch Pfam %s (%s): %s; "
                        "continuing without it", accession, name, exc)
            continue
        finally:
            archive.unlink(missing_ok=True)
        if f"NAME  {name}" not in text:
            log.warning("mge: Pfam %s is not the expected profile %s; "
                        "continuing without it", accession, name)
            continue
        target.write_bytes(raw)


def _fetch_inti(session: requests.Session, home: Path) -> None:
    """Fetch IntegronFinder's integron-integrase profile, pinned by MD5.

    The published file is HMMER3/b [3.0 | March 2010], which HMMER 3.4 will
    not read alongside current ones. pyhmmer reads it and writes the
    current format, so it is stored converted. The MD5 is checked against
    the bytes as published, before conversion.
    """
    target = home / "intI.hmm"
    if target.exists():
        return
    staged = home / "intI.hmm.part"
    log.info("mge: fetching the integron-integrase HMM (first run only)")
    try:
        download(session, INTI_URL, staged)
        raw = staged.read_bytes()
        digest = hashlib.md5(raw).hexdigest()
        if digest != INTI_MD5:
            log.warning("mge: integron-integrase HMM does not match its "
                        "pinned MD5 (got %s); continuing without it", digest)
            return
        converted = io.BytesIO()
        with pyhmmer.plan7.HMMFile(io.BytesIO(raw)) as handle:
            for hmm in handle:
                hmm.write(converted)
        if not converted.getvalue():
            log.warning("mge: the integron-integrase download carries no "
                        "profile; continuing without it")
            return
        target.write_bytes(converted.getvalue())
    except (OSError, ValueError, EOFError,
            requests.RequestException) as exc:
        log.warning("mge: could not read the integron-integrase HMM: %s; "
                    "continuing without it", exc)
    finally:
        staged.unlink(missing_ok=True)


def profiles(session: requests.Session, cache: Path) -> Profiles:
    """Fetch (once) and prepare every profile the search uses.

    proMGE's recombinases, the Pfam families proMGE omits, and
    IntegronFinder's intI model. Each is cached, so this is a first-run
    cost. They stay separate files and are read into one list per search,
    which is why the gathering thresholds come from each profile's own
    record rather than from counting `GA` lines in a concatenated file.
    """
    home = cache / "promge"
    unpacked = home / "hmm"
    if not any(unpacked.glob("*.hmm")):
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
        unpacked.mkdir(parents=True, exist_ok=True)
        with tarfile.open(archive) as tar:
            for member in tar.getmembers():
                name = Path(member.name).name
                if not member.isfile() or not name.endswith(".hmm"):
                    continue
                handle = tar.extractfile(member)
                if handle is not None:
                    (unpacked / name).write_bytes(handle.read())
        archive.unlink(missing_ok=True)

    # The added profiles live beside the proMGE set. Re-checked every run,
    # so one that failed to fetch earlier is picked up later.
    extra = home / "extra"
    extra.mkdir(parents=True, exist_ok=True)
    _fetch_pfam(session, extra)
    _fetch_inti(session, extra)
    paths = [*sorted(unpacked.glob("*.hmm")), *sorted(extra.glob("*.hmm"))]
    if not paths:
        raise ExternalToolError(f"no HMM profiles under {home}")

    # The set's identity, for the search cache key: each profile's bytes
    # under its filename, in a fixed order.
    fingerprint = hashlib.sha256()
    for path in paths:
        fingerprint.update(f"{len(path.name)}:{path.name}".encode())
        fingerprint.update(hashlib.sha256(path.read_bytes()).digest())

    scores: dict[str, float] = {}
    bare: list[str] = []
    for hmm in _load(paths):
        name = _profile_name(hmm)
        gathering = hmm.cutoffs.gathering1
        if hmm.cutoffs.gathering_available() and gathering is not None:
            scores[name] = float(gathering)
        else:
            # Every profile used here publishes one. Without it the search
            # has no threshold to apply and would either report noise or,
            # as the code below would have it, nothing at all -- so say so
            # rather than return a profile that is quietly inert.
            bare.append(name)
    if bare:
        raise ExternalToolError(
            f"{len(bare)} HMM profile(s) under {home} carry no gathering "
            f"threshold ({', '.join(sorted(bare))}); not using them")

    markers = {name: kind for name, kind in PFAM_MARKERS.values()
               if name in scores}
    unknown = set(scores) - set(PROFILE_SUBFAMILY) - set(markers)
    if unknown:
        log.warning("mge: profiles not in the known subfamily map: %s",
                    ", ".join(sorted(unknown)))
    log.info("mge: %d recombinase/transposase profiles and %d context "
             "markers", len(scores) - len(markers), len(markers))
    return Profiles(tuple(paths), scores, markers,
                    fingerprint.hexdigest()[:16])


def _sequences(assembly: Path) -> list[tuple[str, str]]:
    """(contig, sequence) per record, in the order the file gives them."""
    return [(fasta.contig_name(defline), sequence)
            for defline, sequence in fasta.records(assembly) if defline]


def _translate(assembly: Path, dest: Path) -> None:
    """Call genes on every contig and write Prodigal's protein FASTA."""
    records = _sequences(assembly)
    if not records:
        raise ExternalToolError(f"{assembly} holds no sequence to translate")
    finder = pyrodigal.GeneFinder()
    try:
        # Trained on the whole assembly, as `prodigal` is when handed one
        # genome: training per contig would fit a draft's fragments
        # separately and shift the model.
        finder.train(*[seq for _, seq in records])
    except ValueError as exc:
        # Prodigal needs 20 kb to train. Plasmid-only or tiny inputs hit
        # this, and the message names the real problem.
        raise ExternalToolError(
            f"cannot call genes in {assembly.name}: {exc}") from exc
    with dest.open("w") as handle:
        for index, (name, seq) in enumerate(records, start=1):
            block = io.StringIO()
            finder.find_genes(seq).write_translations(block, name)
            # pyrodigal numbers the ID= attribute from a counter held on
            # the GeneFinder, so its value depends on how many sequences
            # that finder has seen. Setting it from the contig's position
            # keeps the file identical to Prodigal's and, more to the
            # point, byte-stable: `search` keys its cache on this file's
            # digest, so a drifting attribute would miss it every run.
            handle.write(_ID_SERIAL.sub(f"ID={index}_", block.getvalue()))


def call_proteins(assembly: Path, workdir: Path,
                  store: artifacts.Store | None = None) -> Path:
    """Translate an assembly's genes with pyrodigal.

    pyrodigal is Prodigal 2.6.3 as a library, and agrees with the binary:
    over the 16 genomes in validation/bench_subset the two call the same
    61,149 proteins with byte-identical sequences, differing in 25 deflines
    and only in `gc_cont`, by one part in a thousand. It is about three
    times quicker (16.4 s against 52.0 s for those 16).

    With `store`, a genome already translated by the same pyrodigal is read
    back.
    """
    def produce(dest: Path) -> None:
        _translate(assembly, dest)

    if store is None:
        workdir.mkdir(parents=True, exist_ok=True)
        faa = workdir / f"{assembly.name}.faa"
        produce(faa)
        return faa
    return store.run(
        "prodigal",
        artifacts.key([artifacts.digest(assembly),
                       f"pyrodigal {pyrodigal.__version__}"]),
        ".faa", produce, what=assembly.name)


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


def _hmmsearch(faa: Path, prof: Profiles, dest: Path, threads: int) -> None:
    """Search the proteins against every profile, in HMMER's tblout format.

    pyhmmer runs HMMER's own pipeline in-process and writes the same
    `--tblout` table, so the cached artifact and the parser below are
    unchanged from the subprocess days. Over 5,278 proteins against 32
    profiles it returns exactly the hits `hmmsearch` does, at the same
    scores, in 0.14 s against 0.43 s.

    Its writer also keeps the reporting threshold honest: a `TopHits`
    collection holds matches below the threshold too, so iterating without
    checking `reported` adds a handful of hits per genome that `hmmsearch`
    would never list.
    """
    alphabet = pyhmmer.easel.Alphabet.amino()
    with pyhmmer.easel.SequenceFile(faa, digital=True,
                                    alphabet=alphabet) as handle:
        proteins = handle.read_block()
    with dest.open("wb") as out:
        header = True
        # The block is what pyhmmer's own fast path takes; its type stubs
        # ask for a plainer iterable of sequences than read_block returns.
        targets = cast("Iterable[pyhmmer.easel.DigitalSequence]", proteins)
        for top in pyhmmer.hmmsearch(prof.load(), targets,
                                     cpus=max(1, threads), E=MAX_EVALUE):
            top.write(out, format="targets", header=header)
            header = False


def search(faa: Path, prof: Profiles, workdir: Path,
           store: artifacts.Store | None = None, threads: int = 2
           ) -> tuple[list[Recombinase], list[Marker]]:
    """Profile hits over the gathering cutoff each profile carries.

    Returns the recombinases and transposases, and separately the context
    markers, which are not mobility genes but say what kind of element the
    mobility genes belong to. The recombinases come back untyped: deciding
    the element each belongs to is `classify`'s job.

    The cutoff is applied to the full-sequence score. proMGE publishes no
    thresholds, but every profile stores a GA line whose sequence and
    domain values are equal; requiring the domain score to clear it too (as
    `hmmsearch --cut_ga` does) would drop real multi-domain matches.
    """
    def produce(dest: Path) -> None:
        _hmmsearch(faa, prof, dest, threads)

    if store is None:
        workdir.mkdir(parents=True, exist_ok=True)
        table = workdir / f"{faa.stem}.tbl"
        produce(table)
    else:
        table = store.run(
            "hmmsearch",
            # The profile set is part of the answer, so its checksum is
            # part of the key: adding a profile means a new search.
            artifacts.key([artifacts.digest(faa),
                           f"pyhmmer {pyhmmer.__version__}",
                           HMM_MD5, prof.digest]),
            ".tbl", produce, what=faa.name)

    def rank(hit: Recombinase) -> tuple[int, float]:
        return rules_for(hit.subfamily).specificity, hit.score

    coords = _proteins(faa)
    hits: dict[str, Recombinase] = {}
    markers: dict[str, Marker] = {}
    for line in table.read_text().splitlines():
        if line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) < 6:
            continue
        protein, model, score = fields[0], fields[2], float(fields[5])
        if score < prof.cutoffs.get(model, float("inf")):
            continue
        contig, start, stop = coords.get(protein, ("", 0, 0))
        if model in prof.markers:
            current = markers.get(protein)
            if current is None or current.score < score:
                markers[protein] = Marker(
                    protein=protein, contig=contig, start=start, stop=stop,
                    model=model, kind=prof.markers[model], score=score)
            continue
        hit = Recombinase(
            protein=protein, contig=contig, start=start, stop=stop,
            model=model, subfamily=PROFILE_SUBFAMILY.get(model, model),
            mge_class=UNRESOLVED, score=score)
        # One protein can clear more than one profile. Keep the most
        # specific call, and the best score among equally specific ones.
        kept = hits.get(protein)
        if kept is None or rank(hit) > rank(kept):
            hits[protein] = hit
    return (sorted(hits.values(), key=lambda h: (h.contig, h.start)),
            sorted(markers.values(), key=lambda m: (m.contig, m.start)))


def classify(hits: Sequence[Recombinase], markers: Sequence[Marker],
             window: int = MARKER_WINDOW) -> list[Recombinase]:
    """Decide each recombinase's element type from what sits beside it.

    The one place an element type is decided. The type is not read off
    the subfamily, which V2 measured as the weakest claim the tool made: of
    42 `ser_ce` hits, usually conjugative elements, 10 had conjugation
    machinery nearby and 3 had phage structural genes instead.

    Three outcomes. Where the enzyme settles the type (a DDE transposase is
    an IS or a Tn, an intI is an integron) it is kept. Where markers are in
    range they name the type and `basis` records which. Otherwise the type
    is `Unresolved`: the recombinase is still reported and nothing is
    claimed about the element around it.

    A marker is evidence, not proof. IS elements cluster on conjugative
    plasmids, so a transposase near a T4SS need not belong to it, which is
    why `basis` is carried through to the report.
    """
    by_contig: dict[str, list[Marker]] = {}
    for marker in markers:
        by_contig.setdefault(marker.contig, []).append(marker)

    typed = []
    for hit in hits:
        rules = rules_for(hit.subfamily)
        if rules.settled:
            typed.append(replace(hit, mge_class=rules.types[0],
                                 basis="enzyme class"))
            continue
        near = Counter(
            marker.kind for marker in by_contig.get(hit.contig, ())
            if max(marker.start - hit.stop, hit.start - marker.stop, 0)
            <= window and marker.kind)
        if not near:
            typed.append(replace(hit, mge_class=UNRESOLVED,
                                 basis="no marker in range"))
            continue
        # Both kinds in range happens on elements that carry each other,
        # an ICE inside a prophage region for instance. Take the better
        # supported one and say it was mixed, rather than pick silently.
        (kind, count), = near.most_common(1)
        basis = f"{kind} genes nearby"
        if len(near) > 1:
            basis += f" ({count} of {sum(near.values())} markers)"
        typed.append(replace(hit, mge_class=MARKER_TYPES[kind], basis=basis))
    return typed


def _contigs(assembly: Path) -> dict[str, tuple[int, str]]:
    """Contig -> (length, defline), reading the FASTA once."""
    return {fasta.contig_name(defline): (len(sequence), defline)
            for defline, sequence in fasta.records(assembly) if defline}


def replicons(assembly: Path,
              recombinases: Sequence[Recombinase]) -> dict[str, Replicon]:
    """Decide what each contig is.

    Two signals, kept apart so it is visible which one spoke. A defline
    saying "plasmid" is NCBI's own call and is taken as fact. Otherwise a
    short contig carrying a relaxase or a conjugative-element recombinase
    is plasmid-like: a heuristic, and one that reuses the very hits the AMR
    context is built from, so it is evidence of mobility rather than an
    independent second opinion. Everything else on a draft is unplaced.
    """
    mobility = {h.contig for h in recombinases
                if rules_for(h.subfamily).marks_plasmid}
    found = {}
    for name, (length, defline) in _contigs(assembly).items():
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
        elif name in mobility:
            kind, basis = "plasmid-like", "mobility gene"
        else:
            kind, basis = "unplaced", ""
        found[name] = Replicon(name=name, length=length, kind=kind, basis=basis)
    return found


def annotate(accession: str, assembly: Path, prof: Profiles, workdir: Path,
             store: artifacts.Store | None = None, *,
             threads: int = 2) -> GenomeMge:
    """Call genes, find recombinases and classify contigs for one assembly.

    `threads` is what the profile search may use. Gene calling is single
    threaded: pyrodigal can split a search across contigs, but training is
    one pass over the whole assembly and dominates, so on a 628-contig
    draft eight threads saved nothing measurable (1.58 s against 1.61 s).
    """
    faa = call_proteins(assembly, workdir, store)
    hits, markers = search(faa, prof, workdir, store, threads=threads)
    hits = classify(hits, markers)
    found = replicons(assembly, hits)
    plasmids = sum(1 for r in found.values()
                   if r.kind in ("plasmid", "plasmid-like"))
    log.debug("%s: %d recombinase hits (%d typed from context), "
              "%d context markers, %d plasmid(-like) contigs",
              accession, len(hits),
              sum(1 for h in hits if h.basis.endswith("nearby")),
              len(markers), plasmids)
    return GenomeMge(accession=accession, replicons=found,
                     recombinases=tuple(hits), markers=tuple(markers))


def window_for(subfamily: str, window: int | None = None) -> int:
    """How far this subfamily reaches: `window` if given, else its own."""
    return rules_for(subfamily).window if window is None else window


def _flanking_pair(hits: Sequence[Recombinase], element: AmrElement,
                   window: int | None) -> frozenset[str]:
    """Profiles with a copy each side of `element`: a composite transposon.

    An insertion sequence mobilises cargo by bracketing it, two copies of
    the same element either side, as IS26 does. A single nearby transposase
    may be moving nothing. Over 909 AMR genes (validation/, V9), requiring
    the pair is the largest single precision gain available: specificity
    0.526 -> 0.681 at a flat 25 kb window.
    """
    left, right = set(), set()
    for hit in hits:
        if not rules_for(hit.subfamily).is_tn:
            continue
        gap = max(hit.start - element.stop, element.start - hit.stop, 0)
        if gap > window_for(hit.subfamily, window):
            continue
        if hit.stop <= element.start:
            left.add(hit.model)
        elif hit.start >= element.stop:
            right.add(hit.model)
    return frozenset(left & right)


def contexts(genome: GenomeMge, elements: Iterable[AmrElement],
             window: int | None = None) -> list[MgeContext]:
    """The nearest qualifying recombinase to each AMR gene.

    Three rules, each measured in V9:

    * how far a recombinase may sit depends on the element it implies,
      since they differ in size by two orders of magnitude, unless
      `window` forces one flat distance for everything;
    * an IS or Tn transposase counts only with a copy of the same profile
      on the other side of the gene, the arrangement that mobilises cargo;
    * profiles in `CONTEXT_EXCLUDED` are not used here at all.

    Together they score 0.915 sensitivity and 0.713 specificity against
    real plasmid carriage, where one flat 25 kb window over the same hits
    scores 0.989 and 0.526.
    """
    by_contig: dict[str, list[Recombinase]] = {}
    for hit in genome.recombinases:
        by_contig.setdefault(hit.contig, []).append(hit)

    found = []
    for element in elements:
        if not element.symbol:
            continue
        replicon = genome.replicons.get(element.contig)
        here = by_contig.get(element.contig, ())
        paired = _flanking_pair(here, element, window)
        nearest, distance = None, -1
        for hit in here:
            if hit.model in CONTEXT_EXCLUDED:
                continue
            if rules_for(hit.subfamily).is_tn and hit.model not in paired:
                # A lone transposase beside the gene: present, but not
                # the arrangement that would have moved it.
                continue
            gap = max(hit.start - element.stop, element.start - hit.stop, 0)
            if gap <= window_for(hit.subfamily, window) and (
                    distance < 0 or gap < distance):
                nearest, distance = hit, gap
        # With no hit, check whether the window even fits on the contig:
        # a gene near a break has unexamined sequence beside it. Judged at
        # the nominal window, since the per-type ones differ and this is a
        # heuristic warning rather than part of the call.
        nominal = window if window is not None else DEFAULT_WINDOW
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
            near_edge=nearest is None and length > 0 and edge < nominal))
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
    #: "same", "different", "query only" or "inconclusive".
    verdict: str
    note: str = ""
    #: Empty when the finding stands on its own; otherwise why it does not.
    caveat: str = ""


@dataclass(frozen=True)
class Findings:
    """What --mge adds to one query's comparison. Empty when it did not run.

    Both mappings are keyed by genome name, the query's own under
    `models.QUERY`.
    """

    #: The annotation of each genome that could be annotated.
    genomes: Mapping[str, GenomeMge] = field(default_factory=dict)
    #: Per genome, the context of each AMR gene compared.
    contexts: Mapping[str, Mapping[str, MgeContext]] = field(
        default_factory=dict)
    #: Each query gene's context against the relatives'.
    diffs: Sequence[ContextDiff] = ()

    @property
    def changed(self) -> set[str]:
        """Query genes whose context is not the relatives', firmly or not."""
        return {d.symbol for d in self.diffs if d.verdict != "same"}


def _plasmid(context: MgeContext) -> bool:
    return context.replicon in ("plasmid", "plasmid-like")


def association(context: MgeContext) -> tuple[bool, str]:
    """The element a gene is associated with, as comparisons judge it.

    Not the replicon word: a draft relative's chromosomal contig is only
    ever "unplaced", so comparing those words would mark every intrinsic
    chromosomal gene as different whenever the query is complete.
    Plasmid-or-not and the element class are the parts that mean
    something.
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


def _ranked(counts: Counter[str]) -> list[tuple[str, int]]:
    """Counted labels, commonest first, ties broken by the label.

    `Counter.most_common` leaves ties in insertion order, which here is
    whatever order the relatives were listed in. Breaking on the label
    keeps the report independent of that.
    """
    return sorted(counts.items(), key=lambda item: (-item[1], item[0]))


def compare(query: Mapping[str, MgeContext],
            relatives: Mapping[str, Mapping[str, MgeContext]],
            fragmented: Mapping[str, str] | None = None,
            *, show_all: bool = False) -> list[ContextDiff]:
    """Flag query AMR genes whose MGE context differs from the relatives'.

    Per gene symbol, against the commonest context among the relatives
    carrying it. Relatives annotated but lacking the gene say nothing about
    its context and are not counted.

    Commonest can be a tie, meaning the relatives disagree: with two
    carrying the gene on a plasmid transposon and two on an unplaced
    integron, a query matching either is not the odd one out. The query is
    called "same" when its context is any of the tied commonest.

    A difference resting on an absence (no recombinase found, or no
    relative carrying the gene) drops to "inconclusive" when the assemblies
    cannot support it: a fragmented draft, or a gene close enough to a
    contig end that the window runs off the sequence. `show_all` keeps the
    confident verdict regardless.
    """
    fragmented = fragmented or {}
    diffs = []
    for symbol, context in sorted(query.items()):
        carried = [found[symbol] for found in relatives.values()
                   if symbol in found]
        counts = Counter(c.label for c in carried)
        summary = "; ".join(f"{label} x{n}" for label, n in _ranked(counts))

        if not carried:
            verdict, note = "query only", "no annotated relative carries it"
        else:
            axes = Counter(association(c) for c in carried)
            commonest = max(axes.values())
            modal = {axis for axis, n in axes.items() if n == commonest}
            if association(context) in modal:
                verdict, note = "same", ""
            else:
                verdict = "different"
                # Named against the commonest arrangement. Where several
                # are equally common the element type decides, so the
                # name matches the first context the summary lists
                # rather than whichever relative came first.
                modal_plasmid, modal_class = min(
                    axes.items(),
                    key=lambda item: (-item[1], item[0][1],
                                      not item[0][0]))[0]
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

    Two sets, for two questions: contigs carrying an AMR gene the query
    gained, and contigs carrying a recombinase subfamily no relative has.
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


def write_contigs(assembly: Path, wanted: Mapping[str, Sequence[str]],
                  dest: Path, note: str) -> int:
    """Copy the named contigs out of an assembly, recording why each is here.

    Returns the number written. Nothing is written when none are wanted, so
    an empty file never looks like a search that found nothing.
    """
    if not wanted:
        return 0
    dest.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    with fasta.open_text(assembly) as handle, dest.open("w") as out:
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
    genome, so a cassette array or a plasmid's cargo reads as one block in
    every row instead of scattering across the matrix.

    A block sits where its leftmost member sat, keeping the order close to
    the one given. Within a block, genes follow their order along the
    contig in a single anchor genome: the one carrying most of the block,
    preferring the query. Coordinates from different assemblies describe
    different contigs and cannot be averaged.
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
            if n > best_n or (n == best_n and genome == QUERY and n):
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
