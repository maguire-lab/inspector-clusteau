# inspector-clusteau

<img src="docs/logo.webp" width="170" align="right">

[![CI](https://github.com/maguire-lab/inspector-clusteau/actions/workflows/ci.yml/badge.svg)](https://github.com/maguire-lab/inspector-clusteau/actions/workflows/ci.yml)

Find the closest **NCBI Pathogen Detection** relatives of a local query genome,
then summarise what is known about them: where and when they were collected,
how their resistance genes compare with the query's, and any measured
antimicrobial susceptibility (AST) phenotypes they carry.

***Note:** if you need this routinely and in near real-time, the better route is
to upload your bacterial data to NCBI and request inclusion in Pathogen
Detection, which then does the clustering for you. See this
[page](https://www.ncbi.nlm.nih.gov/pathogens/submit-data/) for details.*

`inspector-clusteau` works entirely from the NCBI Pathogen Detection FTP site
and the NCBI datasets API:

1. Download one representative genome from each PD cluster in the organism
   group. The representative is the lowest assembly accession in the cluster,
   so a run is reproducible; `--max-candidates` subsamples the clusters and
   `--rep-strategy` decides which ones are kept.
2. Use `skani` to find the cluster representatives closest to the query (by default batched to keep memory usage ~4GB)
3. Download every genome in the best-matching cluster, or clusters where the
   top hits tie, together with that cluster's SNP phylogeny, isolate metadata
   and PD's own AMR gene calls.
4. Annotate the query genome for AMR genes with a local AMRFinderPlus.
5. Place the query on the phylogeny, then summarise the relatives' contextual
   data and the resistome differences between them and the query.
6. Generate a phylogeny figure that captures those comparisons. AMR gene gain/loss/inconclusive are annotated next to the tree. AMR genes are grouped so a contig's genes sit together, ordered along the contig in whichever genome carries most of them (the query wins ties), and genes sharing a contig in a genome are joined by a bar.

Several queries can share one run (`--query a.fna b.fna`, or
`--query-list`). Step 1 is done once for the whole batch; the rest
runs per genome, each into its own results directory.

Given clinical/public health targeted use, by default AMR genes present in ~90% of the organism group are not shown and losses based on low quality genomes are reported as inconclusive.
If you want to return all information the `--show-all` option will provide this in detail.

![Klebsiella Query Phylogeny](https://raw.githubusercontent.com/maguire-lab/inspector-clusteau/main/docs/phylogeny.png)

## Installation

[pixi](https://pixi.sh) handles the python packages and the bioconda tools:

```bash
pixi install -e dev     # python, requests, biopython, matplotlib,
                        # skani, AMRFinderPlus and the NCBI datasets CLI
pixi run setup-db       # download the AMRFinderPlus reference database (once)
```

Then to run:
```bash
pixi run inspector-clusteau --query my_assembly.fna --group Klebsiella \
    --organism Klebsiella_pneumoniae --outdir results
```

### Without pixi

Plain pip works too, but then `skani`, `amrfinder` and `datasets` (the NCBI
datasets CLI) must already be on `PATH`:

```bash
pip install -e ".[dev]"
```

## Usage

Either way you get two equivalent console scripts, `inspector-clusteau` and the
shorter `clusteau`.

```bash
# what organism groups exist
inspector-clusteau --list-groups

# typical run (screens every SNP cluster in the group)
inspector-clusteau \
    --query my_assembly.fna \
    --group Klebsiella \
    --organism Klebsiella_pneumoniae

# a batch: the group is downloaded and screened once for all of them
inspector-clusteau \
    --query-list isolates.txt \
    --group Klebsiella \
    --organism Klebsiella_pneumoniae \
    --outdir batch_results

# subsampled, for a quick look at a large group
inspector-clusteau \
    --query my_assembly.fna --group Klebsiella \
    --organism Klebsiella_pneumoniae \
    --max-candidates 400 --rep-strategy random --outdir results
```

***Note**: `--group` is the directory name under `pathogen/Results` — these are NCBI PD group
names, not species: `Klebsiella` (not `Klebsiella_pneumoniae`),
`Escherichia_coli_Shigella`, `Salmonella`, `Campylobacter`. `--organism` is
separate: it goes to AMRFinderPlus for point-mutation calling and uses
AMRFinder's own naming (`Klebsiella_pneumoniae`, `Campylobacter`).*


### Parameters

Every option, grouped as `--help` groups them. `--group` and one of
`--query` / `--query-list` are
required unless you are using `--list-groups`.

| Option | Effect |
|---|---|
| `--query FASTA [FASTA ...]` | query genome(s), nucleotide FASTA |
| `--query-list FILE` | file of query FASTA paths, one per line; `#` comments and blank lines ignored |
| `--group NAME` | PD organism group: the directory name under `pathogen/Results` |
| `--outdir DIR` | where results are written (default: a timestamped directory named after the query, e.g. `20260131-140522_my_assembly`); with several queries it becomes a parent holding one subdirectory per query |
| `--cache DIR` | persistent cache for PD tables and assemblies (default `~/.cache/inspector_clusteau`) |
| `-v`, `--verbose` | debug logging |
| `-q`, `--quiet` | warnings and errors only |
| `--version` | print the version and exit |

**Search breadth**

| Option | Effect |
|---|---|
| `--max-candidates N` | subsample to N SNP clusters in stage 1 (default: every cluster in the group) |
| `--rep-strategy largest\|random` | which clusters to keep when subsampling: `largest` maximises the share of isolates represented but favours well-sampled lineages, `random` samples evenly (default `largest`). No effect when screening every cluster |
| `--seed N` | seed for `--rep-strategy random` (default 0) |
| `--expand-clusters N` | best-matching clusters expanded to full membership in stage 2 (default 3) |
| `--max-expand N` | cap on assemblies fetched during stage 2 (default 600) |
| `--top N` | relatives carried into the comparison (default 10) |
| `--min-ani F` | discard hits below this ANI (default 0, i.e. keep every hit) |
| `--min-af F` | skani `--min-af`: minimum aligned fraction, percent (default 15) |
| `--skani-preset fast\|medium\|slow` | skani sensitivity; use `medium` or `slow` for fragmented assemblies (default: skani's own setting) |
| `--exclude ACC[,ACC]` | comma-separated assembly accessions to drop, e.g. the query's own |

**Mobile elements**

| Option | Effect |
|---|---|
| `--mge` | annotate mobile-element context with the proMGE recombinase HMMs and flag query AMR genes whose context differs from the relatives'. Off by default: it adds a Prodigal, HMMER and AMRFinderPlus run per relative |
| `--mge-window BP` | how far from an AMR gene a recombinase still counts as its context (default 10000) |
| `--mge-relatives N` | how many of the top relatives to annotate (default 10) |

**Confidence**

| Option | Effect |
|---|---|
| `--show-all` | keep everything: elements carried by nearly every isolate of the organism group, and findings that rest on an absence in a fragmented assembly. By default the first are hidden and the second marked inconclusive |
| `--core-threshold F` | elements carried by at least this fraction of the organism group's isolates are intrinsic, and are hidden unless `--show-all` (default 0.90) |
| `--min-n50 BP` | assemblies below this contig N50 cannot support an argument from absence (default 100000, near the median of PD's own assemblies) |
| `--max-contigs N` | nor can assemblies above this many contigs (default 100) |

**External tools**

| Option | Effect |
|---|---|
| `--organism NAME` | AMRFinderPlus `--organism`, which enables point-mutation calling. AMRFinder's naming, not PD's |
| `--amrfinder-db DIR` | AMRFinderPlus database directory (default: `$AMRFINDER_DB`) |
| `--amrfinder-arg ARG` | extra argument passed through to AMRFinderPlus; repeat for more than one |
| `--threads N` | threads for skani and AMRFinderPlus (default 8) |
| `--skani-memory GB` | approximate memory ceiling for one skani call; references are batched to stay under it (default 4) |
| `--download-threads N` | `datasets rehydrate --max-workers`, 1-30 (default 8) |

**Modes**

| Option | Effect |
|---|---|
| `--list-groups` | print the PD organism groups and exit |
| `--element-types LIST` | element types compared: a comma-separated subset of `AMR,BIOCIDE,STRESS,VIRULENCE,METAL,HEAT,ACID` (default `AMR,BIOCIDE`). `AMR`, `STRESS` and `VIRULENCE` are AMRFinderPlus types; the rest are `STRESS` subtypes, selectable alone so biocide resistance can be compared without metal, heat and acid tolerance. PD reports all stress genes in one column, so a subtype is resolved against AMRFinderPlus's own gene catalogue (`fam.tsv`) |

### Outputs

Results go to `--outdir`, or to a timestamped directory named after the query
(`20260131-140522_my_assembly`) so repeated runs on one genome sit side by
side rather than overwriting. Five headline files sit at the top level; the
rest are grouped in `amr/` and `phylogeny/`.

```
report.txt              concise plain-text summary (also printed to stdout)
summary.tsv             ranked relatives: ANI, ANI distance, AF, isolate
                        metadata and per-relative AMR counts
amr_comparison.tsv      per-element verdict (shared_all, shared_some,
                        query_unique, relative_only) with class annotation
ast_comparison.tsv      measured phenotype per antibiotic, relatives against
                        their clusters; only when PD has AST for them
mge_comparison.tsv      --mge only: per query AMR gene, its mobile-element
                        context against the relatives', and whether it
                        differs
phylogeny.png           SNP tree of the relatives with the query grafted in,
                        annotated with the resistome; tips show year,
                        location and whichever of epi_type /
                        isolation_source / host_disease PD has filled in
                        for most of them. White background, seaborn's
                        colourblind palette, no DejaVu
phylogeny_changes.png   the same figure holding only the elements that
                        differ from the query: gains, losses, partially
                        shared genes and MGE-context changes. Elements the
                        query and every relative carry are dropped, since
                        they are background rather than a finding. Written
                        only when some, but not all, elements differ
amr/
  amr_matrix.tsv        element x genome presence/absence (0/1)
  query_amrfinder.tsv   raw AMRFinderPlus output for the query
  core_elements.tsv     elements hidden as intrinsic, with their
                        group-wide prevalence
mge/                    --mge only
  amr_mge_context.tsv   per genome, each AMR gene's replicon, nearest
                        recombinase and distance to it
  recombinases.tsv      every proMGE recombinase hit, with its score
  replicons.tsv         contigs called plasmid, plasmid-like or chromosome
contigs/                --mge only; written only when there is something
  gained_amr.fna        query contigs carrying an AMR gene no relative has
  new_recombinase.fna   query contigs carrying a recombinase subfamily no
                        relative has
phylogeny/
  phylogeny.svg         the figure as vector, for editing
  phylogeny_changes.svg the differences-only figure as vector
  phylogeny.nwk         the pruned tree in Newick, for iTOL / ggtree / FigTree
  PDS*.tar.gz           PD's newick tree, VCF and SNP data for the cluster
```

`report.txt` is a terse summary primarily designed for quick screening in stdout:

```
query     camp_query.fna
group     Campylobacter (PD run PDG000000003.2981)
elements  AMR
screened  60/10777 clusters (0.6%), 34160/141078 isolates (24.2%)
expanded  PDS000245112.126, PDS000273204.3, PDS000283412.1

relatives (10 of 660 aligned)
   1 GCA_004873405.1   PDS000245112.126   ANI 100.0000 AF 100.00  1 AMR, 1 shared, J 1.000 AST
   2 GCA_004861905.1   PDS000245112.126   ANI 99.9900 AF 98.72  1 AMR, 1 shared, J 1.000
   ...

amr  query carries 1 AMR element, mean Jaccard 0.800
  in every relative                 1
  in some relatives, not the query  1: tet(O)

ast  relatives 5/10 tested; matched clusters 68/3584; group 4428
  tetracycline 60.0% R (3/5)
  susceptible in all tested: azithromycin, ciprofloxacin, clindamycin, erythromycin,
    florfenicol, gentamicin, nalidixic acid, telithromycin
```

## Data sources

Everything the analysis needs is published as flat files on the PD FTP site.
The key file is the pipeline run's `amr.metadata.tsv`, which holds the isolate
metadata, the AMR/stress/virulence genotype summaries and the AST phenotypes in
a single table.

| Source | Used for | Size |
|---|---|---|
| `Clusters/*.cluster_list.tsv` | every PD isolate → SNP cluster (`PDS_acc`) → assembly accession | ~7 MB |
| `AMR/*.amr.metadata.tsv` | isolate metadata + AMR genotypes + AST phenotypes | 130 MB–900 MB by group |
| NCBI datasets CLI | the candidate assembly FASTAs | ~2 MB each |
| `SNP_trees/PDS*.tar.gz` | newick tree + VCF for the best-matching cluster | kB to 100s of MB |
| [proMGE](https://promge.embl.de) `hmms.tgz` | recombinase profile HMMs, for `--mge` | 226 kB |

Everything is cached under `--cache`, so the large download happens once per organism group and later runs reuse it.

AMRFinderPlus, Prodigal and HMMER output is cached there too, under
`annotations/`, so a genome is annotated once and later runs read the result
back. This is based on a combined hash so changes to a genome, upgrading a database or changing `--organism` re-runs what
is affected and nothing else. If you need to force a clean re-run then delete `annotations/` entirely.

### Mobile-element context (`--mge`)

To quickly try to flag any changes in AMR gene's associations with MGE (for follow-up detailed analysis). 
We implement an optional and relatively crude MGE analysis.
This annotates query and relative genomes using the proMGE recombinase HMM hits and flags any AMR gene within
10kbp (default) of that recombinase. This analysis does also require running AMRFinderPlus on relatives as the exact coordinates are required (although these are cached between runs and in theory could just be recovered from NCBI PD's BigQuery). 

The report lists each recombinase subfamily found and the MGE types proMGE associates with it. Some subfamilies serve more than one: proMGE separates phage from phage-like, and conjugative elements from mobility islands, by the genes flanking the recombinase (phage structural genes, conjugation machinery), which we don't look for. So both possibilities are reported (`Phage or Phage_like`, `Conjugative_element or Mobility_island`) rather than asserting one. Recombinases proMGE classes as `Cellular` (Xer-like, a host function rather than an element) are dropped.

The report also groups the query's AMR genes into potential MGEs — one recombinase and the genes within the window of it — naming the genes in each and saying how many relatives are inferred to carry the same association (the same genes, by the same kind of recombinase, on the same kind of replicon). A relative too fragmented to place a gene on a replicon is counted as `cannot tell` rather than as lacking it. This is inference from co-occurrence: no element boundary is resolved, so it says the pieces sit together, not that they are one element.

## AllTheBacteria instead of PD (`--source atb`)

`--source atb` swaps the database: relatives come from [AllTheBacteria](https://allthebacteria.org) (2,763,297 assemblies, all bacteria) via its sketch index, instead of from one NCBI Pathogen Detection organism group. `--group` is not needed and is ignored.

Needs the [atb CLI](https://github.com/AllTheBacteria/atb-cli) (MIT, a single Go binary, not on conda):

```bash
go install github.com/allthebacteria/atb-cli/cmd/atb@latest
clusteau --query genome.fna --source atb --mge
```

That is all: the first run downloads what it needs into `--cache` (about 300 MB of metadata tables and a 4.2 GB sketch index, under `<cache>/atb/data`), and later runs find it and do nothing. Each piece is checked separately, so an interrupted first run resumes rather than starting over. Deleting the cache really does reset it, because `--data-dir` keeps atb out of its own `~/.local/share`.

Two tables, `run.parquet` and the ENA table, are fetched only when a query needs their columns, and atb names them when they are missing so the fetch follows what it asks for rather than a hardcoded list that goes stale each release. OSF serves them unreliably; if they cannot be had the run carries on without country, collection date and platform, which label the figure's tips but feed nothing in the comparison.

`amrfinderplus.parquet` is never fetched. It is 1.2 GB that expands to ~35 GB of per-genus indexes, and it carries no coordinates, so `--mge` would have to call the genes again anyway. The relatives' assemblies are downloaded regardless, AMRFinderPlus takes about a second each and is cached, and running it here means the query and its relatives go through one AMRFinderPlus version and database — which PD cannot promise.

What changes:

| | `--source pd` | `--source atb` |
|---|---|---|
| scope | one organism group | every species at once |
| finding relatives | two-stage skani screen over cluster representatives | one sketch-index search (`atb sketch query`) |
| relatives' AMR | PD's `AMR_genotypes` column | AMRFinderPlus run locally, same version as the query |
| tree | PD's SNP tree for the matched cluster | neighbour-joining on 100 − ANI, built here with skani |
| tree scale | SNPs | ANI distance |
| AST phenotypes | yes | **none** — ATB holds no phenotypic data, so that section is absent |
| intrinsic-element hiding | prevalence across the group | **not applied** — no cheap per-species prevalence |
| metadata | PD's rich epi fields | country, collection date, platform, MLST, sylph species |

Everything else is the same: the AMR comparison and its verdicts, the fragmented-assembly hedging, the `--mge` analysis, the report sections and both figures.

Two things to be aware of. The ATB tree is a **distance tree, not a phylogeny** — no model of evolution, branch lengths are percent nucleotide divergence — so it is a guide to who resembles whom, not a inferred history. And because the sketch index spans all bacteria, a query with no close relative will still return its ten nearest genomes, which may be a different species; check the `source` and species columns in the report.

## Caveats

- ANI saturates within an outbreak cluster. As skani reports ANI to 2
  d.p., a genome already deposited in PD is *indistinguishable from its
  near-identical relatives*. You can use `--exclude` to drop the query itself if its already in NCBI Pathogen Detection (although then you could also just look at the built-in summaries!).
- Comparisons are against the **representative candidate set actually screened** so is not exhaustively checking all genomes in NCBI Pathogen Detection.
- The query is not phylogenetically placed on the SNP tree. It is grafted onto the tree beside its closest relative by ANI. Treat its position as approximate and do a dedicated phylogenomic analysis to confirm.
- PD's AMR genotypes came from the AMRFinderPlus version and database recorded in `amrfinder_version` / `refgene_db_version`. If those differ from your
  local database there may be small differences (although if `--mge` is run then the same versions will be used for everything).
- Contextual data (and especially AST) are highly incomplete and varied in quality.
- MGE detection relying on proMGE recombinases will not find lytic or non-integrating phages, non-mobilizable rep-only plasmids, non-autonomous elements mobilized in trans (e.g., MITEs, MICs, IS deletion derivatives), retroelements such as group II introns, retrons and DGRs, homing-endonuclease elements (HNH, LAGLIDADG), decayed or domesticated islands whose recombinase has been lost or pseudogenized, divergent recombinases (e.g., serine resolvases and DUF/transposon-associated proteins), and/or orphan integron cassettes carrying only an attC site with no nearby intI.
