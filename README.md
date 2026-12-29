# inspector-clusteau

<img src="docs/logo.webp" width="170" align="right">

[![CI](https://github.com/maguire-lab/inspector-clusteau/actions/workflows/ci.yml/badge.svg)](https://github.com/maguire-lab/inspector-clusteau/actions/workflows/ci.yml)

Find the closest N (default 10) relatives of a query genome (or genomes) in **NCBI Pathogen
Detection** (default), **AllTheBacteria**, **your own assemblies**, or any
combination of the three, then summarise how they relate to one another, where and when they were collected (if available), and how their resistomes compare (optionally including contig-linkage and mobile genetic element-context comparison of the AMR genes, with `--mge`).

***Note:** if you need this routinely and in near real-time, the easier route is
to just regularly upload your bacterial data to NCBI and request inclusion in Pathogen
Detection, which automatically performs some of these comparisons and allows you to create alerts. See this
[page](https://www.ncbi.nlm.nih.gov/pathogens/submit-data/) for details.*

`inspector-clusteau` is primarily an interface/query tool built on top of the [NCBI Pathogen Detection FTP](https://ftp.ncbi.nlm.nih.gov/pathogen/Results/), [NCBI dataset](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/command-line/datasets/), and/or the [AllTheBacteria-cli](https://github.com/AllTheBacteria/atb-cli) tool and their respective databases. As these sources provide different indexing/datasets the approach to searching them for relatives also varies by source:

For `--source pd`, NCBI Pathogen Detection:
1. Download one representative genome from each [Pathogen Detection wgMLST/SNP-single-linkage cluster](https://www.ncbi.nlm.nih.gov/pathogens/docs/data_processing/#data-processing-clustering) (wgMLST preferred but k-mer/SNP-single linkage clusters for smaller groups based on what is available) from the specified organism group. Every cluster is screened unless `--pd-max-candidates` subsamples them. The lowest assembly accession in the cluster is used as the representative to aid stability.
2. Use `skani` to find the cluster representatives closest to the query (batched to keep memory usage low).
3. Download every genome in the best-matching clusters (the top 3 by default, `--pd-expand-clusters`, up to `--pd-max-expand` genomes) along with the isolate metadata, [AMR gene calls](https://www.ncbi.nlm.nih.gov/pathogens/docs/data_processing/#data-processing-annotation) and AST phenotypes Pathogen Detection publishes for them, and the [Pathogen Detection SNP Phylogeny](https://www.ncbi.nlm.nih.gov/pathogens/docs/data_processing/#data-processing-phylogenetic-tree-construction) of the closest relative's cluster.
4. Using `skani` find the closest genomes for each query among the representatives and those cluster members.

For `--source atb`, AllTheBacteria:
1. Download the AllTheBacteria [sketchlib index](https://allthebacteria.org/docs/sketchlib/) and [sample metadata](https://allthebacteria.org/docs/sample_metadata/) using [atb-cli](https://allthebacteria.org/docs/cli/).
2. Find closest related genomes using `atb sketch query` which calls [sketchlib](https://github.com/bacpop/sketchlib.rust).
3. Look up the metadata of the closest relatives with `atb query` and download their genomes with `atb download`.

For `--source local`, assemblies already on this machine:
1. Collect the FASTA files given to `--genomes`, searching any directory
   among them to any depth. A genome is named after its file, and the query
   is skipped if it is one of them.
2. Use `skani` to find the closest relative genomes to the query(ies).

Multiple sources can also be pooled (`--source pd,local`) in which the closest genomes are identified per the above approaches, deduplicated where possible, then closest across sources re-ranked and selected using a single/consistent `skani` run.

Whatever the source, each query and its closest genomes then undergo the same analyses:
1. Annotate the query's AMR genes with [`amrfinderplus`](https://github.com/ncbi/amr/). Relatives from Pathogen Detection are compared on the AMRFinderPlus genotypes PD already publishes for them; relatives from AllTheBacteria or a local collection have no published up-to-date AMR genotypes downloaded, so they are just (re-)annotated with the same AMRFinderPlus settings as the query. When using `--mge` every relative is annotated locally whatever its source as we need te genomic coordinates and it makes guarantees consistency.
2. Check the completeness of each assembly (contig N50 and contig count), then compare the resistomes to flag gain/loss of AMR genes across the query and its relatives. A gain or loss that rests on a gene being absent from a fragmented assembly is flagged inconclusive instead.
3. Optionally (`--mge`), run the mobile genetic element context sub-analysis to capture AMR-MGE associations and which AMR genes share a contig (see below for more details).
4. Place the query on a phylogeny with its closest relatives. If only using Pathogen Detection as source and at least two of the relatives are in the closest cluster's published SNP tree, this is the proper Pathogen Detection SNP tree; otherwise an approximate neighbour-joining tree is built from ANI distances.
5. Generate a phylogeny report figure summarising those comparisons, with AMR gene gain/loss/inconclusive annotated next to the tree. With `--mge`, AMR genes are grouped so a contig's genes sit together, ordered along the contig in whichever genome carries most of them; genes sharing a contig in a genome are joined by a bar, and a gene with a recombinase in range is marked with a dot.
6. Write the tables and the plain-text report.

Several queries can be analysed in a single invocation (`--query a.fna b.fna`, or
`--query-list`). Whatever a source does once (downloading and screening the
Pathogen Detection group, fetching the AllTheBacteria index, collecting the
local genomes) is done once for the whole batch; the rest runs per genome,
each into its own results directory. Queries whose closest relatives
overlap are then drawn together on one figure in `shared/`.

Given clinical/public health targeted use, by default AMR genes present in ~90% of the organism group are not shown (PD source only) and losses based on low quality genomes are reported as inconclusive.
If you want to return all information the `--show-all` option will provide this in detail.

![Klebsiella Query Phylogeny](https://raw.githubusercontent.com/maguire-lab/inspector-clusteau/main/docs/phylogeny.png)

![Campylobacter Multiple Sources](https://raw.githubusercontent.com/maguire-lab/inspector-clusteau/main/docs/grouped.png)

## Installation

[pixi](https://pixi.sh) handles the python packages and the bioconda tools:

```bash
pixi install -e dev     # python, requests, biopython, matplotlib,
                        # pyrodigal, pyhmmer, skani, AMRFinderPlus
                        # and the NCBI datasets CLI
pixi run setup-db       # download the AMRFinderPlus reference database (once)
```

Then to run:
```bash
pixi run inspector-clusteau --query my_assembly.fna --pd-group Klebsiella \
    --afp-organism Klebsiella_pneumoniae --outdir results
```

### Without pixi

Plain pip works too, but then `skani`, `amrfinder` and `datasets` (the NCBI
datasets CLI) must already be on `PATH`. Gene calling and the profile
search need nothing on `PATH`: pyrodigal and pyhmmer ship Prodigal and
HMMER as wheels and are ordinary pip dependencies.

```bash
pip install -e ".[dev]"
```

In future I'll probably add this whole tool to bioconda for ease of deployment!

## Usage

After installation you should be able to run the console scripts: `inspector-clusteau` (also aliased as `clusteau`).

```bash
# what organism groups exist
inspector-clusteau --list-groups

# typical run (screens every SNP cluster in the group)
inspector-clusteau \
    --query my_assembly.fna \
    --pd-group Klebsiella \
    --afp-organism Klebsiella_pneumoniae

# a batch: the group is downloaded and screened once for all of them
inspector-clusteau \
    --query-list isolates.txt \
    --pd-group Klebsiella \
    --afp-organism Klebsiella_pneumoniae \
    --outdir batch_results

# subsampled, for a quick look at a large group
inspector-clusteau \
    --query my_assembly.fna --pd-group Klebsiella \
    --afp-organism Klebsiella_pneumoniae \
    --pd-max-candidates 400 --pd-rep-strategy random --outdir results

# AllTheBacteria instead: every species at once, no --pd-group to choose
inspector-clusteau \
    --query my_assembly.fna --source atb \
    --afp-organism Klebsiella_pneumoniae --outdir results

# against assemblies of your own, with no database at all
inspector-clusteau \
    --query my_assembly.fna --source local --genomes ~/isolates \
    --afp-organism Klebsiella_pneumoniae --outdir results

# both: the closest ten of your isolates and PD's, ranked together
inspector-clusteau \
    --query my_assembly.fna --source pd,local \
    --pd-group Klebsiella --genomes ~/isolates \
    --afp-organism Klebsiella_pneumoniae --outdir results
```

***Note**: `--pd-group` is the directory name under `pathogen/Results` — these are NCBI PD group
names, not species: `Klebsiella` (not `Klebsiella_pneumoniae`),
`Escherichia_coli_Shigella`, `Salmonella`, `Campylobacter`. `--afp-organism` is
separate: it goes to AMRFinderPlus for point-mutation calling and uses
AMRFinder's own naming (`Klebsiella_pneumoniae`, `Campylobacter`).*


### Parameters

Every option, grouped as `--help` groups them. One of `--query` /
`--query-list` is required unless you are using `--list-groups`, as is
whatever the chosen source needs (e.g., `--pd-group` for `pd`, `--genomes` for `local`).

| Option | Effect |
|---|---|
| `--query FASTA [FASTA ...]` | query genome(s), nucleotide FASTA |
| `--query-list FILE` | file of query FASTA paths, one per line; `#` comments and blank lines ignored |
| `--outdir DIR` | where results are written (default: a timestamped directory named after the query, e.g. `20260131-140522_my_assembly`); with several queries it becomes a parent holding one subdirectory per query |
| `--cache DIR` | persistent cache for downloaded tables, assemblies, HMM profiles and annotation output (default `$INSPECTOR_CLUSTEAU_CACHE`, else `~/.cache/inspector_clusteau`) |
| `--seed N` | seed for every random choice in the run, so one seed repeats a run exactly (default 0). |
| `-v`, `--verbose` | debug logging |
| `-q`, `--quiet` | warnings and errors only |
| `--version` | print the version and exit |

**Search breadth**

| Option | Effect |
|---|---|
| `--top N` | relatives carried into the comparison (default 10). With several sources this is the total, taken from whichever of them offer the closest genomes in combined `skani` analysis |
| `--min-ani F` | discard hits below this ANI (default 0, i.e. keep every hit) |
| `--min-af F` | skani `--min-af`: minimum aligned fraction, percent (default 15) |
| `--skani-preset fast\|medium\|slow` | skani sensitivity; use `medium` or `slow` for fragmented assemblies (default: skani's own setting) |
| `--exclude ACC[,ACC]` | comma-separated accessions, or local genome names, to drop: e.g. the query's own, when it is already in the database being searched |

**Pathogen Detection**

Read only when `pd` is among the `--source` values, and ignored otherwise.
NCBI Pathogen Detection is the only source with clusters and a view of a whole organism group (and is really the principal intended use-case for `clusteau`).

| Option | Effect |
|---|---|
| `--pd-group NAME` | PD organism group: the directory name under `pathogen/Results`. Required by `--source pd` |
| `--pd-max-candidates N` | subsample to N clusters in stage 1 for taxa with massive numbers of genomes/clusters (default: every cluster in the group) |
| `--pd-rep-strategy largest\|random` | which clusters to keep when subsampling: `largest` maximises the share of isolates represented but favours well-sampled lineages, `random` samples evenly and draws on `--seed` (default `largest`). This has no effect when screening every cluster (default `--pd-max-candidates` behaviour) |
| `--pd-expand-clusters N` | best-matching clusters expanded to full membership in stage 2 (default 3) |
| `--pd-max-expand N` | cap on assemblies fetched during stage 2 (default 600) |
| `--pd-core-threshold F` | elements carried by at least this fraction of the organism group's isolates are intrinsic, and are hidden unless `--show-all` (default 0.90) |

**AMRFinderPlus**

These settings are used for the query and for every relative annotated here: relatives from AllTheBacteria or a local collection always, and every relative under `--mge`, which needs coordinates (without messing around in [MicroBIGG-E](https://www.ncbi.nlm.nih.gov/pathogens/microbigge/?utm_source=blog&utm_medium=referrer&utm_campaign=pathogens&utm_term=microbigge&utm_content=20210125link2) or the very large [AllTheBacteria parquet files](https://allthebacteria.org/docs/amr/)). A relative annotated here is compared on those calls, so query and relative share one AMRFinderPlus version, database and set of options. Without `--mge`, Pathogen Detection relatives are compared on the genotypes PD publishes, so their presence/absence comes from whichever AMRFinderPlus and database version PD ran (and includes PD's point-mutation calls whether or not `--afp-organism` is given).

| Option | Effect |
|---|---|
| `--afp-organism NAME` | passed to AMRFinderPlus as its `--organism`, which enables point-mutation calling. A species in AMRFinder's naming (`Klebsiella_pneumoniae`) (distinct from the PD taxagroup specified in `--pd-group`) |
| `--afp-db DIR` | AMRFinderPlus database directory (default: `$AMRFINDER_DB`, else the installed default) |
| `--afp-arg ARG` | extra argument passed through to AMRFinderPlus, can be repeated for multiple additions. |

**Confidence**

As it is hard to differentiate between true loss and genome fragmentation, some QC thresholds are included to determine whether to report inconclusive rather than actual losses.

| Option | Effect |
|---|---|
| `--show-all` | keep everything: elements carried by nearly every isolate of the organism group, and findings that rest on an absence in a fragmented assembly. By default the first are hidden and the second marked inconclusive |
| `--min-n50 BP` | assemblies below this contig N50 cannot support an argument from absence (default 60000, where measured agreement starts to fall; see `validation/`) |
| `--max-contigs N` | nor can assemblies above this many contigs (default 150, chosen the same way) |

**Resources**

| Option | Effect |
|---|---|
| `--threads N` | CPU budget for the whole run: skani, AMRFinderPlus, the MGE searches, and parallel assembly downloads (default 8). Genomes are annotated up to 4 at a time out of this budget, with at least 2 threads each |
| `--skani-memory GB` | approximate memory ceiling for one skani call; references are automatically batched to try and stay under it (default 4) |

**Mobile elements**

The optional mobile genetic elements (MGE) annotation workflow. This is "quick and dirty" `pyhmmer` search of a set of proMGE HMMs (+ some friends) with custom rules per-MGE type for how close a gene should be to be called as potential MGE-associated (e.g., 8kb for IS/Tn; 60kb for ICE; 25kb otherwise derived from some validation against MGE-annotation tools). Any important MGEs should be confirmed with their most used dedicated tools.

| Option | Effect |
|---|---|
| `--mge` | annotate mobile-element context with recombinase, transposase and element-marker HMMs and flag query AMR genes whose context differs from the relatives. Off by default: it annotates every relative kept by `--top`, which adds a gene call, an HMM profile search and an AMRFinderPlus run apiece |

**Modes**

| Option | Effect |
|---|---|
| `--source LIST` | where the relatives come from, comma-separated: `pd` (NCBI Pathogen Detection, needs `--pd-group`), `atb` (AllTheBacteria, needs the `atb` CLI), `local` (assemblies on this machine, needs `--genomes`). Several are pooled and re-ranked on one skani scale (default `pd`) |
| `--genomes PATH [PATH ...]` | FASTA files, or directories searched for them, that `--source local` compares against |
| `--element-types LIST` | element types compared: comma-separated subset of `AMR`, `STRESS`, `VIRULENCE` and the stress subtypes `BIOCIDE`, `METAL`, `HEAT`, `ACID` (default `AMR,BIOCIDE`) |
| `--list-groups` | print the PD organism groups and exit |

### Outputs

Results go to `--outdir`, or to a timestamped directory named after the
query (`20260131-140522_my_assembly`) so repeat runs on one genome sit side
by side instead of overwriting. The headline files are at the top level,
the rest under `amr/`, `mge/`, `contigs/`, `shared/` and `phylogeny/`.

```
report.txt              concise plain-text summary (also printed to stdout)
summary.tsv             ranked relatives: which source each came from,
                        ANI, ANI distance, AF, isolate metadata and
                        per-relative AMR counts
amr_comparison.tsv      per-element verdict (shared_all, shared_some,
                        query_unique, relative_only,
                        absent_from_query_universal_in_relatives), whether
                        it is firm or inconclusive and why, with class
                        annotation
ast_comparison.tsv      measured phenotype per antibiotic, relatives against
                        their clusters; --source pd only, and only when PD
                        has AST for them
mge_comparison.tsv      --mge only: per query AMR gene, its mobile-element
                        context against the relatives', and whether it
                        differs
phylogeny.png           tree of the relatives with the query placed on it,
                        annotated with the resistome: PD's SNP tree with
                        the query grafted in, or a neighbour-joining tree
                        from ANI when that tree cannot be used. Tips show
                        year and location and, when every relative is from
                        PD, whichever of epi_type / isolation_source /
                        host_disease is filled in for most of them. A
                        query's name is bold; a relative's is coloured by
                        the source it came from, with a key in the legend
                        unless they are all PD's. Absences in a fragmented
                        assembly are hatched; with --mge, genes sharing a
                        contig are joined by a bar and a gene with a
                        recombinase in range carries a dot. White
                        background, seaborn's colourblind palette
phylogeny_changes.png   the same figure with only the elements that differ
                        from the query: gains, losses, partially shared
                        genes and MGE-context changes. Elements every
                        genome carries are background, and are dropped.
                        Written only when some, but not all, differ
amr/
  amr_matrix.tsv        element x genome presence/absence (0/1)
  query_amrfinder.tsv   raw AMRFinderPlus output for the query
  core_elements.tsv     elements hidden as intrinsic, with their
                        group-wide prevalence
mge/                    --mge only. The genome column holds the same name
                        as every other table, so they join: PD's target
                        accession (PDT...), ATB's BioSample, or a local
                        genome's file name; the query is "query"
  amr_mge_context.tsv   per genome, each AMR gene's replicon, nearest
                        recombinase and distance to it
  recombinases.tsv      every recombinase/transposase hit, with its score,
                        element type and how that type was decided
  replicons.tsv         contigs called plasmid, plasmid-like or chromosome
contigs/                --mge only, and only when there is something
  gained_amr.fna        query contigs carrying an AMR gene no relative has
  new_recombinase.fna   query contigs carrying a recombinase subfamily no
                        relative has
shared/                 a batch only, and only the queries whose closest
                        relatives overlap
  group1.png            every query of the group and all their
                        relatives on one tree, with one element panel
  group1_changes.png    the same, holding only what is not carried by
                        every genome in the group
  group1.svg            both figures as vector, for editing
  group1_changes.svg
  group1.nwk            that tree in Newick
  groups.tsv            which queries ended up in which group, and over
                        which shared relatives
phylogeny/
  phylogeny.svg         the figure as vector, for editing
  phylogeny_changes.svg the differences-only figure as vector
  phylogeny.nwk         the tree as drawn in Newick, for iTOL / ggtree /
                        FigTree; the query's tip is named QUERY
  PDS*.tar.gz           --source pd only: PD's newick tree, VCF and SNP
                        data for the closest relative's cluster
```

`report.txt` is a terse summary primarily designed for quick screening in stdout:

```
query     camp_query.fna
source    NCBI Pathogen Detection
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

A variety of different data sources are used depending on `--source` and whether `--mge` is run. Please cite the appropriate underlying tools/databases.

| Source | Used for | Size |
|---|---|---|
| `Clusters/*.cluster_list.tsv` | every PD isolate → SNP cluster (`PDS_acc`) → assembly accession | ~7 MB |
| `AMR/*.amr.metadata.tsv` | isolate metadata + AMR genotypes + AST phenotypes | 130 MB–900 MB by group |
| NCBI datasets CLI | the candidate assembly FASTAs | ~2 MB each |
| `SNP_trees/PDS*.tar.gz` | newick tree + VCF for the best-matching cluster | kB to 100s of MB |
| [proMGE](https://promge.embl.de) `hmms.tgz` | recombinase profile HMMs, for `--mge` | 226 kB |
| [Pfam](https://www.ebi.ac.uk/interpro/) via the InterPro API | 25 transposase, integrase and element-marker profiles, fetched one at a time, for `--mge` | ~400 kB |
| [IntegronFinder](https://github.com/gem-pasteur/Integron_Finder) `integron_integrase.hmm` | the integron-integrase profile, for `--mge` | 28 kB |
| [AllTheBacteria](https://github.com/AllTheBacteria) sketch index, through the `atb` CLI | the nearest-neighbour search behind `--source atb` | ~4.2 GB |
| AllTheBacteria metadata tables (assembly, assembly statistics, CheckM2, MLST and one ENA table) | what is known about the relatives it returns | ~1 GB |
| AllTheBacteria assembly files | the relatives themselves | ~2 MB each |

Everything is cached under `--cache`, so the large downloads happen once (per organism group for Pathogen Detection) and later runs reuse them. So is the annotation itself: AMRFinderPlus output, gene calls and profile searches are stored per genome under `--cache`, keyed on the genome's contents, the tool and database versions and the settings that change the result, so a genome seen before is not annotated again.

### Mobile-element context (`--mge`)

To quickly try to flag any changes in AMR gene's associations with MGE (for follow-up detailed analysis). 
We implement an optional and relatively crude MGE analysis.
This annotates query and relative genomes with recombinase and transposase HMM hits and flags any AMR gene within MGE-type specific distances.  

In future, I may optimise this approach a bit more and spin it off to a separate tool.

### HMM Profiles

proMGE distributes six profiles: two HUH relaxase families, three serine
recombinase families and Cas1. As there are no DDE transposase, integrases, or tyrosine recombinases (so will miss most IS and integrons), we also grab HMMs for these families from Pfam and IntegronFinder (all GPL or CC0 so can be included directly).

| source | profiles | genes |
|---|---|---|
| [proMGE](https://promge.embl.de) | 6 | HUH relaxases, serine recombinases, Cas1 | 
| [Pfam](https://www.ebi.ac.uk/interpro/) via InterPro | 16 | `Phage_integrase` (tyrosine recombinases) and 13 DDE/DEDD transposase families, plus `Y1_Tnp`/`Y2_Tnp` | 
| [IntegronFinder](https://github.com/gem-pasteur/Integron_Finder) | 1 | `intI_Cterm`, integron integrases specifically |
| Pfam, as context markers | 9 | phage structural genes (terminase, portal, capsid, tail) and conjugation machinery (VirB4, VirD4/T4CP, TraG) |

### Calling rules 

Each recombinase hit is given an element type. Basically:
- Where the enzyme only belongs to one kind of element, the enzyme decides: a DDE transposase, HUH `Y1`/`Y2` transposase or small serine transposase/resolvase is "IS/transposon", `intI_Cterm` is "Integron" and Cas1 is "Casposon".
- The rest (tyrosine recombinases and the `ser_ce` and `ser_lsr` serine recombinase families) serve several kinds of element, so they are typed by what sits within 25 kb on the same contig: phage structural genes then "Phage", conjugation machinery then "Conjugative Element" (the better supported of the two if both are there).
- Otherwise the recombinase hit is reported as "Unresolved".

If two HMMs hit one protein, the more specific one wins rather than the better-scoring one (this is because `Phage_integrase` is the catalytic domain of tyrosine recombinases so will consistently outscore `intI_Cterm` on an integron integrase).

Each contig is also called plasmid or chromosome where its FASTA header or its length says so, and plasmid-like where it carries a relaxase or a conjugative-element recombinase. That call is reported in the tables only, not on the figure.

What counts as context depends on the element type. An IS is 0.7-2.5 kb and an ICE 20-100+ kb, so no single distance suits both. Measured per type over 909 AMR genes, IS/Tn is best served by 8 kb, while `intI` and `ser_ce` tolerate 60 kb at almost no cost in specificity (0.955 and 0.903): an integron integrase anywhere on a replicon is strong evidence by itself. `ser_lsr` has no sensitivity for plasmid carriage at any width, prophage-borne AMR being chromosomal.

## Development

```bash
pixi run -e dev check   # ruff, mypy and the unit tests
```

The package is one module per job. Reading order, for the flow of a run:

| Module | What it holds |
|---|---|
| `cli` | the options, their validation, and `main` |
| `pipeline` | what happens to each query, in order; the one place the steps are sequenced |
| `sources` | the three places relatives come from (`pd`, `atb`, `local`) behind one interface, and pooling them |
| `pdftp`, `metadata`, `assemblies`, `atb`, `local` | reading each source: PD's FTP tables, NCBI datasets downloads, the `atb` CLI, a directory of FASTA |
| `ani`, `amr`, `mge`, `quality` | the measurements: skani, AMRFinderPlus, mobile-element context, assembly completeness |
| `analysis` | choosing representatives, ranking relatives, and the per-element verdicts |
| `phylo`, `figure`, `shared` | the tree, the figure, and a batch's shared figures |
| `report` | `Results` (everything learned about one query), the tables and `report.txt` |
| `artifacts`, `fetch`, `tools`, `fasta`, `tsv`, `rng`, `models`, `errors`, `catalog` | support: the annotation cache, downloads, subprocesses, file formats, seeded randomness, shared records |

The parsed command line is the run's one settings object, and nothing is
kept in module-level state: the annotation cache and its tallies belong to
a `pipeline.Run`, and every random draw is derived from `--seed`.

## Caveats

- ANI saturates within an outbreak cluster. As skani reports ANI to 2 d.p., a genome already deposited in PD is *indistinguishable from its near-identical relatives*. You can use `--exclude` to drop the query itself if its already in NCBI Pathogen Detection (although then you could also just look at the built-in summaries!).
- Comparisons are against the **representative candidate set actually screened** so is not exhaustively checking all genomes in NCBI Pathogen Detection (if a cluster representative is not a good representative this may cause issues).
- The query is not phylogenetically placed on the SNP tree. It is grafted onto the tree beside its closest relative by ANI. Treat its position as approximate and do a dedicated phylogenomic analysis to confirm. A tree built from ANI (any run that is not Pathogen Detection alone) is a distance summary of who resembles whom, not a phylogeny.
- Without `--mge`, Pathogen Detection relatives are compared on the genotypes PD publishes and the query on a local AMRFinderPlus run. A difference in AMRFinderPlus or database version between the two, or leaving out `--afp-organism` (PD calls point mutations, a local run without it does not), can therefore show up as a gain or loss. `--mge` re-annotates every relative with the query's settings and compares on those calls, which removes that difference; the `AMR_genotypes` columns of `summary.tsv` still show what PD published.
- Contextual data (and especially AST) are highly incomplete and varied in quality.
- MGE detection relying on recombinase and transposase profiles will not find lytic or non-integrating phages, non-mobilizable rep-only plasmids, non-autonomous elements mobilized in trans (e.g., MITEs, MICs, IS deletion derivatives), retroelements such as group II introns, retrons and DGRs, homing-endonuclease elements (HNH, LAGLIDADG), decayed or domesticated islands whose recombinase has been lost or pseudogenized, divergent recombinases (e.g., serine resolvases and DUF/transposon-associated proteins), and/or orphan integron cassettes carrying only an attC site with no nearby intI.
