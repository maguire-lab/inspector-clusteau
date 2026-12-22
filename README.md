# inspector-clusteau

<img src="logo.webp" alt="Cartoon detective in a trench coat and fedora, examining a phylogenetic tree through a magnifying glass" width="170" align="right">

*It finds the cluster. Eventually.*

Find the closest **NCBI Pathogen Detection** relatives of a local query genome,
then summarise what is known about them: where and when they were collected,
how their resistance genes compare with the query's, and any measured
antimicrobial susceptibility (AST) phenotypes they carry.

**Note:** if you need this routinely and in near real-time, the better route is
to upload your bacterial data to NCBI and request inclusion in Pathogen
Detection, which then does the clustering for you. See this
[page](https://www.ncbi.nlm.nih.gov/pathogens/submit-data/) for details.

`inspector-clusteau` works entirely from the NCBI Pathogen Detection FTP site
and the NCBI genome FTP site:

1. Download one representative genome from each PD cluster in the organism
   group. The representative is the lowest assembly accession in the cluster,
   so a run is reproducible; `--max-candidates` subsamples the clusters and
   `--rep-strategy` decides which ones are kept.
2. Use `skani` to find the cluster representatives closest to the query.
3. Download every genome in the best-matching cluster, or clusters where the
   top hits tie, together with that cluster's SNP phylogeny, isolate metadata
   and PD's own AMR gene calls.
4. Annotate the query genome for AMR genes with a local AMRFinderPlus.
5. Place the query on the phylogeny, then summarise the relatives' contextual
   data and the resistome differences between them and the query.
6. Generate a phylogeny figure that captures those comparisons.

PD clusters are built by wgMLST and the SNPs are called within them
afterwards, so the `PDS` accessions used throughout are PD's SNP clusters.

## Installation

[pixi](https://pixi.sh) handles the python packages and the bioconda tools:

```bash
pixi install -e dev     # python, requests, biopython, matplotlib,
                        # skani and AMRFinderPlus
pixi run setup-db       # download the AMRFinderPlus reference database (once)
```

Then to run:
```bash
pixi run inspector-clusteau --query my_assembly.fna --group Klebsiella \
    --organism Klebsiella_pneumoniae --outdir results
```

### Without pixi

Plain pip works too, but then `skani` and `amrfinder` must already be on
`PATH`:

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
    --organism Klebsiella_pneumoniae \
    --outdir results

# subsampled, for a quick look at a large group
inspector-clusteau \
    --query my_assembly.fna --group Klebsiella \
    --organism Klebsiella_pneumoniae \
    --max-candidates 400 --rep-strategy random --outdir results
```

**Note:** `--group` is the directory name under `pathogen/Results` — these are NCBI PD group
names, not species: `Klebsiella` (not `Klebsiella_pneumoniae`),
`Escherichia_coli_Shigella`, `Salmonella`, `Campylobacter`. `--organism` is
separate: it goes to AMRFinderPlus for point-mutation calling and uses
AMRFinder's own naming (`Klebsiella_pneumoniae`, `Campylobacter`).


### Parameters

Every option, grouped as `--help` groups them. `--query` and `--group` are
required unless you are using `--list-groups`.

| Option | Effect |
|---|---|
| `--query FASTA` | query genome, nucleotide FASTA |
| `--group NAME` | PD organism group: the directory name under `pathogen/Results` |
| `--outdir DIR` | where results are written (default `inspector_clusteau_out`) |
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

**External tools**

| Option | Effect |
|---|---|
| `--organism NAME` | AMRFinderPlus `--organism`, which enables point-mutation calling. AMRFinder's naming, not PD's |
| `--amrfinder-db DIR` | AMRFinderPlus database directory (default: `$AMRFINDER_DB`) |
| `--amrfinder-arg ARG` | extra argument passed through to AMRFinderPlus; repeat for more than one |
| `--threads N` | threads for skani and AMRFinderPlus (default 8) |
| `--download-threads N` | parallel FTP downloads (default 6) |

**Modes**

| Option | Effect |
|---|---|
| `--list-groups` | print the PD organism groups and exit |
| `--element-types LIST` | element types compared: a comma-separated subset of `AMR,STRESS,VIRULENCE` (default `AMR`) |

### Outputs

| File | Contents |
|---|---|
| `report.txt` | concise plain-text summary (also printed to stdout) |
| `phylogeny.svg`, `.png` | SNP tree of the relatives with the query grafted in, annotated with the resistome |
| `phylogeny.nwk` | the same pruned tree in Newick, for iTOL / ggtree / FigTree |
| `relatives.tsv` | ranked relatives with full isolate metadata and AMR stats |
| `ani_ranking_all.tsv` | every assembly that aligned, ranked by ANI |
| `amr_matrix.tsv` | element × genome presence/absence (0/1) |
| `amr_matrix_qualifiers.tsv` | same shape, showing PD's call qualifiers |
| `amr_comparison.tsv` | per-element verdicts: `shared_all`, `shared_some`, `query_unique`, `relative_only` |
| `query_amrfinder.tsv` | raw AMRFinderPlus output for the query |
| `ast_summary_relatives.tsv` | AST summary over the closest relatives |
| `ast_summary_clusters.tsv` | AST summary over the matched clusters |
| `ast_by_isolate.tsv` | per-isolate, per-antibiotic phenotypes |
| `PDS*.tar.gz` | newick tree, VCF and SNP data for the best cluster |

AST files appear only when PD has phenotype data for the isolates found.

`report.txt` is deliberately terse — the TSVs hold the full data, so the report
is a summary to read at a glance:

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

The `ast` block is measured phenotype only, over the relatives themselves: no
genotype is used to predict or explain it. Only antibiotics with some
resistance are listed; everything fully susceptible is rolled into one line.

## Data sources

Everything the analysis needs is published as flat files on the PD FTP site.
The key file is the pipeline run's `amr.metadata.tsv`, which holds the isolate
metadata, the AMR/stress/virulence genotype summaries and the AST phenotypes in
a single table.

| Source | Used for | Size |
|---|---|---|
| `Clusters/*.cluster_list.tsv` | every PD isolate → SNP cluster (`PDS_acc`) → assembly accession | ~7 MB |
| `AMR/*.amr.metadata.tsv` | isolate metadata + AMR genotypes + AST phenotypes | 130 MB–900 MB by group |
| `genomes/all/GCA/...` | the candidate assembly FASTAs | ~2 MB each |
| `SNP_trees/PDS*.tar.gz` | newick tree + VCF for the best-matching cluster | kB to 100s of MB |

Everything is cached under `--cache`, so the large download happens once per organism group and later runs reuse it.

## Caveats

- ANI saturates within an outbreak cluster. Because skani reports ANI to 2
  d.p., a genome already deposited in PD is *indistinguishable from its
  near-identical relatives*. The report flags this rather than guessing; use
  the cluster SNP distances (`PDS*.tar.gz`, or the `minsame`/`mindiff` columns)
  to separate them, and `--exclude` to drop the query itself.
- Comparisons are against the **candidate set actually screened**, which the
  report quantifies — not against all of Pathogen Detection.
- The query is not phylogenetically placed. It is grafted onto the tree beside
  its closest relative by ANI, which is a convenience for reading the figure,
  not an inference. Treat its position as approximate.
- PD's AMR genotypes came from the AMRFinderPlus version and database recorded
  in `amrfinder_version` / `refgene_db_version`. If those differ from your
  local database, some differences are version artefacts rather than biology.
  Both are reported in `relatives.tsv`.
- AST methods, breakpoints and panels vary by submitter and year. The R/I/S
  counts pool everything PD records; they are not a harmonised analysis.
