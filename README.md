# MetaWrap2: a flexible end-to-end pipeline for genome-resolved functional metagenomics

From reads to annotated MAGs. Every default is chosen by a benchmark; the measurements are in [docs/benchmarks.md](docs/benchmarks.md).

[![Release](https://img.shields.io/github/v/tag/ursky/MetaWrap2?label=release)](releases/index.md)
![Python](https://img.shields.io/badge/python-3.10%E2%80%933.14-blue)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

MetaWrap2 recovers metagenome-assembled genomes from Illumina short reads and annotates them: read QC, assembly, binning with up to six binners, consolidation, chimera filtering, taxonomy, and hierarchical functional annotation. It is a Python reimplementation of [MetaWrap1](https://github.com/bxlab/metaWRAP), keeping its modules and adding learned binners, cohort-scale workflows, automated multi-environment installation and provenance tracking.

![The genome-recovery path, the consolidation step and what the genomes are used for](docs/figures/figure_1.png)

Nothing in this figure is measured. **a**, the path from reads to a genome catalogue, with the two
steps whose method is new in MetaWrap2 marked and the per-step record `--resume` reads. **b**, how
`bin_refinement` builds candidate bins as intersections, unions and differences over one row of
contigs, then scores, selects and chimera-checks them. A candidate is kept while at most a fifth of
its bases are already covered by a bin kept before it, so two kept bins may share a contig.
**c**, the module behind each kind of question the catalogue answers.

## Features

- **More genomes.** `--preset deep` recovers more near-complete genomes than MetaWrap1 on every
  dataset tested: 23% to 95% more on CAMI2 and CAMI3, and 8% to 69% more clean MAGs on four real
  datasets.
- **Faster.** On the MetaWrap1 paper's own gut samples the default recovers 17% more clean genomes
  in 1.5 hours instead of 36.5 hours.
- **Cleaner bins.** Every final bin is checked for chimeras with GUNC and tagged with its MIMAG
  quality tier. Bins are scored with CheckM2 by default.
- **Automated multi-env installation.** 55 tools in 16 conda environments that MetaWrap2 builds, checks
  (`metawrap2 doctor`) and runs for you, including tools that cannot share an environment.
- **Reproducible.** Every run records its commands, tool versions, conda packages and database
  fingerprints, and `--resume` continues from the last finished step.
- **Slurm.** `run` and `cohort` with `--executor slurm` submit each step as a Slurm job
  ([Running on Slurm](docs/usage.md#running-on-slurm)).

## Quick start

```bash
git clone https://github.com/ursky/MetaWrap2.git && cd MetaWrap2
pip install .                                    # Python 3.10-3.14
metawrap2 quickstart -t 8                        # build and check the conda environments
metawrap2 install-db checkm2 gunc host --small   # databases for genome recovery

metawrap2 cohort --example > samples.toml        # a commented sample sheet to edit
metawrap2 cohort samples.toml -o study/ -t 32    # QC, assembly, binning, refinement, catalogue
metawrap2 report study/ -o study_report.pdf      # one PDF, plus one row per genome
```

`quickstart` needs `mamba`. Without conda, install
[Miniforge](https://github.com/conda-forge/miniforge), which includes mamba and a current Python.
[Installation](docs/installation.md) covers the details, and the [tutorial](docs/tutorial.md) runs
a smoke test that downloads nothing, then CAMI2 samples with a known answer.

## Example outputs

```
study/
├── READ_QC/<sample>/          trimmed, host-free reads
├── ASSEMBLY/<sample>/         assemblies
├── INITIAL_BINNING/<sample>/  one bin set per binner
├── BIN_REFINEMENT/<sample>/   refined bins with CheckM2, GUNC and MIMAG columns (*.stats.tsv)
├── MAG_CATALOGUE/             one genome per organism across the cohort
├── QUANT_BINS/                each genome's abundance in each sample
└── LOGS/                      every command, its output and its cost
```

From there, `annotate`, `pathways`, `amr`, `viruses`, `strains` and the other modules below work
on the catalogue, the bins or the assemblies.

## Benchmarks

Six datasets throughout: one deeply sequenced gut sample (Hadza), a three-sample faecal-transplant
series, CAMI3 toy and the three CAMI2 cohorts. A clean MAG is ≥70% complete, ≤10% contaminated and
passes GUNC; the near-complete tier is ≥90% / ≤5%. Methods, tables, AMBER F1 scores, results on each
pipeline's own assemblies and the caveats are in [docs/benchmarks.md](docs/benchmarks.md). Each
figure below is written by the script of the same name in
[tools/readme_figures/](tools/readme_figures).

### End-to-end pipelines

![Clean MAGs, AMBER bins and cost per end-to-end pipeline](docs/figures/figure_2.png)

MetaWrap2 2.1.8, MetaWrap1, VEBA 2.5.3, nf-core/mag 5.5.0, Aviary 0.14.0 and metagenome-ATLAS
19.0.1, from reads to a final bin set. Every arm assembled the same reads with MEGAHIT as one
co-assembly and otherwise ran at its own defaults, and every output bin set was rescored per bin.
MetaWrap2 takes four rows, the `deep` and `default` binner sets with and without
`assembly --filter-reads` in front of the assembler, all four consolidated with the refiner of
2.1.8.

On the two real datasets the best MetaWrap2 arm recovers 244 and 127 clean MAGs against the best
competitor's 236 and 105: `deep` on the Hadza sample, `deep` with the filter on the transplant
series. The filter costs `deep` 9 clean MAGs on the Hadza sample while adding 17 near-complete
ones, so it is not recommended there. On the four CAMI cohorts every MetaWrap2 arm returns more
AMBER bins than every competing pipeline, and the best arm of each cohort returns 108, 92, 102 and
83 against 90, 70, 69 and 52. The filtered `deep` row trained its learned binners on a GPU on those
four cohorts where the unfiltered `deep` row trained on a CPU, so the gap between the two rows in c
to f is the filter and the training together.

g and h draw three scopes, because no MetaWrap2 row here is a whole pipeline. The two unfiltered
rows are the consolidation step alone, 0.3 to 2.0 wall-clock hours and 8 to 43 CPU-hours, the read
QC and the assembly being shared with every arm and reused. The two filtered rows cover the filter,
the co-assembly, the binning and the consolidation of one run on the four simulated cohorts, 5.4 to
13.5 wall-clock hours and 90 to 161 CPU-hours. The competitor rows are whole pipelines at 96 to
2,135 CPU-hours. Rows of different scope are not comparable with each other. Clean MAGs on all six
datasets, bins failing GUNC, cost per stage and the capability matrix are in
[Benchmarks](docs/benchmarks.md#3-end-to-end-pipelines).

### Consolidators

![Clean MAGs, distinct genomes and cost per consolidator](docs/figures/figure_3.png)

Six consolidators given the same metaBAT2, SemiBin2 and COMEBin bin sets of one `deep` run, so the
consolidator is the only variable: the refiner, MetaWrap1 1.3.0's consolidation method, Binette,
MAGScoT, UniteM and DAS Tool. a draws the method and is a schematic. Against the CAMI gold
standard the refiner of 2.1.8 recovers the most distinct genomes on all four cohorts at the
high-quality tier, 317, 204, 322 and 274. At the near-complete tier it leads on three, 254, 183 and
284, and Binette's 228 edges it by one on CAMI2 skin.

The refiner has no run over these fixed bin sets on the two real datasets and none that was timed,
so it reads as a labelled blank in b, c, h and i. The runs that exist for it read a different
substrate and report one quality tier, and a count or a cost from another substrate may not stand
in for one of these; the cost of the same step on its own end-to-end runs is in g and h of the
figure above. Of the rows h and i draw, Binette, MAGScoT, UniteM and DAS Tool take 0.06 to 0.87
wall-clock hours and MetaWrap1 3.63 to 11.84. The refiner emits 1.4 to 3.6 bins per near-complete
genome, so run `dereplicate` after it on a cohort ([Benchmarks](docs/benchmarks.md#consolidators),
[the refiner](docs/benchmarks.md#the-refiner)).

### Co-assembly grouping

![Clean MAGs at matched group count and matched memory, and the cost of deciding the groups](docs/figures/figure_4.png)

`group_samples` against MAGNETO and Bin Chicken on 50 gut metagenomes and 36 water samples. b and c
hold the number of co-assemblies fixed, d and e hold peak assembly memory fixed. Four runs of one
partition returned 127 to 131 genomes, so a margin of four or fewer is run-to-run spread, drawn as
the band around the MetaWrap2 series. Above 2 groups MetaWrap2 recovers 10, 27 and 13 more clean MAGs
than MAGNETO on the gut cohort and 12, 30 and 41 more on the water cohort; at 2 groups the two tie.
In d and e a filled blue point is the shipped grouper and an open one another configuration of it,
and below 25.3 GB on the water cohort only memory-capped MetaWrap2 arms ran, which the panel marks.

Deciding the groups costs 0.46 and 0.87 CPU-hours at 0.89 and 2.25 GB against MAGNETO's 2.15 and
4.43 CPU-hours at 13.50 and 13.64 GB and Bin Chicken's 5.00 and 7.75 CPU-hours at 59.51 and 41.62
GB. On a designed 20-sample cohort it is 0.83 CPU-hours at 0.94 GB against MAGNETO's 2.58 and 19.00
GB. Each cell is one execution timed and measured together. Memory is the running maximum of the
anonymous memory of the whole process tree, from cgroup `memory.stat`, because `time -v` MaxRSS
counts only reaped children and reads 41 to 57 times low on simka, and cgroup `memory.peak` charges
the page cache and gave two readings 2.7 times apart for one command
([Benchmarks](docs/benchmarks.md#4-co-assembly-grouping-for-cohorts)).

### Read filtering before assembly

![Genomes recovered and cost with and without the k-mer read filter](docs/figures/figure_5.png)

`assembly --filter-reads`, the k-mer read filter, against khmer's `normalize-by-median`, bbnorm,
every read, and a random subsample drawn to the filter's own read count. The flag is off by
default, and the arm drawn here is the filter at the operating point it runs with no flags. It
removes 59% to 80% of read pairs and still matches or exceeds the all-reads control on five of the
six datasets, falling two genomes short on CAMI2 oral; the random subsample of the same size
recovers fewer on every dataset, 100 against 198 on the Hadza sample and 23 against 47 on CAMI2
skin. Assembly peak memory falls from 39.6 to 78.9 GB down to 9.0 to 25.3 GB and assembly wall clock
from 2.4 to 6.1 hours down to 1.2 to 4.3, while the filtering step itself costs 2.2 to 6.2
wall-clock hours and 4.0 to 8.8 CPU-hours. The memory column is the peak resident set size of the
MEGAHIT run, which is the instrument every row of it shares
([Benchmarks](docs/benchmarks.md#read-normalization-before-co-assembly)).

## Modules

| | Module | What it does |
|---|---|---|
| Reads | `read_qc` | Trimming (fastp or Trim Galore) and host read removal |
| | `filter_reads` | Thins reads whose k-mers a sample set already covers, for a cheaper assembly |
| | `assembly` | Assembly with MEGAHIT or metaSPAdes, or metaFlye for long reads |
| | `kraken2` | Taxonomic profile of reads or contigs, with `--bracken` for abundance at a chosen rank |
| | `nonpareil` | How much of each sample's diversity was sequenced, and whether samples are comparable |
| Genomes | `binning` | metaBAT2, MaxBin2, CONCOCT, SemiBin2, VAMB and COMEBin; long-read and multi-split modes |
| | `group_samples` | Which samples of a cohort get co-assembled together, under a memory ceiling |
| | `coverage` | One depth table across all samples of a cohort |
| | `bin_refinement` | Combines several bin sets into a better one, joining bins split between binners, and checks for chimeras; selects by sequence novelty rather than by `-c`/`-x` gating, with the gated method still available as `--consolidator strict-refiner` |
| | `reassemble_bins` | Reassembles each bin from its own reads |
| | `dereplicate` | Collapses bins from many samples into one non-redundant catalogue |
| | `quant_bins` | Bin abundance in each sample (sylph, salmon, CoverM or the depth table) |
| | `classify_bins` | Taxonomy for each bin |
| | `appraise` | What share of the community the bins represent, and which lineages are missing |
| | `blobology` | GC-versus-abundance plots of contigs and bins |
| Function | `annotate` | Gene calling on bins or a whole assembly, with KEGG orthologs, Pfam domains, CAZymes, eggNOG orthology and biosynthetic gene clusters |
| | `pathways` | KEGG module completeness and the functional hierarchy, per genome and per sample, with Krona charts |
| | `quantify_function` | Gene and pathway abundance per sample |
| | `catalogue` | A non-redundant gene catalogue across samples, annotated once and quantified by read mapping |
| | `amr` | Resistance and virulence genes with their genomic context and an evidence level (AMRFinderPlus and/or RGI) |
| | `diff_abundance` | Features that differ between sample groups, tested compositionally (ANCOM-BC) |
| Beyond bins | `viruses` | Viral contigs, their completeness, vOTUs and CRISPR-predicted hosts |
| | `strains` | Within-population variation and strain sharing between samples (inStrain and/or TRACS) |
| | `pangenome` | A pangenome for each species in a cohort |
| | `phylogeny` | A tree from a marker or core-gene alignment, with support values |
| Reading the result | `report` | One PDF for a finished run, plus one row per genome (`mag_table.tsv`) |
| | `score` | Scores any directories of genomes (CheckM2, GUNC, MIMAG) into one comparison table, for example another pipeline's bins |

Every module also runs on its own (`metawrap2 <module> --help`). Each one is a single Python file
with the commands it runs in a `COMMANDS` block at the top, so changing a tool's flags means
editing one line.

### Choosing a preset

| `--preset` | Binners | Use it when |
|---|---|---|
| `default` | metaBAT2 + SemiBin2 | most runs; a GPU helps but is not required |
| `deep` | metaBAT2 + SemiBin2 + COMEBin | you want the most genomes; on a CPU COMEBin costs about 33x more per training epoch |

Binners named on the command line (`--metabat2 --concoct ...`) replace the preset.

## Requirements

- Linux x86-64 (macOS works for most modules), Python 3.10 to 3.14, and conda with mamba.
- About 8 cores and 64 GB of RAM for genome recovery; memory grows with the assembler and with
  co-assembly. A GPU is optional and is used by SemiBin2, VAMB and COMEBin; an 8 GB card was enough
  on the benchmark data.
- Databases are installed per module with `metawrap2 install-db`: about 16 GB on disk for genome
  recovery (CheckM2 and GUNC) plus the host genome, up to about 644 GB for everything.

Measured memory per step, GPU memory per binner and the full database table are in
[Hardware](docs/hardware.md) and [Installation](docs/installation.md#databases).


## Documentation

- [Installation](docs/installation.md): environments, databases, configuration
- [Tutorial](docs/tutorial.md): a smoke test, then MAGs from CAMI2 samples with a known answer
- [Usage](docs/usage.md): whole studies with `run` and `cohort`, resource limits, utilities
- [Modules](docs/modules.md): every module's options
- [Benchmarks](docs/benchmarks.md): every measurement behind the defaults
- [Coming from MetaWrap1](docs/metawrap1.md): changed defaults and how to restore each, file renames
- [Release notes](releases/index.md): the current release is [2.1.11](releases/2.1.11.md)

## Help and contributing

Report bugs and ask questions in [GitHub issues](https://github.com/ursky/MetaWrap2/issues). Include
the output of `metawrap2 -v`, the full error and the run's `metawrap2.log`. Development setup is in
[CONTRIBUTING.md](.github/CONTRIBUTING.md).

MetaWrap2 is released under the [MIT License](LICENSE).

## Authors and citation

MetaWrap2 is developed by [Gherman Uritskiy](https://www.linkedin.com/in/gherman-uritskiy-phd-978075b8/)
and [Michael Schatz](http://schatz-lab.org/) (Johns Hopkins University).

There is no MetaWrap2 paper yet. Until there is, please cite MetaWrap1:
Uritskiy GV, DiRuggiero J, Taylor J. *MetaWRAP — a flexible pipeline for genome-resolved metagenomic
data analysis.* Microbiome (2018).
[doi:10.1186/s40168-018-0541-1](https://microbiomejournal.biomedcentral.com/articles/10.1186/s40168-018-0541-1)

Please also cite the tools your analysis relied on, such as metaBAT2, SemiBin2, MaxBin2, CONCOCT,
SPAdes, MEGAHIT, Kraken2, CheckM2, GUNC, eggNOG-mapper and sylph.
