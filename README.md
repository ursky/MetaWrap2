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
passes GUNC; the near-complete tier is ≥90% / ≤5%. Methods, tables and the caveats that go with
each number are in [docs/benchmarks.md](docs/benchmarks.md).

### End-to-end pipelines

![Clean MAGs, AMBER bins and cost per end-to-end pipeline](docs/figures/figure_2.png)

Given the same reads, MetaWrap2's `deep` arm recovers more clean MAGs than the best of five other
end-to-end pipelines on four of the six datasets, ties on CAMI2 oral and is one short of
MetaWrap1 on the Hadza sample, 235 against 236
([Benchmarks](docs/benchmarks.md#against-five-other-end-to-end-pipelines)).

### Consolidators

![Clean MAGs, distinct genomes and cost per consolidator](docs/figures/figure_3.png)

Given the same metaBAT2, SemiBin2 and COMEBin bin sets, MetaWrap2's consolidator returns 263 clean
MAGs on the Hadza sample against 260 for Binette, 243 for UniteM, 240 for MAGScoT, 230 for
MetaWrap1 and 180 for DAS Tool
([Benchmarks](docs/benchmarks.md#consolidators-given-identical-bin-sets)).

### Co-assembly grouping

![Clean MAGs at matched group count and matched memory, and the cost of deciding the groups](docs/figures/figure_4.png)

On 50 human gut metagenomes, `group_samples` recovers 4, 10, 27 and 13 more dereplicated clean
MAGs than MAGNETO at 2, 4, 8 and 16 co-assemblies, and decides the groups in 0.47 to 0.53
CPU-hours at 0.89 GB against MAGNETO's 2.15 CPU-hours at 13.50 GB
([Benchmarks](docs/benchmarks.md#choosing-which-samples-to-co-assemble)).

### Read filtering before assembly

![Genomes recovered and cost with and without the k-mer read filter](docs/figures/figure_5.png)

`filter_reads`, which `run` and `cohort` apply to each group's assembly by default, lowers
assembly peak memory by 54% to 81% across the six datasets while changing yield little: 198
against 180 clean MAGs on the Hadza sample, 90 against 79 on the faecal-transplant series, and -4
to +2 high-quality genomes against the truth on the simulated cohorts
([Benchmarks](docs/benchmarks.md#filtering-reads-before-assembly)).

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
| | `quantify_function` | KO and pathway abundance per sample, from the genomes' annotation and abundance |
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
- [Release notes](releases/index.md): the current release is [2.1.12](releases/2.1.12.md)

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
