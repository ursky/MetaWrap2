# MetaWrap2

MetaWrap2 is a Python pipeline for genome-resolved metagenomics. It covers read QC, assembly,
taxonomic profiling, binning, bin refinement and reassembly, cross-sample coverage, dereplication,
quantification and classification, and genome annotation: functional and pathway annotation,
resistance and virulence genes, viruses, strains, pangenomes, phylogenies and differential
abundance. Each module runs on its own.

MetaWrap2 succeeds MetaWrap1. Its first release reproduced MetaWrap1's pipeline with the same
algorithms, tools and thresholds, so existing analyses could be migrated and checked against it.
Golden tests still pin that baseline. Six defaults have since changed, each based on a benchmark.
The default configuration recovers more near-complete bins than MetaWrap1 on the three CAMI2 sites
and more clean MAGs on all four real datasets, but fewer near-complete bins on the CAMI3 toy dataset
and on the three-sample real dataset. `--preset deep` recovers more on every dataset. On the CAMI
gold assemblies and the 50-sample gut and 36-sample water datasets, the MetaWrap1 arm is MetaWrap1
1.3.0's refinement of metaBAT2, MaxBin2 and CONCOCT bins made through MetaWrap2. Except for
`--preset deep` on the one- and three-sample gut datasets, MetaWrap2 was measured with the 2.1.5
bin consolidator, now `--mw1-refinement`. The current default is `--consolidator refiner`, which no
cell above was measured with ([Benchmarks](benchmarks.md#the-refiner)).

Against four other end-to-end pipelines on six datasets, each arm assembling the same reads,
MetaWrap2 2.1.2 recovered the most clean high-quality MAGs on all six and had the lowest share of
chimeric bins on all six, at the highest CPU cost of any arm. VEBA recovered more clean
near-complete MAGs on four of six
([Benchmarks](benchmarks.md#3-end-to-end-pipelines)).

![Synthetic communities: CAMI2 and CAMI3](figures/synthetic_benchmarks.png)

- [Installation](installation.md)
- [Benchmarks](benchmarks.md): the measurements and methods.
- [Release notes](https://github.com/ursky/MetaWrap2/blob/main/releases/index.md): per version, what was added and which defaults changed.
- [Planned features](https://github.com/ursky/MetaWrap2/blob/main/PLANNED_FEATURES.md): what is not
  built yet.

## Highlights

- One command per module, `metawrap2 <module>`.
- Conda environments grouped by workflow and built with mamba.
- The commands each module runs are in a `COMMANDS` block at the top of its file. Edit them there or
  override them in `metawrap2.toml`.
- Defaults are chosen by benchmark. `metawrap2 benchmark` runs a declared comparison against a
  dataset with a known answer and commits the result.
- Whole studies run from a sample sheet with `run` or `cohort`. `group_samples` chooses which
  samples are co-assembled together under a memory ceiling, `coverage` builds one depth table
  across all samples, and `dereplicate` merges the per-group bins into one catalogue of organisms.
- GUNC runs by default and flags chimeric bins (sequence from two genomes, clean marker genes),
  which CheckM cannot detect.
- Every run records its configuration, commands, tool versions, database fingerprints, conda
  packages and MetaWrap2 commit, and carries that record through chained runs.
- `--resume` skips a step if it finished, its outputs are present and non-empty, and its inputs
  are unchanged. `metawrap2 status` shows what a resume would do.
- `metawrap2 history` logs every run on the machine. `--diff` compares two.
- One resource budget per run (threads, memory and GPUs), by default a share of the machine. A disk
  check stops a run before it fills the disk.
- `metawrap2 doctor` checks each module's environment, tools and databases. `--fix` rebuilds what
  is broken.

Bins are named `bin_001.fasta` and statistics tables `*.stats.tsv`. The contents match MetaWrap1's.
