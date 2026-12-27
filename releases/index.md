# Release notes

One page per version: new features, changed defaults and the measurements behind them. The
[CHANGELOG](https://github.com/ursky/MetaWrap2/blob/main/CHANGELOG) lists every change.

| Version | Headline | Defaults that moved |
|---|---|---|
| [2.1.13](2.1.13.md) | Progress bars and ETAs for long file reads and long external steps | none |
| [2.1.12](2.1.12.md) | Resumes respect changed options and interrupted writes; failures are no longer reported as success; function profiles, KEGG scoring, phylogeny support, the MAG table and GUNC handling corrected; a binner that finds nothing no longer stops binning; memory preflight for binning; metaMDBG and myloasm; opt-in `eukaryotes` module | none |
| [2.1.11](2.1.11.md) | `assembly --filter-reads` runs for the first time and about 130 other defects are fixed, from wrong answers reported as success to unhandled interrupts. New `filter_reads` module, `--cleanup` on the modules that write large intermediates, `--write-sheet` to export a sample sheet from a directory of reads, and a depth stage 11x faster on 18 BAMs | none |
| [2.1.10](2.1.10.md) | `assembly --filter-reads` installs itself: `install-env norm` compiles the filter from vendored source with no network; `--filter-alpha` and `--filter-redundant-quantile` removed, the shipped filter takes neither | none |
| [2.1.9](2.1.9.md) | Optional read filtering before co-assembly; minimap2 indexes sized to the assembly; unscored bins marked `pending`; `-1`/`-2` on `binning` and `coverage`; `-m` on `coverage`; three GitHub issues | none |
| [2.1.8](2.1.8.md) | New default consolidator for `bin_refinement`, with no completeness gate and a novelty rule; `-x` as a ceiling; a gated bin set for later steps; `--near-threshold-margin`; co-assembly grouping benchmark over four cohorts | `bin_refinement` consolidates with `--consolidator refiner`; `-x` is a ceiling on the refiner's delivered bins; steps after `bin_refinement` read `BIN_REFINEMENT/passing_<c>_<x>_bins` |
| [2.1.7](2.1.7.md) | `group_samples` chooses co-assembly groups under a memory ceiling; `--preset exhaustive`; three contributed fixes; end-to-end comparison with VEBA, nf-core/mag, Aviary and metagenome-ATLAS on six datasets | `cohort` groups its samples into co-assemblies (`--grouper anneal`); `--no-grouping` for one assembly per sample |
| [2.1.6](2.1.6.md) | Slurm executor for `run` and `cohort` (merged after the 2.1.5 tag); new default consolidator for `bin_refinement` with unions and differences of overlapping bins, and `--contamination-weight`; consolidator benchmark of `bin_refinement` against MetaWrap1, DAS Tool, Binette, MAGScoT and UniteM on six datasets; corrections to benchmark descriptions; bin scores reused across runs | `bin_refinement` consolidates with unions and differences of overlapping bins (`--consolidator metawrap2`); `--mw1-refinement` for MetaWrap1's method |
| [2.1.5](2.1.5.md) | Binning presets `default` and `deep`; database check before a study starts; one GPU per concurrent step; `--dry-run` no longer leaves markers `--resume` trusts; fixes from a new-user test; shorter README | `--preset deep` = metaBAT2 + SemiBin2 + COMEBin, trains on cuda (`gpu` and `slow` still accepted) |
| [2.1.4](2.1.4.md) | CheckM2 as the default scorer, `metawrap2 score`, bin sets scored in parallel in `bin_refinement`, progress heartbeat, low-utilisation warning, verified downloads, GPU check, external benchmark arms, `--preset gpu` (was `slow`), aligner index reuse, real-sample benchmarks on four datasets, CAMI2 bin counts against the known answer | CheckM2 replaces CheckM1 (`--checkm1` for the old scorer, now on the reduced tree); `--preset gpu` trains on cuda; heartbeat on |
| [2.1.3](2.1.3.md) | Installation fixes, PDF report, MIMAG tags, Bracken, eggNOG-mapper, functional hierarchy images, tutorial, CAMI2 oral and skin benchmarks | none |
| [2.1.2](2.1.2.md) | Functional annotation, viruses, AMR, diversity coverage, strains, long reads: 13 new modules and flags | GUNC, CheckM2 and GTDB-Tk pins raised; CoverM identity floors set; `classify_bins` taxator-tk deprecated |
| [2.1.1](2.1.1.md) | Three-binner `--preset slow`, measured end to end | `--preset slow` = metaBAT2 + SemiBin2 + COMEBin |
| [2.1.0](2.1.0.md) | Benchmark harness, first benchmarked default, chimerism detection | default tier = metaBAT2 + SemiBin2; GUNC on by default; depth identity floor 90% |
| [2.0.1](2.0.1.md) | Pipeline driver, verified resume, run history, one-command install | none |
| [2.0.0](2.0.0.md) | Python port of MetaWrap1 with the same algorithms, tools and results | none |
## Definitions

A clean high-quality MAG is a bin that is ≥70% complete and ≤10% contaminated by CheckM2 and
non-chimeric by GUNC, counted by joining the two reports per bin. Cost is CPU-hours measured by
reaping the child process, reported in its own column next to quality (no quality-per-cost ratio).
End-to-end arms assemble their own contigs; binner arms bin the CAMI2 gold assembly. Results from
the two designs are not compared with each other. [Benchmarks](../docs/benchmarks.md) describes
both.
