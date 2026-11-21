# Release notes

One page per version: new features, changed defaults and the measurements behind them. The
[CHANGELOG](https://github.com/ursky/MetaWrap2/blob/main/CHANGELOG) lists every change.

| Version | Headline | Defaults that moved |
|---|---|---|
| [2.1.7](2.1.7.md) | `group_samples` chooses which samples of a cohort are co-assembled together, under a memory ceiling: 89 dereplicated clean high-quality MAGs at 19.3 GB of peak assembly memory on 50 gut metagenomes against 22 at 1.8 GB for one assembly per sample, an intermediate result on the cohort the method was tuned on; `--preset exhaustive` runs all six binners, for a difficult sample rather than because any benchmark recommends it; three contributed fixes (SemiBin2 on assemblies with no long contigs, Slurm job state when accounting is unavailable, the CheckM2 database file); comparison with four other end-to-end pipelines (VEBA, nf-core/mag, Aviary, metagenome-ATLAS) on six datasets, each arm assembling the same reads: most clean high-quality MAGs and the lowest share of chimeric bins on all six, at the highest CPU cost; COMEBin does run on CPU, at about 33x the cost per epoch, and `binning` reports that before it trains; a yes/no column such as `gunc_pass` is read in any spelling a tool writes; benchmark results sections renumbered; a CI test fix | `cohort` groups its samples into co-assemblies (`--grouper anneal`); `--no-grouping` for one assembly per sample |
| [2.1.6](2.1.6.md) | Slurm executor for `run` and `cohort` (merged after the 2.1.5 tag); new default consolidator for `bin_refinement` with unions and differences of overlapping bins, and `--contamination-weight`; consolidator benchmark of `bin_refinement` against metaWRAP 1.3.0, DAS Tool, Binette, MAGScoT and UniteM on six datasets; corrections to benchmark descriptions; bin scores reused across runs | `bin_refinement` consolidates with unions and differences of overlapping bins (`--consolidator metawrap2`); `--mw1-refinement` for metaWRAP 1's method |
| [2.1.5](2.1.5.md) | Binning presets `default` and `deep`; database check before a study starts; one GPU per concurrent step; `--dry-run` no longer leaves markers `--resume` trusts; fixes from a new-user test; shorter README | `--preset deep` = metaBAT2 + SemiBin2 + COMEBin, trains on cuda (`gpu` and `slow` still accepted) |
| [2.1.4](2.1.4.md) | CheckM2 as the default scorer, `metawrap2 score`, bin sets scored in parallel in `bin_refinement`, progress heartbeat, low-utilisation warning, verified downloads, GPU check, external benchmark arms, `--preset gpu` (was `slow`), aligner index reuse, real-sample benchmarks on four datasets, CAMI2 bin counts against the known answer | CheckM2 replaces CheckM1 (`--checkm1` for the old scorer, now on the reduced tree); `--preset gpu` trains on cuda; heartbeat on |
| [2.1.3](2.1.3.md) | Installation fixes, PDF report, MIMAG tags, Bracken, eggNOG-mapper, functional hierarchy images, tutorial, CAMI2 oral and skin benchmarks | none |
| [2.1.2](2.1.2.md) | Functional annotation, viruses, AMR, diversity coverage, strains, long reads: 13 new modules and flags | GUNC, CheckM2 and GTDB-Tk pins raised; CoverM identity floors set; `classify_bins` taxator-tk deprecated |
| [2.1.1](2.1.1.md) | Three-binner `--preset slow`, measured end to end | `--preset slow` = metaBAT2 + SemiBin2 + COMEBin |
| [2.1.0](2.1.0.md) | Benchmark harness, first benchmarked default, chimerism detection | default tier = metaBAT2 + SemiBin2; GUNC on by default; depth identity floor 90% |
| [2.0.1](2.0.1.md) | Pipeline driver, verified resume, run history, one-command install | none |
| [2.0.0](2.0.0.md) | Python port of metaWRAP with the same algorithms, tools and results | none |

## Definitions

A clean high-quality MAG is a bin that is ≥70% complete and ≤10% contaminated by CheckM2 and
non-chimeric by GUNC, counted by joining the two reports per bin. Cost is CPU-hours measured by
reaping the child process, reported in its own column next to quality (no quality-per-cost ratio).
End-to-end arms assemble their own contigs; binner arms bin the CAMI2 gold assembly. Results from
the two designs are not compared with each other. [Benchmarks](../docs/benchmarks.md) describes
both.
