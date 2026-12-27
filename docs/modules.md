# Modules

MetaWrap2 keeps MetaWrap1's modules and adds new ones. `metawrap2 <module> -h` lists every option
for a module; this page covers what each module does, its main options and defaults, and measured
behaviour where it helps choose an option. Comparisons between tools are in
[Benchmarks](benchmarks.md).

Each module runs in a conda environment grouped by workflow; see [Installation](installation.md).
`metawrap2 install-env --all` builds all of them, and `metawrap2 check <module>` verifies a module's
tools inside the environment the run will use.

## Pre-processing

### read_qc

Read trimming and host (e.g. human) read removal.

- `--trimmer` - fastp (default) or `trim-galore`. On the 10 CAMI2 GI samples fastp kept slightly
  more reads, bases and Q30 bases for 5.8% fewer CPU-hours and 29% less wall time; it runs in one pass
  and scales past cutadapt's 4-thread limit. Trim Galore peaks at 0.1 GB of memory, fastp at 1.3 GB.
  See [Benchmarks](benchmarks.md#defaults-chosen-from-measurement); re-measure with
  `metawrap2 benchmark run cami2_gi trimmer`.
- `--fastp-quality-trim` - adds `--cut_front --cut_tail --cut_mean_quality 20` so that fastp trims.
  Off by default because the benchmark set has no low-quality reads to measure it on.
- `--cleanup` - delete the host reads bmtagger pulled out (`host_reads_1/2.fastq`, which on a
  contaminated library is most of the input) and any trimmed or de-interleaved copy left in the
  output directory, once the clean reads are written. The clean reads, both FastQC reports and the
  trimmer's report are kept. Off by default; see
  [Intermediate files](usage.md#intermediate-files).

Retention is reported from the trimmer's own report, e.g. `12,621,104 pairs in ->
5,243,141 out (41.5%): 58.5% removed by quality filtering`, and the run warns when under 70% of reads
are kept.

With default settings fastp does no trimming and discards a read whole when more than 40% of its
bases are below Q15. On one library of 2010-era 75 bp reads this removed 58.5% of the reads, where
trim-galore (which trims the low-quality tail and keeps the shorter read) kept 95%, and `nonpareil`
on the fastp output estimated five times as much additional sequencing. For old or low-quality
libraries use `--trimmer trim-galore` or `--fastp-quality-trim`.

### filter_reads

Thins paired reads whose k-mers the samples given already cover, with `mw2norm`, so an assembly of
the result holds fewer distinct k-mers and fits in less memory. `assembly --filter-reads` runs the
same filter on the pair it is about to assemble; this module runs it on its own, for reads that are
assembled by hand or filtered once and used several times.

```
metawrap2 filter_reads -o FILTERED -1 A_1.fastq -2 A_2.fastq -1 B_1.fastq -2 B_2.fastq
```

Repeat `-1`/`-2` for every sample that shares an assembly. One run writes one pair,
`filtered_1.fastq.gz` and `filtered_2.fastq.gz`, with `filter_stats.json` beside them. It is one
pair because a read is dropped when the samples given already cover its k-mers, which cannot be
decided a sample at a time; the per-sample counts are in the stats file. To thin each sample on its
own, run the module once per sample.

The output is assembler input. Do not align it for `coverage`, `binning` or `quant_bins`: thinning
flattens the differential-coverage signal the binners separate genomes by, so those steps read the
raw per-sample reads.

`--filter-target`, `--filter-k`, `--filter-per-sample-cap` and `--filter-memory` are the same four
options as on `assembly`, with the same defaults; the measurements and the install command are
under [`assembly --filter-reads`](#assembly). Long reads are refused: the filter counts k-mers over
a pair and writes a pair back.

### assembly

Metagenomic assembly with MEGAHIT (default) or metaSPAdes, plus QC.

A re-run over an existing output directory resumes MEGAHIT from its own checkpoints only when that
directory can be resumed: `options.json` and `checkpoints.txt` present, a step past the read
library logged as done, and the temporary directory named in `options.json` still holding
`reads.lib.bin`. MetaWrap2 removes its scratch when a run stops on an error or a signal, so in
practice a run killed outright (SIGKILL, a lost node) is the one that resumes. Otherwise, or when an
earlier `--continue` attempt logged no new checkpoint, or under `--force`, MetaWrap2 says so in the
log and clears its own MEGAHIT directory to start the assembly over.

- `--metaspades` - on three CAMI2 GI samples co-assembled, a 38% longer N50 (12.9 kb vs 9.3 kb) for
  3.2x the CPU-hours, 9.7x the peak memory (140 GB vs 15 GB) and 14% fewer bases assembled. Use it
  when contiguity matters and the memory is available. Re-measure with
  `metawrap2 benchmark run cami2_gi assembler`.
- `--megahit --metaspades` - hybrid mode: MEGAHIT assembles the reads that did not map to the
  metaSPAdes scaffolds, and the two are merged. The alignment is piped into the filter (nothing
  written to disk) and the scaffold index is deleted once the FASTQ is written.
- `--megahit-args`, `--metaspades-args` - extra arguments appended to that assembler's command
  line, for a flag this module does not expose: `--megahit-args '--no-local --min-count 3'`. An
  argument MetaWrap2 sets itself is refused by name (`-o`, `-1`, `-2`, `-r`, `-t`, `-m`,
  `--tmp-dir`, `--continue`, `--restart-from`), because a second one would either be ignored or
  send the output where the module does not look for it. Anything passed this way is part of the
  run's own record, since the result depends on it.
- `--filter-reads` - thin reads whose k-mers the co-assembly group already covers before assembling,
  with `mw2norm`. Off by default on `assembly` itself; `run` and `cohort` pass it to every paired
  assembly step, and a sheet turns it off with `--no-filter-reads` (below).
  `metawrap2 install-env assembly` (or `install-env norm`) creates `metawrap2-norm` and compiles
  `mw2norm` into it from the source vendored in the package; the crates are vendored too, so the
  build needs no network. `doctor norm` probes it. Without it the run stops at the filter step and
  names that command.

  The assembler sees the filtered reads and nothing else does. The paths recorded for the run stay
  the raw ones, so a later `coverage` aligns the raw reads and the binners keep the
  differential-coverage signal thinning flattens. One invocation covers the whole group, because a
  read is dropped when the group already covers its k-mers.

  On six cohorts of 1 to 20 samples it removed 59% to 80% of read pairs, cut peak assembly memory by
  54% to 81% and assembly wall clock by 29% to 54%. Clean MAGs went to 198 from 180 on the Hadza
  sample and to 90 from 79 on the faecal-transplant series; against the truth on the four simulated
  cohorts the high-quality genome count moved by -4 to +2
  ([Benchmarks](benchmarks.md#filtering-reads-before-assembly)). Its own pass costs 4.0 to 8.8
  CPU-hours and runs on about 1.4 cores, so it adds wall clock even where it saves CPU. It is off by
  default on `assembly` because one 18-sample group outside that set lost 16.7 of 118 clean MAGs.

  `--filter-target` (20) is the coverage it thins towards, `--filter-k` (20, at most 32) the k-mer
  length, `--filter-per-sample-cap` (2) the cap on one sample's share of the group's kept pairs, and
  `--filter-memory` the sketch size in GB (this run's budget by default). The filter applies the
  linear redundancy rule, which a sweep over all six cohorts found no setting improved on. The same
  four options, and the filter itself, are also a module of their own:
  [`filter_reads`](#filter_reads).

  In a `run` or `cohort` study the flag and its options go in the sample sheet:

  ```toml
  [modules]
  assembly = ["--filter-reads", "--filter-target", "30"]
  ```

- `--no-filter-reads` - assemble every read. The default on `assembly` itself, and the way to turn
  the filter off for the assembly step of a `run` or `cohort` study:

  ```toml
  [modules]
  assembly = ["--no-filter-reads"]
  ```

- `--aligner` - the aligner for hybrid mode, from the registry `binning` and `blobology` use.
  Default bwa. On a 273k-scaffold metaSPAdes assembly and its 3-sample reads, bwa took 5.45
  CPU-hours and passed 2,867,680 unmapped reads to MEGAHIT; minimap2 took 0.62 and passed 4,113,486
  (44% more; 1,249,798 reads mapped by bwa were unmapped by minimap2, 3,992 the other way, Jaccard
  0.695). MEGAHIT assembles the extra reads a second time, and the merge cannot tell a duplicate
  contig from a novel one. (In `binning` the aligner only feeds a depth estimate, so minimap2 is the
  default there.)
- `--keep-graph` - keeps each assembler's graph as `assembly_graph.<assembler>.{gfa,fastg}`, for
  plasmid-aware binning, graph-aware binners and Hi-C placement. Off by default. metaSPAdes and
  metaFlye GFAs are hard-linked (121 MB and 2.3 MB measured, no extra disk). MEGAHIT's is built with
  `megahit_toolkit contig2fastg` (235 MB, two seconds on one core) at the largest k MEGAHIT wrote,
  which can differ from the configured one. It is a separate resumable step, so
  `--resume --keep-graph` adds a graph to a finished assembly. Without the flag nothing is deleted.
- `--cleanup` - delete the assemblers' working files once `final_assembly.fasta` and its QUAST
  report are written: metaSPAdes' per-k directories, its `corrected/` copy of the reads,
  `before_rr.fasta` and `long_scaffolds.fasta`, MEGAHIT's `intermediate_contigs/`, metaFlye's
  numbered stage directories, the hybrid path's `unused_by_metaspades.fastq`, and the pair
  `--filter-reads` wrote. Each assembler's own assembly, the graphs and every log are kept, so
  `--resume --keep-graph` still works. Removing the filtered pair clears the `filter_reads`
  checkpoint, so a later `--resume` filters again. Off by default; see
  [Intermediate files](usage.md#intermediate-files).

Hybrid mode cannot be smoke-tested on the `tiny` fixture: metaSPAdes' error correction exits with
*Failed to determine offset!* on its synthetic quality strings. The remapping stage runs on the
fixture when given scaffolds.

### assembly (long reads)

`-L reads.fastq --read-type {ont,ont-hq,pacbio,pacbio-hifi}` assembles with metaFlye. Several `-L`
files are co-assembled as one dataset. `--meta` is always passed.

`--long-read-assembler {metaflye,metamdbg,myloasm}` picks the assembler (default `metaflye`).
metaMDBG and myloasm run in the opt-in `metawrap2-longasm` environment
(`metawrap2 install-env longasm`; metaMDBG 1.4 and myloasm 0.7.1, capped below their next minor
release because their contig headers are parsed). Each `--read-type` maps to these flags:

| `--read-type` | metaFlye | metaMDBG | myloasm |
|---|---|---|---|
| `ont` (R9, fast basecalling) | `--nano-raw` | refused | refused |
| `ont-hq` (R10.4+, sup/hac) | `--nano-hq` | `--in-ont` | `--nano-r10` |
| `pacbio` (CLR) | `--pacbio-raw` | refused | refused |
| `pacbio-hifi` | `--pacbio-hifi` | `--in-hifi` | `--hifi` |

metaMDBG and myloasm document HiFi and R10 nanopore reads only, so the other two platforms are
refused before anything runs, with a message pointing to metaFlye. `--long-read-assembler` without
`-L` is refused too.

The output is the same for all three: `final_assembly.fasta`, filtered at `-l` and sorted longest
first, with each contig named by the assembler's own identifier (`contig_1` from metaFlye, `ctg0`
from metaMDBG, `u253ctg` from myloasm). The assembler, its flag and the read scan go to
`long_read_report.tsv`. The working directory is `flye/`, `metamdbg/` or `myloasm/`.

`contig_circularity.tsv`, beside the assembly, holds one row per contig in it: `contig`, `length`,
`circular` (yes/no) and the assembler's own call. metaFlye's call is the `circ.` column of
`assembly_info.txt` (`Y`/`N`), metaMDBG's is the `circular=yes|no` header field, and myloasm's is
the `_circular-yes|no|possibly` part of the contig's first word. myloasm writes `possibly` for a
self-loop with low depth or other edges in the graph; it is recorded but not counted as circular.
Short-read assemblies write no table. `bin_refinement -a final_assembly.fasta` reads it (see
[bin_refinement](#bin_refinement)).

With `--keep-graph`, myloasm's `final_contig_graph.gfa` is hard-linked as
`assembly_graph.myloasm.gfa`; its segments carry the contig names used in `final_assembly.fasta`.
metaMDBG writes no graph during assembly, so `metaMDBG gfa` builds one at the largest k it kept
under `tmp/pass_k<k>/`, kept as `assembly_graph.metamdbg.gfa`. Its segments are unitigs (`utg0`);
`metamdbg/assemblyGraph_k<k>_contigPath.tsv` maps contigs to them. `--cleanup` removes metaMDBG's
`tmp/` and myloasm's numbered stage directories and `binary_temp/`, so build metaMDBG's graph
before cleaning up.

metaMDBG and myloasm have not been benchmarked in MetaWrap2. Their flags, output parsing, graphs
and cleanup were checked by running each tool on simulated HiFi reads from two circular genomes.
That run does not measure assembly quality on a real metagenome, and the nanopore path was not run.
metaFlye stays the default until the three are compared on the same data.

The platform setting (`metawrap2.longreads`) maps to Flye's `--nano-hq`, minimap2's `-x map-ont` and
SemiBin2's `--sequencing-type=long_read`. The reads are checked against the declared platform
(this flags a short-read FASTQ passed to `-L`, or HiFi declared for nanopore-accuracy data), and
N50, median, the fraction over 10 kb and the count under 1 kb go to `long_read_report.tsv`.

On 25× simulated R10 nanopore reads over three CAMI2 MAGs (2.50 Mbp): 72 contigs, 2.41 Mbp, N50
57.9 kb. Bin with `binning --long-read-type ont-hq`, which maps with `map-ont`; with the short-read
preset coverage is low and uneven. See the
[2.1.2 release notes](https://github.com/ursky/MetaWrap2/blob/main/releases/2.1.2.md#85-long-reads).

Not implemented: short-read polishing (unmeasured risk of changing one strain's consensus to a
relative's), and merging long- and short-read assemblies (the duplicate-contig problem above).

### kraken2

Taxonomy profiling of reads or contigs, with a kronagram.

- `--bracken` - adds a Bracken abundance estimate at one rank (`--bracken-rank`, default species).
  kraken2 counts reads at the lowest node all their k-mers agree on, so a species' reads are split
  between its own node and its genus; Bracken redistributes them downward.
- `--bracken-db` - default: the kraken2 database directory, where `bracken-build` writes.
- `--bracken-read-length` - must match a `databaseNmers.kmer_distrib` file in that directory. The
  standard kraken2 database ships 50, 75, 100, 150, 200, 250 and 300 bp.

Bracken files must be built by `bracken-build` from the same kraken2 database. A run takes seconds
per sample on one core; building costs one kraken2 classification of the reference set per read
length. Outputs: a `.bracken` table per sample and `bracken_abundance.tsv`, in the long format
`catalogue` writes and `diff_abundance` reads. Assemblies are skipped with a warning. Without
`--bracken` the kraken2 output is unchanged.

### nonpareil

Diversity coverage: how much of each community the reads cover, and whether samples can be
compared.

Inputs: forward reads only (`-r`), QC'd (Nonpareil assumes error well below 5%).

Per sample it reports C (abundance-weighted average coverage), Nd (the Nonpareil diversity index,
comparable across samples) and the effort to reach `--target-coverage` (default 95) as a multiple of
what was sequenced. Model fitting is a Python port of Nonpareil's R package (`metawrap2.nonpareil`)
that reproduces R's C, Nd, LRstar, model r and both gamma parameters to six significant figures on
Nonpareil's example datasets.

- `--kernel {auto,kmer,alignment}` - `auto` (default) uses the faster k-mer kernel unless a sample's
  mean read length is under twice k, in which case the whole cohort uses the alignment kernel. On
  ERR011347 (mean 34 bp; 11 k-mers per read at k=24) the k-mer kernel gave 50.5% coverage and 47x
  more sequencing, the alignment kernel 83.0% and 4.4x; about 4 and 16 minutes per sample.
- `--seed` (default 1337) - passed to the alignment kernel as `-r`. Unseeded, two runs gave 83.0% and
  84.3%. The k-mer kernel has no seed, so its subsampling is not reproducible.
- `--no-filter` - skip removing reads shorter than k, which the k-mer kernel refuses (3.4% of one
  real sample). The filtered count is reported.

Under the k-mer kernel effort is in k-mers (`AL` is L-k+1 per read); each row gives `effort_unit` and
the sequenced base pairs.

On the ERR011347-9 test samples QC'd with `--trimmer trim-galore`
(32-49 bp, alignment kernel): coverage 84.4%, 74.6% and 89.4%, Nd 17.3-18.6, 2.5x to 8x more
sequencing to reach 95%. With fastp's defaults the 75 bp reads survive, `auto` picks the k-mer
kernel, coverage is near 0.65 and the effort projection three times higher; Nd stays at 17.3-18.7.
Report the QC and kernel with the coverage. See the
[2.1.2 release notes](https://github.com/ursky/MetaWrap2/blob/main/releases/2.1.2.md#5-diversity-coverage).

## Bins

### binning

Initial binning with metaBAT2, MaxBin2, CONCOCT, SemiBin2, VAMB and/or COMEBin. `metawrap2 binning`
has no default binner and needs at least one binner flag or a preset; `metawrap2 run` uses metaBAT2
and SemiBin2 (as of 2026-10-09), which needs the `metawrap2-learned` environment (~1.5 GB of
pytorch, built by `quickstart`).

Reads are positional, and `-1`/`-2` are accepted as in `assembly`, repeatable and mixable with
positional files. A bin or read directory that yields nothing names the suffixes it does hold:
MetaWrap1 writes bins as `.fa` where MetaWrap2 reads `.fasta`, and that message is what tells the
two apart.

With no `--device`, the learned binners train on the CPU so that a run is reproducible on any host.
On a machine with GPUs the run now says so and names `--device cuda`, which was about thirty times
faster per epoch on the run that was measured; the default itself is unchanged.

`--near-threshold-margin C,X` keeps bins that fall short of `-c`/`-x` by up to C completeness
points and X contamination points, for example `--near-threshold-margin 10,0` with `-c 90 -x 5`.
Bins meeting `-c`/`-x` are still chosen first and **the set of them is identical to the same run
without the margin**: candidates are ranked in two tiers, the requested tier is packed before any
near-threshold candidate is considered, and the lookahead guard only ever compares a candidate with
alternatives of its own tier. The extra bins can only use contigs that nothing in the requested tier
claimed, and both `work_files/consolidated_bins.tsv` and the delivered
`metawrap_<c>_<x>_bins.stats.tsv` carry a `tier` column reading `requested` or `near_threshold`, so
a downstream step can keep or drop the extra tier without re-scoring anything. The `tier` column is
written only when a margin was asked for.

Why it exists: the thresholds are applied to CheckM2's estimate and the comparison is strict, so
without a margin a bin the estimator puts at 89.4% complete, or at exactly 90.0%, is discarded by
`-c 90` even when it is in truth more complete than that. The margin makes estimation error near the
boundary cost a ranking position instead of the bin. It is off by default because it changes the
recovered genomes.

Prefer a completeness-only margin. Measured against the CAMI gold standards at `-c 90 -x 5`, a
`10,5` margin on four datasets added 12 to 51 bins, of which only 1 to 4 were genuinely
near-complete genomes; `10,0` keeps most of that gain while admitting far fewer genuinely dirty
bins, because the contamination the estimator under-reports is exactly the contamination widening
`-x` lets through ([Benchmarks](benchmarks.md#consolidators-given-identical-bin-sets)).

**The default consolidator changed.** The default is now `--consolidator refiner`, which selects
by score and sequence novelty. The method gated on `-c`/`-x` that was the default in 2.1.6 is
unchanged and still selectable as `--consolidator strict-refiner`, and `--contamination-weight` and
`--near-threshold-margin` belong to it. Every run records the method it used in `run_config.json`
and in `work_files/consolidator.txt`, and `--resume` refuses to continue a run of one method as
another; a run recorded under an older name resumes as the method it used.

Older spellings all still work and are not listed in `--help`: `--consolidator coverage` and
`--consolidator default` mean `refiner`, `--consolidator metawrap2`, `--consolidator strict` and
`--consolidator hybrid` mean `strict-refiner`, `--coverage-consolidator` asks for the refiner,
and `--coverage-protect`, `--coverage-max-covered` and `--coverage-min-length` are the former
spellings of `--max-recall`, `--max-covered` and `--min-bin-length`.

The module delivers its full set either way. `metawrap2 run` and `metawrap2 cohort` pass only the
bins meeting `-c`/`-x` on to the steps after refinement, so a pipeline run's MAG set does not change
with the default ([Usage](usage.md#what-the-pipeline-passes-on)).

Both built-in methods build the same candidate pool, intersections, unions and differences over
cliques of overlapping input bins, each scored with CheckM2. They differ in the selection. The
refiner ranks candidates on CheckM2 completeness minus a weighted CheckM2 contamination term and
admits a candidate only while most of its sequence is still novel against the bins already kept,
which replaces pairwise contig dereplication: pairwise containment normalises by the smaller of two
bins, so it cannot see sequence a candidate shares with several kept bins at once.

**`-c` is deliberately not a gate under the refiner.** A gate on the candidate pool deletes a genome
before selection can reach it whenever the estimator misjudges its only good bin, and on CAMI3 toy
the estimator puts the best input bin of a truly near-complete genome at a median 12.2%
completeness, which a 90/5 gate cannot see at all. The post-consolidation cleanup follows the
method, so `-c` is not reapplied at the last step either.

One case departs from that and the run says so when it happens: given a single bin set there is
nothing to consolidate, and the final set is cut at `-c`. So a one-set run is gated where a run of
two or more is not, and the two are not comparable at the same `-c`.

**A run that chooses nothing stops.** If the candidate pool is not empty and the chosen set is, the
run is refused rather than written as an empty bin set, because a count of zero cannot be told apart
from a sample that holds no recoverable genome and every consumer reads the count rather than the
exit code. The message names the cause: no candidate carried a score, or every candidate measured
0 bp because the assembly given with `-a` does not share contig names with the bin sets, or the
chosen-set limits removed everything, in which case it prints `--min-bin-length` and the
contamination ceiling that applied. This applies to the refiner only: `--consolidator
strict-refiner`, `--consolidator dastool` and `--mw1-refinement` gate on `-c` and `-x`, so an empty
set under them means nothing met the thresholds: they write an empty final bin set, warn, and
exit 0, so one sample with no genome at the request does not stop a study.

**`-x` is honoured.** It sets a ceiling on the chosen set, where it cannot remove a genome that is
already represented, and the post-consolidation cleanup applies the same ceiling, so the two cannot
disagree. The limit is the stricter of `-x` and the method's own 50% ceiling: `-x 5` delivers nothing
above 5% contaminated, and `-x 60` does not relax past 50. Completeness is the threshold this method
does not apply; to gate the delivered bins on `-c` as well, use `--consolidator strict-refiner`, or
filter the stats table.

**The published arms were measured with the 50% ceiling alone in force**, with no `-x` narrowing it,
so a run at a strict `-x` delivers fewer bins than the tables below and in
[Benchmarks](benchmarks.md#consolidators-given-identical-bin-sets) show. Those numbers are measurements and are
not restated for the shipped limit; read them as the method's recall at its own ceiling.

**What the change is based on.** Nine arms were scored in one AMBER run per cohort against one gold
standard on the four CAMI cohorts, counting distinct genomes recovered rather than bins
([Benchmarks](benchmarks.md#consolidators-given-identical-bin-sets)). At the shipped setting, with `--max-recall` off, the
method recovers more distinct genomes at both 90/5 and 70/10 than Binette, DAS Tool, MAGScoT, UniteM
and each of the three input binners on three of the four cohorts; on CAMI2 skin it is one
near-complete genome behind the best competing arm and ahead of all of them at the high-quality
tier. Its near-complete bin count equals its near-complete genome count on all four cohorts, so no
clean bin it delivers duplicates a genome it already recovered. That is why this setting ships and
`--max-recall` does not: it recovers 7 to 11 more near-complete genomes per cohort and takes total
bins per near-complete genome to 2.3-4.8x.

**Three caveats travel with the refiner.**

- The method as measured also carried a marker-gene contamination term, from duplicated single-copy
  markers and weighted separately from CheckM2's. Nothing in MetaWrap2 computes marker genes for
  candidate bins, so what ships is the CheckM2-only variant of the measured method. The API keeps
  the marker term, so a caller that supplies it reproduces the measured configuration.
- On real datasets, where there is no gold standard and clean MAGs are counted per bin, the
  advantage largely disappears once the method's own output is dereplicated, and it loses
  high-quality MAGs on two of the four datasets. Run `dereplicate` on its output if one bin per
  genome is what you want.
- It has never been scored against `--consolidator strict-refiner` through one gold standard. The
  table says it beats every competing tool that could be put through the same gold standard; it does
  not yet say what it does against the method it replaces. The `consolidator` comparison
  (`metawrap2 benchmark run <dataset> consolidator`) now has an arm for each method, which is how
  that cell gets filled.

| flag | default | what it does |
|---|---|---|
| `--consolidator refiner` | the default | selects by score and sequence novelty instead of by `-c`/`-x` gating |
| `--max-covered F` | 0.20 | largest share of a candidate's base pairs that may already be covered before it is passed over |
| `--max-recall` | off | also keep a high-quality candidate whose coverers are dirtier, the signature of a chimera that absorbed a clean genome; recovers 7 to 11 more near-complete genomes per CAMI cohort and takes total bins per near-complete genome to 2.3-4.8x |
| `--min-bin-length BP` | 500000 | smallest bin kept, applied to the chosen set and never to the pool |

The refiner's three flags are refused with `--consolidator strict-refiner`, `--consolidator dastool`
and `--mw1-refinement` rather than ignored, and `--contamination-weight` and
`--near-threshold-margin` are refused with the refiner for the same reason; each message names the
method to use instead.

`--preset {default,deep,exhaustive}` picks a binner set. `deep` adds COMEBin and trains it and
SemiBin2 on a GPU (`--device cuda` unless `--device` is given); on a CPU COMEBin costs about 33x
more per training epoch ([Benchmarks](benchmarks.md#which-preset-to-run)). `gpu` and `slow` are
accepted as aliases of `deep`.

`exhaustive` runs all six binners (metaBAT2, MaxBin2, CONCOCT, SemiBin2, VAMB and COMEBin) and, like
`deep`, defaults to `--device cuda`. **No benchmark here recommends it.** The table below is the
reason: MaxBin2 costs 24.5 CPU-hours against metaBAT2's 1.5 and only 37.7% of all the bins in its own set
pass the chimera check, CONCOCT costs 238 CPU-hours, and the consolidator comparison found that more input
bin sets do not by themselves yield more genomes. It is there because `bin_refinement` takes any
number of bin sets and because for one difficult sample, or to see what each binner contributes on
your own data, you may want all of them. Expect it to cost more than every other preset together.

Clean high-quality MAGs (≥70/≤10 and non-chimeric by GUNC) from binning CAMI2 GI's gold assembly:

| tier | binners | HQ | clean HQ | clean/HQ | CPU-h |
|---|---|---|---|---|---|
| `default` | metaBAT2 + SemiBin2 | 131 | 114 | 87.0% | 86.8 (17 on a GPU) |
| `deep` | metaBAT2 + SemiBin2 + COMEBin | 183 | 177 | 96.7% | 52.8 on a GPU |

A CPU run of COMEBin says what it costs before it starts:

```
COMEBin is training on the CPU, which costs about 33x more per epoch than on one GPU (about 0.95 hours per epoch against 102.5 seconds, over 200 epochs). Train it on a GPU with --device cuda, or --device auto on a machine with one (the measured peak was 4.7 GB of GPU memory), or run --preset default, which bins with metaBAT2 and SemiBin2 and leaves COMEBin out.
```

The message is printed once, after `--device auto` has resolved, so it also covers `--comebin`
named without a preset. SemiBin2 and VAMB have no such message: their CPU runs cost hours.

A preset never overrides a binner you named. On real per-sample assemblies the tiers are closer
together; end to end, `default` gives 53 clean MAGs against MetaWrap1's 48 for 43.8 CPU-hours
against 52.5, and `deep` 60 against COMEBin alone's 57. See [Benchmarks](benchmarks.md#defaults-chosen-from-measurement) for both
designs and the choice of third binner.

Binner flags:

- `--metabat2`, `--maxbin2` - read the shared depth table `work_files/contig_depth.txt`. MaxBin2's
  per-sample abundance files take its mean columns. `--maxbin2-max-iteration` sets the EM iteration
  limit (default 50, MaxBin2's own); on a 418k-contig co-assembly of 36 samples one iteration took
  about 53 minutes, so 50 take about 40 hours. Binning costs in Benchmarks (3 samples, 17-63k
  contigs) do not scale to that size.
- `--concoct` - opt-in (since 2026-10-02). On `cami2_gi` it used 192 of the 213 binning CPU-hours of
  a three-binner run, for 74 clean MAGs against the classical pair's 64. Coverage comes from
  `concoct_coverage_table.py`; its depths run ~1.73x the jgi table's because `samtools bedcov`
  applies no identity filter.
- `--semibin2` - reads the BAMs (`--input-bam`). `--random-seed` is fixed. Needs contigs of at least
  4000 bp and drops bins under 200 kb regardless of `--min-len`.
- `--vamb` - variational autoencoder over composition and abundance (`--bamdir work_files`). Set
  away from VAMB's defaults: `--minfasta` 200 kb (otherwise no FASTA files), `-o ''` (no binsplitting
  on the `C` separator) and `-m 250` (so contigs `-l` asked for are not discarded). `--seed` is
  fixed, though VAMB does not guarantee determinism.
- `--comebin` - contrastive learning over six augmented views, Leiden clustering at several
  resolutions, chosen by single-copy markers. Runs `run_comebin.sh`; its env includes FragGeneScan,
  HMMER and pplacer. `-d` follows `--device`, `-s` is passed, and `-l` is applied by pre-filtering
  the assembly when `--min-len` is above COMEBin's built-in 1000 bp. Completed stages are kept across
  `--resume`. On CPU, over three CAMI2 samples, it reached epoch 20 of 200 after 305 CPU-hours.
  `--comebin-seed N` sets `-s` (default 1337).

  COMEBin always trains with `--earlystop` and writes nothing when the early stop fires, so a run
  that stopped at epoch 113 and one that ran all 200 epochs end with the same log lines. After
  COMEBin finishes, binning reads the epoch lines of
  `work_files/comebin_out/comebin_res/training.log` (the last training session in it, since the log
  is appended to) and COMEBin's `config.yml`, prints one line such as
  `COMEBin stopped at epoch 113 of 200 (early stop); seed 1337, device cuda:0`, and records the
  epoch reached, the schedule length, whether it stopped early, the seed and the device in
  `comebin_training.json` in the output directory and under `comebin_training` in
  `run_config.json`. A log with no epoch lines is recorded as such, with the epochs left unknown,
  and the seed and device fall back to the values MetaWrap2 passed when COMEBin wrote none. A
  `--resume` that skips COMEBin copies the earlier summary into the new record.

Memory. Before anything is aligned, binning estimates the step's peak memory from the assembly
(contigs of at least `-l`, total length), the number of samples, the read files and the binners,
and prints it. The peak is the largest single process, and on the runs measured it was SemiBin2:

- With fewer than five samples SemiBin2 clusters without abundance features and builds a dense
  contigs x contigs depth matrix per sample in float32, holding up to three at once. Its memory
  grows with the square of the contig count and not with read depth. One deeply sequenced gut
  sample, 311,234 contigs of at least 1 kb, needs one 361 GiB matrix, and the binning step peaked
  at 365.6 GiB (369 GiB with `--preset deep`); a 3-sample faecal series of 92,227 contigs needs
  three of 31.7 GiB and peaked at 97.3 GiB. With five or more samples no such matrix is built,
  and four simulated cohorts of 10 to 20 samples peaked at 24 to 26 GiB.
- The `samtools sort` buffer is a quarter of `-m` split over the sort threads, at most 2 GB per
  thread, so about 19 GiB at eight threads however large the budget.

When the part of the estimate that follows from the inputs (the SemiBin2 matrices and the sort
buffer) is larger than `-m` / `[limits]` or the machine, binning stops before it starts, says how
many contigs SemiBin2 would bin and which `-l` would fit. `--skip-memory-check` starts it anyway
with a warning. When only the observed parts push the estimate over (SemiBin2's other memory, the
cohort figure, COMEBin's 12 GB CPU peak, the aligner), it warns and starts. These figures come
from three datasets, so they are conservative and can be wrong for very different data.

SemiBin2, VAMB and COMEBin share `metawrap2-learned` (`metawrap2 install-env learned`), which ships a
CUDA-capable pytorch. All three apply a 200 kb minimum bin size. Benchmark arms: `semibin2`,
`metabat2_semibin2`, `vamb`, `metabat2_vamb`, `comebin`, `metabat2_comebin`, and the `semibin2_gpu`
/ `vamb_gpu` / `comebin_gpu` GPU arms.

Other options:

- `--device {cpu,cuda,cuda:N,auto}` - where the learned binners train. Default cpu, because GPU and
  CPU runs of the same seeded network can give different MAGs. `auto` uses a GPU if that binner's
  torch sees one and falls back to the CPU otherwise. `--preset deep` defaults to cuda; an explicit
  `--device` overrides it. Peak VRAM is recorded: COMEBin 5.71 GiB (two skin samples, four gold assemblies), SemiBin2
  0.41-0.68 GiB on two CAMI2 skin samples and 2.75 GiB on a 36-sample water co-assembly, VAMB
  0.56 GiB, so an 8 GB card runs all three on that data. See [Hardware](hardware.md).

  `cuda:N` pins the step to card N with `CUDA_VISIBLE_DEVICES`. Before each GPU step the card is
  checked with `nvidia-smi` and a line gives the card, its utilisation, its free memory and any
  process holding it. An index above the device count ends the run (the pin would hide every card,
  and the binner would fail at its first allocation or train on the CPU). A card in use (another
  process on it, or 25% utilisation or more) gives a warning and the step shares it. Bare `--device cuda` pins nothing: the binner's framework picks a card, usually
  cuda:0, and does not fall back to the CPU when every card is busy; the preflight lists which
  cards are free. With no `nvidia-smi`, or a driver that does not answer, the preflight says so and
  the step starts. `--device cpu` probes nothing, and `--dry-run` skips the check.
- `--skip-memory-check` - start even when the memory estimate above does not fit; the estimate is
  then printed as a warning.
- `--gpu-strict` (also `--strict-gpu`) - refuse to start a learned binner on a card another
  process is using, instead of warning and sharing it. Use it for benchmark runs: a shared card
  inflates the step's wall time and its GPU trace includes the other job. Same as the global
  `metawrap2 --gpu-strict` or `[limits] gpu_strict = true`.
- `--min-identity PERCENT` - minimum alignment identity for a read to count toward depth (default
  90). `jgi_summarize_bam_contig_depths` uses 97, which on CAMI2 GI discards half the mapped bases.
  `--min-identity 97` applies jgi's floor, for comparison with MetaWrap1 or metaBAT2's published
  validation, and gives a table close to jgi's but not the same one: identity here is NM over the
  read's query length including soft-clipped bases, where jgi divides by the aligned length, so a
  read with a long soft clip passes a looser floor than the one asked for. `0` disables the
  filter. One set of alignments, metaBAT2 on each table:

  | floor | mean depth | bins | AMBER F1 | purity | HQ | clean HQ |
  |---|---|---|---|---|---|---|
  | none | 15.71 | 90 | 0.6607 | 0.8374 | 48 | 45 |
  | ≥90 (default) | 15.70 | 88 | 0.6624 | 0.8375 | 48 | 47 |
  | ≥95 | 13.46 | 86 | 0.6574 | 0.8264 | 43 | 40 |
  | ≥97 *(jgi's)* | 8.35 | 74 | 0.6371 | 0.8175 | 37 | 35 |
  | ≥99 | 1.48 | 21 | 0.2452 | 0.7904 | - | - |

  Measured on one dataset with one binner; see [Benchmarks](benchmarks.md#defaults-chosen-from-measurement).
- `--aligner {minimap2,bwa,bwa-mem2}` - default minimap2. On one CAMI2 GI sample, minimap2 and bwa
  gave bins of the same quality (AMBER F1 0.4519 against 0.4493) for 1.37 CPU-hours against 7.77.
  bwa-mem2 matches bwa's depths exactly at 1.5x its speed and needs 23.6 GB of RAM against 9.8.
  This was measured on CAMI2's gold assembly; aligners differ more on fragmented assemblies.
- `--depth <table>` - bin from an existing depth table, with no reads or alignment (metaBAT2 and
  MaxBin2 only; other binners are refused by name). The table is checked against the assembly: no
  overlap is an error, a partial overlap is reported both ways (contigs with no row are left
  unbinned; extra rows are expected from a cohort slice). See [coverage](#coverage).
- `--bams DIR` - bin from existing BAMs (from `coverage --split-bams`, or kept by
  `coverage --keep-bams` / `binning --keep-bams`), so alignment and binning can run on different
  machines. BAMs are symlinked, never deleted, and their headers are checked against the assembly.
  With `--depth` as well, the table serves metaBAT2 and MaxBin2, the BAMs the rest, and nothing is
  aligned.
- `--keep-bams` - keep the per-sample BAMs, `.bai` indexes and the aligner's index. By default these
  are deleted from `work_files/` once every binner has its depth. **Budget for them by read volume,
  not by a flat figure per sample**: the BAM is roughly the size of the sample's compressed reads,
  and while it is being written the `samtools sort` temporaries beside it come to about as much
  again. On one deeply sequenced sample, 287 million read pairs against a 1.2 GB assembly, that was
  13 GB of BAM and 33 GB of temporaries, a 46 GB peak for one sample; on one ordinary real sample
  it is 0.6 GB of 1.0 GB. minimap2's `.mmi` for a 154 MB assembly is 479 MB. A larger `-m` gives
  the sort a larger buffer, up to 2 GB per thread, and so fewer, larger temporaries. The learned binners cannot read a
  depth table, so a run with SemiBin2, VAMB, COMEBin or CONCOCT needs the BAMs and this is its peak
  disk. Deleting them clears the `align_reads` checkpoint, so a later `--resume` that adds a binner
  realigns.
- `--cleanup` - delete the rest of `work_files/` as well, once every bin set is written: the
  assembly copy and its aligner index, CONCOCT's 10 kb fragments and their coverage table,
  MaxBin2's per-sample abundance files, and SemiBin2's, VAMB's and COMEBin's own output trees
  (COMEBin's holds the augmented assemblies and alignments its training needs). The depth table file
  is kept, but a later `--resume` that adds metaBAT2 or MaxBin2 reuses it only after a run with
  `--keep-bams`. Without it the BAMs are already deleted and the alignment and depth checkpoints
  cleared, so the resume realigns every sample and rebuilds the table. With `--keep-bams` the
  alignments stay and the rest still goes, and the run says so. BAMs supplied with `--bams` are
  symlinks and are never deleted. Off by default; see
  [Intermediate files](usage.md#intermediate-files).

Depth table: `metawrap2.depth` implements `jgi_summarize_bam_contig_depths`'s algorithm (identity
filter, 75 bp trimmed off each contig end, intra-contig variance) over `samtools depth`, and agrees
with jgi to Pearson 0.9992 on means and 0.995 on variances across 210,632 CAMI2 GI contigs. MaxBin2
results from multi-sample runs before this table was used (including the `metabat2_maxbin2` and
`metabat2_maxbin2_concoct` benchmark arms) were binned on invalid values; on `cami2_gi` the fix raised
precision 0.6485 → 0.8016, ARI 0.7079 → 0.8747 and F1 0.4228 → 0.4598. See
[Benchmarks](benchmarks.md#where-the-data-is).

Contigs with no A, C, G, T or U are dropped (VAMB refuses them; CAMI2's gold GI assembly has 20,
28.9 Mbp).

None of the learned binners can be smoke-tested end to end on the `tiny` fixture: SemiBin2 finds no
4000 bp contig, VAMB's 160 bins are all under 200 kb, and COMEBin trains (about four minutes on 8 CPU
threads) then fails with *HMMsearch completed but found zero marker hits*.

A binner that finds no bins leaves an empty `<binner>_bins` and the other binners continue; this includes MaxBin2 stopping on too few marker genes. `--device` takes `cpu`, `cuda`, `cuda:N` or `auto` (`gpu` means `cuda`). With `--binsplit`, SemiBin2 and VAMB bins are also written per sample to `<binner>_bins_split/<sample>/`.

A stage records the options its output depends on. On `--resume`, a stage whose options changed runs again, along with every stage after it; stages recorded by 2.1.11 or earlier have no options on record and are reused.

### group_samples

Chooses which samples of a cohort are co-assembled together, under a memory ceiling. One assembly
per sample loses every organism too shallow in its own sample; one assembly of everything recovers
the most and needs the most memory. This picks the middle:

```
metawrap2 install-env group_samples
metawrap2 group_samples -o study/SAMPLE_GROUPS -t 24 -m 32 CLEAN_READS/*_1.fastq CLEAN_READS/*_2.fastq
```

Outputs: `groups.tsv` (`sample<TAB>group`, the table every consumer reads), `grouping_stats.tsv`
(one row per group: its samples, Gbp, distinct k-mers, assemblable and rescued k-mers, its
contribution to the union, and whether it fits the memory ceiling) and `grouping.json` (the
objective, the grouper, every parameter and the group count chosen). The sketches and the pairwise
table stay in `work_files/` for reuse.

The objective is the union of assemblable k-mers: distinct k-mers that some group pools to at least
`t_pool` (10x), counted once across the cohort. It is computed from abundance-tracking FracMinHash
sketches of the reads, so a hash's abundance approximates the coverage of the organism it came from
and a group's pooled coverage is a column sum. No reference database and no assembly is involved:
the step is one sketching pass plus a search of seconds to a minute.

Measured on 50 gut metagenomes (MEGAHIT, metaBAT2, CheckM2 + GUNC joined per bin, one
dereplication pass per arm at 95% ANI), against the measured peak resident memory of the largest
group's assembly:

| grouping | groups | peak RSS | clean HQ MAGs | clean NC MAGs |
|---|---:|---:|---:|---:|
| the default | 5 | 22.8 GB | 89 | 39 |
| `--grouper anneal -k 5` | 5 | 19.3 GB | 89 | 45 |
| the default | 2 | 32.5 GB | 86 | 28 |
| the default | 10 | 24.5 GB | 85 | 37 |
| MAGNETO, its best arm | 2 | 28.1 GB | 82 | 30 |
| `--grouper linkage -k 2` | 2 | 29.8 GB | 82 | 33 |
| the default | 18 | 24.3 GB | 81 | 36 |
| MAGNETO at the same k | 5 | 17.5 GB | 73 | 34 |
| `--grouper linkage -k 10` | 10 | 8.5 GB | 67 | 36 |
| MAGNETO at the same k | 10 | 8.5 GB | 57 | 27 |
| random partition, 3 seeds | 5 | 8.8-9.6 GB | 50, 52, 50 | 20-27 |
| one assembly per sample | 50 | | 22 | 13 |

Assembly CPU-hours are flat across every arm (38 to 57, plus 11 to 15 for binning and scoring),
because the total input is fixed however it is partitioned. Grouping spends memory, not CPU.

The four default arms of this table were re-measured for 2.1.9. They had been assembled from reads
restored before quality control, which inflated them: the five-group arm read 113 clean
high-quality MAGs at 27.2 GB and reads 89 at 22.8 GB on the controlled reads. Every arm in the table
is now on the same reads, which is what makes the rows comparable at all.

Every method decision above was made on this one cohort, whose 50 runs come from only 18 donors, so
grouping by similarity partly means grouping by donor. Three further cohorts have since reported,
including two with a gold standard and one real cohort with no replicate structure, and they are
what the comparisons now rest on: at a matched memory budget this grouping leads every competing arm
of that table by 5 to 103 genomes or ties it, several apparent margins turn out to be one partition
scored twice, and a margin of 4 genomes or fewer is run-to-run noise. One band runs the other way
and is worth knowing before you plan a run: below about 25 GB on the water cohort every arm of ours
is capped on group size rather than grouped freely, and there a coarser grouping buys more MAGs than
a size cap does. Those tables, the matched-k results, the
effect of dereplication on the ranking and the rest of the caveats are in
[Benchmarks](benchmarks.md#choosing-which-samples-to-co-assemble).

- `--grouper anneal` (default) - maximises the objective by simulated annealing and by plain hill
  climbing from the same seed, keeping whichever scores higher. Annealing beat hill climbing from
  all six gut seeds, and lost on a designed 20-sample cohort, where it recovered 135 of the planted
  genomes against hill climbing's 175 from the same seed. Both are cheap, so both run.
- `--grouper linkage -k N` - Ward linkage on the sketch distance, cut at N. Deterministic and
  seconds instead of minutes: the choice when reproducibility matters more than the last few
  genomes. It needs `-k`, since a linkage cut is defined by its group count.
- `--grouper budget` - divides the cohort top-down, starting from everything in one group and
  splitting only what breaches the ceiling, so the group count follows from the memory you have.
- `--grouper none --groups-from table.tsv` - uses a partition you wrote. Under `run`/`cohort` a
  `group = ` key per `[[samples]]` does the same thing and skips this module.
- `--max-group-kmers N` - the memory ceiling, as the distinct k-mers the largest group's assembly
  may hold. This is the primary control, because peak assembler memory tracks distinct k-mers:
  over 25 measured co-assemblies peak RSS correlated with input reads at r = 0.985 and with sample
  count at only 0.924. Unset, it is derived from `-m` at 32.6 M k-mers per GB, the lower of two
  measured points (693.9 M k-mers at 17.53 GB, 970 M at 29.8 GB), so a derived ceiling errs
  towards fitting.
- `-k/--groups N` - a convenience over the ceiling: it fixes the group count and caps each group at
  `ceil(n/k)` samples, which keeps a result comparable with a balanced partition at the same k.
  `budget` and `none` ignore it and say so.
- `--t-pool` - the depth at which a group's pooled reads can assemble an organism (10). This is the
  depth the objective counts to.
- `--t-low` - the depth below which one sample cannot assemble an organism alone (5). It is read
  only for the reported `rescued_kmers` column and is not used by the objective, which counts what
  a group pools to `t_pool` whoever could already assemble it. Both depths are chosen from a prior
  (Bin Chicken's `--min-sequence-coverage` floor, and the depth below which a single sample yields
  no usable contigs), not from the objective: in a sweep of 108 configurations the objective's
  advantage over a random partition could not select its own thresholds, because the settings with
  the highest ratios had an absolute rescue of a few thousand hashes.
- `--ksize`, `--seed` - the k-mer size to sketch and compare at (21; 31 also works and needs a
  re-sketch) and the annealer's seed, so the same cohort gives the same partition.

An objective that adds up rescued content per group is not offered. It is monotone in group size,
so at k=2 it produced one group holding 1,124 M distinct k-mers against the full co-assembly's
1,148 M, and where its groups stayed small, at k=10, it recovered 42 dereplicated clean
high-quality MAGs against a random partition's 37 and Ward's 67.

Three limitations, each of which the module or the driver reports when it applies:

- Under `run`/`cohort` on a first pass the raw reads are sketched, not the QC'd ones, because the
  groups decide the assembly steps' arguments and the planner builds them before `read_qc` runs:
  *read_qc has not run in this directory yet, so the raw reads are sketched. The measured arms
  sketched QC'd reads: to do the same, run `--steps read_qc` first and then the full command with
  --resume, which sketches CLEAN_READS.*
- `--executor slurm` does not submit the grouping step: *--executor slurm does not submit the
  grouping step. Either run `metawrap2 group_samples -o <dir> <reads>` as its own job first, or
  give each `[[samples]]` entry a `group = ` key. Assembling one sample at a time for now.*
- A cohort whose samples are not all of one layout is not grouped: *this cohort mixes paired,
  single-end and/or interleaved samples, and group_samples sketches them all in one call, so it
  cannot run. Assembling one sample at a time. Give each `[[samples]]` entry a `group = ` key to
  group them yourself.*

**A resume chooses the groups again when the settings that decide them change.** The partition
depends on the grouper, the group count, the k-mer ceiling, the pooling threshold, the seed and any
table given with `--groups-from`, so the step records those and compares them on `--resume`. Change
one and the groups are chosen again, and the run says so; leave them alone and the partition stands.
The sketches and the pairwise table are reused either way, which is the expensive half.

The ceiling counts even when it is not typed. With no `-m` it comes from the machine's own memory,
so a cohort resumed on a different machine re-chooses its groups, because the ceiling really did
change. On one machine it is stable, the budget being derived from total memory rather than free
memory. Under `run` and `cohort` with `-j N` the ceiling is one assembly's share of the budget
(`-m` divided by N), because the assemblies then run N at a time on that share each; a resume with
another `-j` therefore chooses the groups again.

A resume handed a different cohort of the same size is refused by name rather than written out under
the first cohort's sample names.

Environment: `metawrap2-sketch` (sourmash plus the branchwater plugin, whose `manysketch` and
`pairwise` are multithreaded where core sourmash is not).

### coverage

One cross-sample depth table for a cohort, in N alignments instead of N² (20 instead of 400 for
twenty samples). The per-sample assemblies are concatenated into one catalogue, each sample's reads
are mapped to it once, and the table is split into one slice per assembly, each keeping every sample
column:

```
metawrap2 coverage -a s0=s0/final_assembly.fasta -a s1=s1/final_assembly.fasta \
    -o cohort_coverage/ s0_1.fastq s0_2.fastq s1_1.fastq s1_2.fastq
metawrap2 binning -a s0/final_assembly.fasta --depth cohort_coverage/depth/s0.txt \
    -o s0/binning --metabat2 --maxbin2
```

Outputs: `<out>/depth/<label>.txt` per assembly, with the original contig names.

Reads are positional here, as in `binning`, and `-1`/`-2` are accepted as well, repeatable for
several samples and mixable with positional files: `-1 s0_1.fastq -2 s0_2.fastq -1 s1_1.fastq -2
s1_2.fastq` is the same cohort as the positional form above. An unpaired `-1` is an error, and a
positional read file beginning with a dash is reported as a flag this module does not have rather
than as an unreadable file.

`-m` bounds the sort buffer the aligner streams into. `samtools sort` keeps 768 MB per thread of
its own accord, which eight sort threads turn into about 6 GB whatever the run was given, so
without `-m` that is what the stage uses; with it the sort gets a quarter of the budget and never
less than 256 MB per thread. `--coverage fairy` holds no per-base data and ignores it.

- `-a label=path` - label each assembly (otherwise `sample_N/final_assembly.fasta` would label every
  sample `final_assembly`). Duplicate labels, and labels that match no contig, are errors.
- `--separator` - character used to prefix contigs with their label (`s0~k141_1`); default `~`,
  which SPAdes, MEGAHIT and Flye never emit. Names already containing it are refused.
- `--keep-bams`, `--keep-catalogue` - keep the alignments and catalogue (deleted by default). Kept
  BAMs are indexed. With one assembly their headers use plain contig names; with several they keep
  the catalogue names, and the run prints the `samtools` command to extract one assembly.
- `--split-bams` - also write `<out>/bams/<label>/<sample>.bam`, one indexed BAM per assembly per
  sample with that assembly's contig names, for `binning --bams`. `cohort` turns this on when a
  binner reads BAMs (the default pair does, through SemiBin2). The split costs about one pass over
  the catalogue BAMs. Other assemblies' `@SQ` lines stay, prefixed and empty. The catalogue is the
  size of all assemblies combined, and minimap2's index of it is larger.
- `--coverage fairy` - estimate depth from k-mer sketches instead of alignment, in minutes instead of
  hours. Same table format (`contigName contigLen totalAvgDepth <sample> <sample>-var ...`); the
  `-var` columns come from containment. Default `-m 95` resolves nothing below about 95% ANI.
  Sketches (`sketches/<sample>.paired.bcsp`) are kept for reuse against another catalogue;
  interleaved input is sketched as single-end. On one CAMI2 GI sample through metaBAT2, fairy scored
  AMBER F1 0.212 against minimap2's 0.452 for 0.012 CPU-hours against 1.368. Cohort comparison:
  [Benchmarks](benchmarks.md#where-the-data-is).

  ```
  metawrap2 install-env bins
  metawrap2 coverage --coverage fairy -a s0=s0/final_assembly.fasta -a s1=s1/final_assembly.fasta \
      -o cohort_coverage/ s0_1.fastq s0_2.fastq s1_1.fastq s1_2.fastq
  ```

**What this step costs.** Each BAM goes through `samtools view -u -e <identity>` and
`samtools depth`, which writes one row per covered position, so the row count grows with the
catalogue's length, its coverage and the number of samples. `mw2depth`, a small Rust program that
`install-env` compiles into `metawrap2-norm`, folds the rows into two sums per contig. Where it is
not built, pandas reads the rows instead: the table is identical and the stage is about eleven
times slower, 60.1 s against 5.3 s on 18 BAMs
([Benchmarks](benchmarks.md#engineering-measurements)). The log says which path the run takes,
`mw2depth (<path>)` or `pandas (mw2depth is not built)`.

On the pandas path the `samtools` processes spend most of the run blocked writing to their stdout
pipe (kernel wait state `anon_pipe_write`), because the reader is the bottleneck. That is the
normal steady state of this step and not a stall. `ps` shows a low %CPU for such a job because the
column is an average over the process's lifetime.

If that cost does not fit the time available, `--coverage fairy` replaces the alignment and the
per-base pass with sketches, in minutes rather than hours, at the accuracy shown above.

Environment: binning's, `metawrap2-bins` (`metawrap2 install-env coverage` builds or finds it),
which also holds fairy.

### bin_refinement

Consolidates multiple bin sets into one refined set, written to `metawrap_<c>_<x>_bins` (named for
the `-c`/`-x` thresholds).

```bash
metawrap2 bin_refinement -o BIN_REFINEMENT -t 32 -c 70 -x 10 \
    -b INITIAL_BINNING/metabat2_bins,INITIAL_BINNING/semibin2_bins,INITIAL_BINNING/comebin_bins
```

- `-b/--bin-sets DIR1,DIR2,...` - the bin sets, as folders of bins from the same assembly:
  comma-separated, or `-b` repeated once per folder. The order names them `binsA`, `binsB` and so
  on. Both built-in consolidators and `dastool` take any number of sets, `--mw1-refinement` 2 to 6. A
  single set is not consolidated, and `-c`/`-x` are applied to it. A folder whose name contains a
  comma can be given with `-b` on its own.
- `-c`/`-x` - minimum completeness and maximum contamination (default 70 and 10). What they do
  depends on the consolidator, and they always name the output directory (`metawrap_<c>_<x>_bins`).
  Under the default, `refiner`, `-c` is not applied at all, so the delivered set holds bins below
  it; filter the stats table, or run `--consolidator strict-refiner`, if you need every delivered bin
  to meet `-c`. `-x` is honoured, as a ceiling on the chosen set, at the stricter of `-x` and the
  method's own 50%. `metawrap2 run` passes only the bins meeting both on to the steps after
  refinement ([Usage](usage.md#what-the-pipeline-passes-on)).
  Under `strict-refiner` they are the target it selects for, not a filter applied to its output: a run at
  `-c 90 -x 5` chooses different versions of the bins from a run at 70/10. For near-complete
  genomes, run with `-c 90 -x 5` instead of filtering a 70/10 run. This gave more clean VHQ MAGs
  (≥90%, ≤5%, passes GUNC) than the 70/10 run on all six benchmark datasets: 153 against 143 on a
  Hadza gut sample, 63 against 61 on a faecal-transplant series and 247 against 242 on CAMI2 oral
  ([Benchmarks](benchmarks.md#consolidators-given-identical-bin-sets)). With `--consolidator dastool`, DAS Tool does not
  receive them; they filter the consolidated set after it is re-scored.
- `--consolidator` - how the sets are combined:
    - `refiner` (default) builds the same candidate pool as `strict-refiner` and selects from it
      without a completeness gate, ranking on CheckM2 completeness minus a weighted CheckM2
      contamination term and admitting a candidate only while most of its sequence is still novel
      against the bins already kept. It emits more bins than `strict-refiner`, including bins below
      `-c`, and recovers more distinct genomes against the CAMI gold standards. The measurement,
      the three caveats that travel with it and its three flags are described above, and
      the tables are in [Benchmarks](benchmarks.md#consolidators-given-identical-bin-sets). `coverage`, `default` and
      `--coverage-consolidator` are older spellings of it, still accepted. Needs no `-a` and no
      extra env.
    - `strict-refiner` (the default in 2.1.6) adds unions and differences of overlapping input bins to the
      Binning_refiner intersections. Two input bins are linked when they share contigs; for each
      group of bins all linked to each other (a clique) it builds their union and the difference of
      each bin and the others. Every candidate is scored with CheckM2, and candidates are picked from
      the highest score (completeness − W × contamination) down with no contig in two bins. A union
      or difference is kept only if it outscores the greedy packing of the original bins and
      intersections it would block. Unions can hold more of a genome than any one input bin. Needs
      no `-a` and no extra env. Candidates are scored as the bin sets `bins_candidates_intersection`,
      `bins_candidates_union` and `bins_candidates_difference`; the candidate pool is in
      `work_files/consolidation_pool.json`, and which candidate became each final bin in
      `work_files/consolidated_bins.tsv`. On the consolidator benchmark it recovered 267 clean HQ
      MAGs against 230 for MetaWrap1 and 260 for Binette on the Hadza sample, and 115 against
      99 and 104 on the faecal-transplant series. On CAMI2 it used 26.7-51.7 CPU-hours, less than
      MetaWrap1 (48.6-72.9) and 12-17x Binette (2.2-3.1), which scores candidates in process
      ([Benchmarks](benchmarks.md#consolidators-given-identical-bin-sets)).
    - `dastool` scores input bins once on single-copy genes and aggregates in one pass. Needs
      `-a/--assembly` and its own env (`metawrap2 install-env binqc`; no database).
      `--dastool-score` is its quality floor (default 0.5); `work_files/dastool_bin_names.tsv` maps
      renumbered bins to DAS_Tool's names, which show the input set.

  All of them share the plots, layout and GUNC; the post-consolidation cut follows the method. The
  `consolidator` comparison (`metawrap2 benchmark run cami2_gi consolidator`) prefers DAS_Tool,
  which is 7× cheaper, on a tie between `strict-refiner` and MetaWrap1's method; it now carries a
  `refiner` arm as well, which has not been run. See [Benchmarks](benchmarks.md#consolidators-given-identical-bin-sets).
- `--mw1-refinement` - MetaWrap1's method, the default up to 2.1.5. Binning_refiner hybridises
  every combination of the input sets, CheckM2 scores each of the 2^n-1 hybrid sets, and the sets
  are consolidated two at a time: for each bin, the best-scoring version among the bins sharing at
  least 80% of its length is kept. Every output bin is an input bin or an intersection of input
  bins. With `--checkm1` it returns the same bins as MetaWrap1's `bin_refinement`.
  `--skip-checkm`, `--skip-refinement`, `--skip-consolidation` and the `--refine-combinations`,
  `--keep-ambiguous` and `--remove-ambiguous` options belong to this method; given without
  `--consolidator`, they run it.
- `--contamination-weight W` - the weight in `--consolidator strict-refiner`'s selection score
  completeness − W × contamination (default 5). Higher values favour cleaner, less complete bins.
  It belongs to that method and is refused with every other, including the refiner, each of which
  ranks on its own terms.
- `-a final_assembly.fasta` - the assembly the bins came from. Needed by `--consolidator dastool`,
  used for `recovery.tsv`, and for a long-read assembly, it gives the complete circular columns
  below.
- `--skip-gunc` - GUNC scores the final bins for chimerism and adds `gunc_css`/`gunc_pass` to their
  `.stats.tsv`; bins are annotated, never dropped. Skipping avoids its 6.7 GB database and 3.20
  CPU-hours on a 60-bin set (~32% on top of refinement). On the `metabat2_concoct` arm, 4 of 60 final
  bins were chimeric by GUNC but passed CheckM at `-c 70 -x 10`.
- `--score-everything` - bins outside 200 kb to 20 Mb are recorded as 0%
  complete / 100% contaminated without running CheckM (the 10,738 of 18,490 scored bins passing
  70/10 range from 0.99 to 6.66 Mb). This flag scores them anyway. Bins identical to one already scored (390 of
  1,230 in a three-binner run) reuse the cached score in `work_files`, also across `--resume`.
- `--no-score-cache` - score every bin again instead of reusing scores from earlier runs (see
  [Score cache](usage.md#score-cache)).
- `--checkm-jobs N` - how many bin sets are scored at once (default 0: as many as
  memory allows, at 24 GB per CheckM2 call or, with `--checkm1`, 16 GB per CheckM1 call on the
  reduced tree and 40 GB with `--full-tree`, and at most one per thread).
  Threads and memory are split evenly between the calls. pplacer's memory is per process, ~34 GB for
  the full tree, and it gains little past 8 threads, so sets run in parallel instead of giving one
  call more threads; pplacer is capped at 8 threads. Each bin is assigned to one set before scoring
  starts, so a shared bin is scored with the same group of bins as in a one-at-a-time run. With
  CheckM1 the scores are identical; with CheckM2 one can differ by a few hundredths of a point,
  because DIAMOND's hits for a protein depend on the rest of the query file. `--checkm-jobs 1`
  scores the sets one at a time. Timings are in [benchmarks](benchmarks.md#consolidators-given-identical-bin-sets).
- `--checkm1` - score with CheckM1 instead of CheckM2, the default. CheckM2 needs less memory than
  CheckM1 on its full genome tree (pplacer holds about 34 GB per call), is faster, and is what all
  MetaWrap2 benchmarks used. CheckM1 needs `metawrap2 install-db checkm`, which is checked at the
  start. It runs on CheckM1's reduced tree (`--reduced_tree`); `--full-tree` uses the full genome
  tree, which can choose a different marker set. `--checkm2` is accepted and changes nothing, and
  `--quick` (the reduced tree before it became the default) prints a note. A `--resume` must use the
  scorer and tree the run started with.
- `--checkm2-ttable {4,11}` - run CheckM2 under one translation table. By default CheckM2 calls genes
  under both and keeps the one with the higher coding density. Table 4 won for 8 of 6,778 bins in 45
  CheckM2 reports, so `--checkm2-ttable 11` halves gene calling and mis-calls the rare genome that
  uses table 4.

Complete circular bins. When `-a` names a long-read assembly with `contig_circularity.tsv` beside
it, two columns are added to the final set's `.stats.tsv`:

- `circular` - the bin is one contig, and the assembler called that contig circular.
- `complete_circular` - `circular`, completeness ≥90% and contamination ≤5% (the near-complete
  thresholds), and `gunc_pass=yes` where GUNC ran. A GUNC fail gives `no`, and a `pending` GUNC
  cell leaves the cell blank. With `--skip-gunc` only the first three conditions apply.

The existing tiers are unchanged: a complete circular bin is also counted as near-complete, and
`quality_tier` in the `report` MAG table reads `near_complete` for it, with `complete_circular` in
the next column. Bins from a short-read assembly never get these columns. The circularity call is
the assembler's: a contig closed through a collapsed repeat is also called circular, and
completeness is a marker-gene estimate. How often a complete circular bin is a closed genome has not
been measured.

Every input set is first filtered to bins between 50 kb and 20 Mb, and the count and share removed at
each end are reported. This filter accounts for much of the recall lost in refinement. On `cami2_gi`
the upper limit removed 7 of CONCOCT's 99 bins holding 41% of its sequence, and 3 of metaBAT2's 78
holding 39%.

### reassemble_bins

Reassembles bins to improve N50/completion and reduce contamination. Three candidates per bin are
scored with CheckM2 (strict reassembly, permissive reassembly, original bin), and the summary reports
how many bins kept their original. `reassemble_bins` has no `--checkm1`. On one real 26-bin set, 4 bins (15%) scored better before
reassembly. Before 2.1.3 the original was never scored, so a reassembly was always returned.

- `--max-coverage` (default 50, `0` to disable) - subsamples each bin's recruited reads to this
  depth, relative to the bin's assembled length, before SPAdes. SPAdes time grows with read count,
  and 50x is above the depth at which prokaryotic short-read assembly stops improving. Bins below the
  target are left as is. Reads are dropped in pairs with a fixed seed.
- `--cleanup` - delete `work_files/` and `original_bins/` once the chosen bins and their stats are
  written. That is the largest part of the run: one recruited read set per bin per cut-off, one
  SPAdes directory per bin, the concatenated bins with their bwa index, and the three candidates
  per bin with their CheckM2 output. `reassembled_bins/`, both `.stats.tsv` tables and the plots
  are kept, and the folder given with `-b` is untouched. Off by default; see
  [Intermediate files](usage.md#intermediate-files).

### dereplicate

Collapses several samples' bins into one non-redundant genome catalogue.

```
metawrap2 dereplicate -b sampleA/metawrap_70_10_bins -b sampleB/... -o catalogue/
```

Outputs: `dereplicated_genomes/` (one representative per cluster, symlinked; `--copy` to copy) and
`clusters.tsv` (one row per input bin with its cluster, source folder, representative, quality
score, size, `ani_to_representative`, empty for members added by chaining, and the bin's `path`,
which `pangenome` reads so the order of its `-b` folders does not matter). A rerun into the same
`-o` replaces the genomes in `dereplicated_genomes/`.

- `--ani` (default 95) - the species threshold large MAG catalogues use; `--ani 99` separates
  strains.
- `--min-aligned-fraction` (default 10%) - share of a genome a pair must align. Raising it gives
  smaller clusters and a larger catalogue.

Identity comes from skani (`triangle -E`). Clustering is single linkage, so A-B and B-C at 96% merge
all three even when A and C are not. The representative is the member with the best completeness
minus five times contamination from the `<bins>.stats.tsv` beside each folder, size breaking ties;
scored genomes beat unscored ones. Without a CheckM table the module warns and picks by size, which
can choose a chimera; run `bin_refinement` or `binning --run-checkm` first. Install with
`metawrap2 install-env dereplicate`.

### quant_bins

Bin abundance across samples. All quantifiers write `bin_abundance_table.tsv` and a heatmap, but the
values differ in meaning, so do not compare tables from two quantifiers. Every column of that table
is a sample. `--quantifier depth` writes the per-bin length, contig count and per-contig median to
`bin_depth_details.tsv` beside it, because a consumer that reads the abundance table by column
position cannot tell a per-bin property from a sample.

| `--quantifier` | value | a zero means |
|---|---|---|
| `sylph` (default) | k-mer sequence abundance, % | not detected above `--min-ani` |
| `salmon` | length-weighted median of contig TPM, normalised within each sample over all contigs | |
| `coverm` | relative abundance, % of sample (row sums to at most 100) | mapped, but under `--min-covered-fraction` covered |
| `depth` | length-weighted mean depth per bin from `--depth TABLE` | |

On 76 CAMI2 GI gold-assembly bins across three samples: sylph ranked bins best (Spearman 0.868 vs
salmon 0.827, CoverM 0.803) for 0.126 CPU-hours (salmon 1.08, CoverM 2.37) and 1.3 GB peak memory
(CoverM 11.6 GB); salmon fit magnitude better (Pearson 0.959 vs 0.811). `depth` aligns nothing, costs
0.013 CPU-hours, and was second on magnitude (Pearson 0.953, L1 similarity 0.799) and last on ordering
(Spearman 0.780); use it when magnitudes matter and binning's table exists. See
[Benchmarks](benchmarks.md#defaults-chosen-from-measurement); re-measure with
`metawrap2 benchmark run cami2_gi quantifier`.

- `--min-ani` (sylph only, default 99) - at sylph's default of 95, more than half the abundance in
  one sample went to four bins absent from it; at 99.9 present bins start to be discarded. Lowering
  it towards 95 is reasonable for bins from fragmented real assemblies. Below 95 MetaWrap2 warns.

sylph and salmon are in the module's env; CoverM needs `metawrap2 install-env bins`. Gzipped bins
are accepted and non-FASTA files ignored, so `-b` can point at `bin_refinement` output.

### blobology

GC-vs-abundance blobplots of contigs and bins.

- `--aligner` - binning's three choices, default minimap2. bowtie2 is no longer used (7.44
  CPU-hours, as costly as bwa, and less close to bwa than minimap2).

The alignment is streamed unsorted with no SAM on disk; BAMs and the index are removed at the end.

### classify_bins

Conservative taxonomy assignment for bins.

- Default: MEGABLAST against NCBI `nt` and taxator-tk. Deprecated (taxator-tk has had no release
  since 2015), but kept as default until compared with GTDB-Tk with both databases installed.
- `--gtdbtk` - maintained, gives GTDB taxonomy.

Both are expensive: `nt` is hundreds of GB, GTDB ~110 GB, and `classify_wf` needs a lot of RAM.

### annotate_bins

Deprecated. Use `annotate`.

## Function

Added in 2.1.2; the
[2.1.2 release notes](https://github.com/ursky/MetaWrap2/blob/main/releases/2.1.2.md) give the
measurements behind each one.

### annotate

Calls genes once over a bin folder (`-b`) or an assembly (`-a`) and annotates them. Replaces
`annotate_bins`.

Genes are called with Pyrodigal. Each bin trains its own model (`--meta` forces metagenomic mode); an
assembly uses the metagenomic models. Every gene has `partial` and `distance_to_contig_end` (on CAMI2
bins, 8% of genes are partial in a 92-contig bin against 50-54% in bins of ~900 contigs).

- `--kofam` - KEGG orthologs with PyHMMER at KOfam's per-profile thresholds (17,890 on full-sequence
  score, 8,697 on best domain); the 1,866 profiles with no threshold are dropped by default.
- `--pfam` - Pfam domains at each family's gathering threshold. On one CAMI2 bin KEGG placed 1,620 of
  3,891 genes (41.6%) and Pfam 3,185 (81.9%), 1,578 with no KEGG ortholog; the run prints this
  increment. Output is per domain; `pfam_architectures.tsv` gives each gene's ordered domains
  (`SusD-like_3 + SusD_RagB` was most common, 41 genes). Overlapping hits from families of one Pfam
  clan are all kept, so one region can be listed under two families; pfam_scan.pl and InterProScan
  keep only the best of them. Rows carry the versioned accession and the
  bare family, which joins across releases. See the
  [2.1.2 release notes](https://github.com/ursky/MetaWrap2/blob/main/releases/2.1.2.md#86-pfam-protein-domains).
- `--eggnog` - eggNOG-mapper: GO terms, EC numbers and COG categories, transferred from the
  orthologous group; `max_annot_lvl` gives the group's taxonomic level. On five bins (14,171 genes)
  it placed 94.9% in a group and gave 12,634 genes 41,075 terms. Of KO calls, 5,077 genes were called
  by both eggNOG and KOfam (4,841 the same KO), 2,295 by eggNOG only, 750 by KOfam only; both tables
  are written. Needs `metawrap2 install-db eggnog` (48 GB) and its own env (eggNOG-mapper does not
  run on Python 3.12 or later).
- `--cazy` - CAZyme families with dbCAN. Each row records how many of dbCAN's three methods agreed
  on one family (on two CAMI2 bins, 415 CAZyme genes, 274 with at least two, dbCAN's own threshold),
  and `confident` needs two. `dbcan_tools` keeps dbCAN's `#ofTools`, the number of methods with any
  call, which counts two methods that name different families. The per-class summary lists CBM apart
  from the catalytic classes. Needs `metawrap2 install-db dbcan` (7.4 GB,
  a pinned release).

InterProScan is not wrapped (about 50 GB of data and a four-year-old bioconda build); Pfam-A (399 MB)
is searched with PyHMMER instead.

### pathways

KEGG module completeness per genome, plus the functional hierarchy and Krona plots.

Each row has two completeness scores, `pathwise` (best alternative route) and `stepwise` (fraction
of top-level steps), and seven reliability flags (number of top-level steps, signature module,
reaction with no KO, and others).

- `--brite-db` (or config key `KEGG_BRITE`) - the KEGG BRITE ko00001 hierarchy from
  `install-db kegg`. Without it, module completeness is written and the hierarchy and Krona plots
  are skipped.
- `--skip-krona` - omit the Krona plots (`ktImportText`, installed for kraken2).

The hierarchy is gene -> chemical process -> pathway, per genome (genes weighted equally) and per
sample (genes weighted by abundance). The per-sample weight:

| flag | weights each gene by | covers | cost |
|---|---|---|---|
| `-a/--abundance` | its genome's abundance | the binned community | free, from `quant_bins` |
| `-C/--contig-depth` | its contig's depth | the whole assembly | free, from `binning`/`coverage` |
| `-G/--gene-abundance` | its own abundance | the whole assembly | one extra mapping pass |

Use `-a` when MAGs are the focus and `-C` without bins (the depth table covers the ~90% of contigs
never binned). `-G` comes from `catalogue --quantify`. A `weighting` column
names which produced each row. On the dev cohort the gene-weighted profile put 33% of the signal in
"Not Included in Pathway or Brite" against ~14% MAG-weighted. See the
[2.1.2 release notes](https://github.com/ursky/MetaWrap2/blob/main/releases/2.1.2.md#1-functional-annotation-and-pathways).

To weight by gene abundance over a catalogue, annotate the catalogue itself with
`metawrap2 annotate -a catalogue.ffn --kofam`. Annotation calls genes again on each catalogue gene
and names them `<gene>_1`, `<gene>_2`, and `pathways -G` counts those KOs toward the catalogue gene.
A KO table from annotating the bins does not match, because catalogue genes carry their source
prefix. If no sample matches, the run fails; samples that do not match are named in a warning. The
same applies to `-a` and `-C`.

`-a` takes `--abundance-kind`, `--genome-lengths` and `--bins` as in `quantify_function`; a sylph table is divided by genome length before weighting.

### report

One PDF for a finished run, and one row per genome. Reads the module output directories it is given
and computes nothing new: summary, read QC, assembly statistics, the per-genome table and its
quality tiers, abundance, `pathways` Krona plots, and row counts for resistance, viruses and strains.

- `--mag-table` - the per-genome table written beside the PDF, joining `.stats.tsv`, GUNC,
  `classify_bins` taxonomy and `quant_bins` abundance on the bin name across the spellings
  `bin_001`, `bin_001.fasta` and `bin.1`.

A blank cell means not measured, not zero. The last page before the appendix lists every module
whose output was absent and what was looked for (included even when empty). Genomes named in only one
input are listed with a count. The PDF uses matplotlib's `PdfPages`, so it needs no HTML toolchain or
network access.

With several bin sets, a taxonomy or abundance row joins a bin only when its key is qualified by the bin set (`sample__bin_001`), its module's `run_config.json` names that bin set's folder, or no other bin set uses the name; other cells are blank and the footer names them. A study that ran `reassemble_bins` is reported from `reassembled_bins.stats.tsv`. Otherwise a `metawrap2 run` study is reported from `passing_<c>_<x>_bins`, the bins meeting `-c`/`-x` that the later steps read, and not from the refined set it was copied from. The abundance page names the unit of the quantifier its `run_config.json` records.

### quantify_function

Sample-level KO and pathway abundance from the per-genome tables (`-k` from `annotate`, `-a` from
`quant_bins`, `-m` from `pathways` for pathways), in two units, one file each
(`ko_abundance_<unit>.tsv`, `pathway_abundance_<unit>.tsv`):

- relative abundance (compositional, comparable within a sample);
- copies per genome equivalent: the mean copy number per cell of the annotated genomes in each
  sample, comparable across samples and independent of sequencing depth and of the table's scale. A
  single-copy KO in every annotated genome is 1.0.

There is no per-kilobase unit, because a KO groups genes of different lengths. The module reads no
gene-abundance table and writes none; per-gene abundance comes from `catalogue --quantify`.

`--abundance-kind` (default `auto`) is what `-a` holds. `auto` reads the quantifier from the
`run_config.json` quant_bins writes beside its table: sylph's `Sequence_abundance` is
`sequence_fraction`; CoverM, salmon and depth tables are `coverage`. `sequence_fraction` and
`read_count` are divided by genome length, taken from `--genome-lengths`, `--bins`, or the bin folder
quant_bins recorded. A table with no record needs an explicit kind. `--microbial-fraction` is
accepted and not used. The assignable fraction is written beside the abundances.

### catalogue

One non-redundant gene catalogue across samples, for the bin-free path. MMseqs2 `linclust` at 95%
identity over 90% of the member (`--identity`, `--coverage`).

- `--quantify sample=r1,r2 ...` - maps reads to the catalogue with salmon (`--no-clip`, so poly-A
  runs in genes are kept) and writes `gene_abundance.tsv` in the long format `pathways -G` and
  `diff_abundance` read. Per-sample mapping rate goes to `gene_abundance_mapping.tsv`, with a warning
  below 50% (on the dev catalogue, 100.0% for reads from its own genes, 0.68% for unrelated gut
  reads). Annotate the catalogue with `annotate -a catalogue.ffn --kofam` to get the KO table
  `pathways -G` reads.
- `--unit tpm` (default, comparable between genes) or `--unit reads`.

See the [2.1.2 release notes](https://github.com/ursky/MetaWrap2/blob/main/releases/2.1.2.md#2-bin-free-gene-catalogue).

### amr

Resistance and virulence genes, their genomic context, and an evidence level. AMRFinderPlus runs on
nucleotides before any length filter (one measurement puts MEGAHIT's ARG-bearing contigs at 284 bp on
average). Virulence genes go to a separate table.

Each row has its distance to the nearer contig end and an evidence level on Cao et al. 2026's
four-level scale. This module reaches L1 (detection) and L2 (detection with genomic context); none
of its output supports "confers resistance". Context is `context_unknown` when the contig is too
short to establish it or no mobile-element caller has run.

- `--mobile-elements DIR` - a `metawrap2 viruses` or geNomad output directory, needed for L2.
  Proviruses give coordinates; plasmid and viral calls give whole contigs (a gene on a plasmid
  contig is at distance 0). Whole-contig calls cannot show absence.
- `--mobility-window` (default 10000) - distance for "no mobile element nearby".
- `--skip-hamronize` - skip `amr_hamronized.tsv` (hAMRonization's 36-field schema, with tool and
  database versions) and `amr_normalised.tsv` (argNorm's ARO term and drugs; on the dev set 4 calls
  map to 12 drugs). Only AMRFinderPlus rows go through argNorm, which cannot map RGI.
- `--rgi` - adds RGI against CARD (`metawrap2 install-env rgi`, `install-db card`). Rows record the
  tool, RGI rows their ARO accession, and the run prints the overlap joined on ARO. On five CAMI2
  bins AMRFinderPlus made 4 calls and RGI 8, 2 in common (`cepA` and `CepA-29` match only by ARO).
  Of RGI's 8, 1 was `Perfect` and the rest `Strict` homologs at 27.8-46.1% identity; filter on the
  `Cut_Off` tier in the `method` column. RGI missed `ant(6)-Ia` and `sat4`, found at 100% by
  AMRFinderPlus.

On one CAMI2 assembly (17 provirus regions, 344 plasmid contigs, 239 viral contigs), of 18 resistance
calls 5 were on a plasmid contig (one class-1 integron cassette), 1 had no element within 10 kb, and
12 were undetermined. See the
[2.1.2 release notes](https://github.com/ursky/MetaWrap2/blob/main/releases/2.1.2.md#3-antimicrobial-resistance).

If AMRFinderPlus fails on every genome, the run fails and the stage is not marked done, so
`--resume` runs it again; if it fails on some genomes, a warning names them. With
`--skip-amrfinder --rgi` the same applies to RGI, and a failed `rgi load` is an error. When RGI runs
alongside AMRFinderPlus, its failures are warnings.

### appraise

The per-cell share of each sample's community that the bins represent, and the lineages with no
genome. (`bin_refinement` reports the binned fraction of the assembly, which differs widely.) On the
test study the 26 refined bins of ERR011347 represent 11.6% of its bacterial community, with 323
unrepresented lineages, led by *Phocaeicola*, *Bacteroides* and Lachnospiraceae.

Input requirements (SingleM gives wrong results without an error otherwise):

- forward reads only (a read and its mate count as two cells);
- reads not trimmed below 60 bp, SingleM's window (trimmed 34 bp reads gave 10 marker sequences from
  12 million reads). Read lengths are checked first.

The metapackage is installed with `metawrap2 install-db singlem` (2.2 GB download, 9.7 GB on disk),
never automatically. See the
[2.1.2 release notes](https://github.com/ursky/MetaWrap2/blob/main/releases/2.1.2.md#6-unbinned-fraction).

### diff_abundance

Features that differ between groups of samples, by ANCOM-BC (compositional by default). Refuses
fewer than three labelled samples.

## Strains

With three or more groups every group is tested against the reference group (the first label in alphabetical order); each row names its `term` and `contrast`, and the correction is applied within each term. `log_fold_change` is ANCOM-BC's natural-log fold change; `log2_fold_change` is the same in base 2. `--term` keeps one contrast.

### strains

Within-population variation, and whether two samples carry the same strain, with inStrain. Every
sample is mapped to the same genome set; `--bam` accepts existing alignments made that way.

Reports popANI between two samples per genome (same-strain threshold 99.999%, about one difference
per 100 kb) and nucleotide diversity within a sample. popANI is computed only over positions both
samples cover, so below 50% of the genome compared the verdict is `undetermined`; diversity is
filtered on `breadth_minCov`. On three gut metagenomes against 26 refined bins, 17 of 42 comparisons
reached popANI ≥ 99.999% but only 4 covered enough of the genome (the rest 0.1-46.8%).

- `--backend {instrain,tracs,both}` - TRACS estimates a transmission distance from a consensus SNP
  distance. Verdicts are reported side by side at each tool's threshold (popANI ≥ 99.999% / ≤ 10
  SNPs), never averaged. TRACS skips references under 25% covered. On two gut samples the tools
  agreed: inStrain called bin.1, bin.2 and bin.4 the same strain; TRACS called bin.1 (5 raw SNPs, 0
  filtered, 2.0 M sites) and bin.4 (2 → 0, 190 k sites) and skipped bin.2 for coverage. See the
  [2.1.2 release notes](https://github.com/ursky/MetaWrap2/blob/main/releases/2.1.2.md#82-strains).
  TRACS aligns reads itself, so `--backend tracs` and `both` need `--reads`, and `--bam` is
  refused. With `--backend tracs`, a TRACS failure fails the run.

## Comparative genomics

### pangenome

One PPanGGOLiN pangenome per species, from `dereplicate`'s clusters (`-c`), with gene families
partitioned into persistent, shell and cloud.

- Groups under 15 genomes are flagged `partitioning_reliable=no` (on a three-sample cohort, 46
  clusters gave 7 pangenomes and 32 singletons).
- Groups under 50% persistent are flagged, with a pointer to the cluster's ANI and members'
  contamination. Of seven real groups, six were 68-96% persistent and one 21%.
- `--msa` - write each group's core-gene alignment, for `phylogeny`.

See the [2.1.2 release notes](https://github.com/ursky/MetaWrap2/blob/main/releases/2.1.2.md#83-pangenomes).

### phylogeny

A tree from GTDB-Tk's 120-marker concatenation (species) or `pangenome --msa`'s core-gene alignment
(strains within a species). The output records which was used; universal markers cannot resolve
strains.

- Default: IQ-TREE with ModelFinder and ultrafast bootstrap (`--replicates`, default 1000).
- `--fast` - FastTree, for hundreds of genomes; `-lg` for protein, `-nt -gtr` for nucleotide,
  detected from the alignment.
- `--support-threshold` (default 95) - for UFBoot about as strict as 70 for a standard bootstrap.

Each tree is reported with the alignment's occupancy beside its support. Bootstrap support does not
detect missing markers, horizontal transfer or contamination. See the
[2.1.2 release notes](https://github.com/ursky/MetaWrap2/blob/main/releases/2.1.2.md#84-phylogenies).

## Viruses

FastTree's SH-like support (0 to 1) is multiplied by 100 before `--support-threshold`; the `support_measure` column names the measure. Trees from `pangenome --msa` are named `<cluster>__msa__core_genome_alignment`.

### viruses

Viral contigs (geNomad), their completeness, with host flanks trimmed off proviruses (CheckV), and
their populations. Quality tiers are CheckV's MIUViG determination; lower-bound completeness is
flagged (51 of 161 contigs on one real assembly).

- `-a` - run on the assembly. On one CAMI2 sample the bins held zero viral contigs and the assembly
  161. Use `-b` for proviruses in binned genomes. The plasmid calls feed `amr --mobile-elements`.
- `--crispr-hosts BIN_FOLDER` - host prediction from CCTyper spacers in the bins, exact match in both
  orientations, trusted arrays only (`--untrusted-arrays` for the rest). On five CAMI2 bins, 54
  spacers matched none of 161 viral contigs; contigs with no match can still have a host in the
  sample. See the [2.1.2 release notes](https://github.com/ursky/MetaWrap2/blob/main/releases/2.1.2.md#4-viruses).

If CheckV fails, the run fails and the CheckV stage is not marked done. Pass `--skip-checkv` to keep
the viral set without quality tiers.

## Eukaryotes

### eukaryotes

Finds the eukaryotic bins in a bin folder and scores them with EukCC. CheckM2 and GUNC, which score
every bin in `bin_refinement`, model prokaryotic genomes. Opt-in: no default run or `run` plan
includes it, and it needs `metawrap2 install-env tiara eukcc` and `metawrap2 install-db eukcc`.

```bash
metawrap2 eukaryotes -b INITIAL_BINNING/metabat2_bins -a ASSEMBLY/final_assembly.fasta -o EUKARYOTES -t 32
```

`bin_refinement` keeps bins by their CheckM2 completeness, which is not meaningful for a eukaryote,
so a eukaryotic bin can be missing from its output. Run this module on a binner's output folder to
see every bin.

1. Tiara classifies each contig of at least 3000 bp (its default) as eukarya, bacteria, archaea,
   prokarya, organelle or unknown. Shorter contigs are not classified.
2. A bin's eukaryotic fraction is its eukarya plus organelle bp over the bp Tiara classified. The
   bin is `eukaryote` above `--min-eukaryotic-fraction` (default 0.5, a simple majority). The other
   calls are `prokaryote`, `mixed` (mostly `unknown`) and `unclassified` (no contig of 3000 bp).
3. EukCC (`eukcc folder --no_merge`) scores the eukaryotic bins. Bins are not merged or edited.
4. `--gene-calls` predicts proteins in the eukaryotic bins with MetaEuk against METAEUK_DB
   (`install-db metaeuk`, or `--metaeuk-db` for a protein FASTA or MMseqs2 database). The proteins
   are in `metaeuk/<bin>.fas`.

`eukaryotic_bins.tsv` has one row per bin: base pairs by class, `eukaryotic_fraction`, `domain`,
EukCC's completeness, contamination and lineage, `eukcc_marker_set` (`good`, `poor` for EukCC's
`bad_quality.tsv`, `none` when it gave no estimate) and `eukcc_quality_tier`. The tier uses the
prokaryotic bins' thresholds (>90/<5 high, >=50/<10 medium) applied to EukCC's numbers, with no
rRNA or tRNA search, so 90/5 bins are `high_quality_unverified_rrna`. Non-eukaryotic bins are
`not_assessed`, and their CheckM2 scores in `bin_refinement` are unchanged. A eukaryotic bin EukCC
did not report on is `unscored`.

With `-a`, Tiara runs on the whole assembly and the log gives the bp of eukaryotic contigs and the
share of it in eukaryotic bins.

What is measured: Tiara's per-contig class and EukCC's marker-gene estimates. What is not: the 0.5
threshold was not tuned on any data set, the module does not bin eukaryotes (the binners are the
same as for prokaryotes), and its calls have not been compared against a truth set.

| Database | Key | Download | On disk |
|---|---|---|---|
| `install-db eukcc` (release 2026-11) | EUKCC_DB | 6.2 GB | not measured |
| `install-db metaeuk` (MMETSP + Uniclust90, 2020) | METAEUK_DB | 20 GB | ~30 GB (estimate) |

Tiara (1.0.3) and EukCC (2.3.1, with MetaEuk 4.a0f584d) are in separate environments because
Tiara's package pins Python 3.9 or older and EukCC needs 3.10 or 3.11.
