# Benchmarks

Every default in MetaWrap2 was chosen from a measurement, and the measurements are published rather
than summarised. This page is the short version, written for someone deciding whether to run this
pipeline and how to configure it. The figures are the paper's; the numbers in the text are the ones
those figures draw.

Two things to know before reading any count on this page.

**A clean high-quality MAG is the headline metric.** A bin counts if CheckM2 calls it at least 70%
complete and at most 10% contaminated **and** GUNC passes it, the two reports joined per bin. Many
published counts are a high-quality total multiplied by a per-set chimera pass fraction, which is a
different and larger number. Near-complete means at least 90% complete and at most 5% contaminated,
and near-complete bins are a subset of high-quality ones.

**An arm is a pipeline, a binner set, a consolidator and a substrate.** Comparisons here hold all
but one of those fixed, and the paper's Table 2 names every arm once. A count without an arm is
ambiguous, so each section says what varied.

---

## Against five other end-to-end pipelines

Each pipeline was given the same reads on six datasets and assembled them itself, otherwise at its
own defaults: MetaWrap1 1.3.0, VEBA 2.5.3, nf-core/mag 5.5.0, Aviary 0.14.0 and metagenome-ATLAS
19.0.1. Every final bin set was rescored with one scorer.

![Clean MAGs, AMBER bins and cost for five end-to-end pipelines on six datasets](figures/figure_2.png)

MetaWrap2 recovers more clean high-quality MAGs than the best of the other five on four of the six
datasets, ties on a fifth and loses the sixth by one MAG. Against the best competitor per dataset
the margin runs from -1 to +11.

| dataset | MetaWrap2 `deep` | best other pipeline |
|---|---:|---|
| Hadza gut, 1 sample | 235 | MetaWrap1 **236** |
| Faecal transplant, 3 samples | 106 | VEBA 105 |
| CAMI3 toy, 20 samples | 115 | VEBA 108 |
| CAMI2 gastrointestinal, 10 samples | 83 | VEBA 78 |
| CAMI2 oral, 10 samples | 84 | VEBA **84** |
| CAMI2 skin, 10 samples | 71 | VEBA 60 |

Scored against the CAMI truth with AMBER instead of an estimator, on the four simulated cohorts,
the same arm recovers 103, 86, 98 and 74 distinct genomes at the high-quality tier against the best
competitor's 90, 70, 69 and 52.

**What this costs.** Panels g and h draw the consolidation step for MetaWrap2 and a whole pipeline
for the others, which is why the marks are not comparable as totals: 12.5 to 40.3 CPU-hours for
`deep` and 8 to 23 for `default`, against 1,423 to 2,135 CPU-hours for nf-core/mag, 159 to 639 for
VEBA, 247 to 432 for Aviary and 96 to 203 for metagenome-ATLAS over whole runs.

**Where the extra genomes come from, and what they cost.** The shipping consolidator applies no
completeness gate to its candidate pool, so it delivers a larger set: 628 bins on the Hadza sample,
of which 235 are clean high-quality. 14.3% to 44.7% of its delivered bins fail the chimera check
over the six datasets. Competitors report a different denominator, so compare chimera shares only
among high-quality bins, which Supplementary Table 2 of the paper carries for every arm.

## Against MetaWrap1 on a shared assembly

This comparison holds the reads and the assembly fixed per dataset and gives each arm its own
binners and refinement, so it measures the MetaWrap lineage and not a whole pipeline. MetaWrap1
here is a different arm from the MetaWrap1 pipeline above, which assembled for itself. On the gut
and water datasets the MetaWrap1 arm is MetaWrap1's refinement over metaBAT2, MaxBin2 and CONCOCT
bins made on the same alignments; on the Hadza sample and the faecal-transplant series MetaWrap1 ran
its own binning and refinement. Times are wall-clock hours of binning plus refinement, with the
shared alignment excluded on gut and water.

| Clean MAGs (wall-clock hours) | Gut, 50 samples | Water, 36 samples | Hadza gut, 1 sample | Faecal transplant, 3 samples |
|---|---:|---:|---:|---:|
| MetaWrap1 1.3.0 | 94 (36.5) | 183 (98.5) | 158 (15.4) | 72 (5.02) |
| MetaWrap2 `default` | 110 (1.48) | 184 (2.73) | 207 (3.02) | 78 (2.24) |
| MetaWrap2 `deep` | 125 (6.39) | 197 (13.35) | 267 (9.5) | 115 (4.73) |

`deep` recovers 8% to 69% more clean high-quality MAGs than MetaWrap1 on these four datasets. The
Hadza and faecal-transplant `deep` cells were consolidated with the gated consolidator of release
2.1.6; the other cells used MetaWrap1's method, so they are a floor for the shipped consolidator.

On the four pooled CAMI gold assemblies, scored with AMBER against the truth, `deep` recovers 25% to
93% more near-complete bins than MetaWrap1:

| AMBER near-complete bins | CAMI2 gastrointestinal | CAMI2 oral | CAMI2 skin | CAMI3 toy |
|---|---:|---:|---:|---:|
| MetaWrap1 1.3.0 | 115 | 146 | 101 | 175 |
| MetaWrap2 `default` | 135 | 156 | 135 | 161 |
| MetaWrap2 `deep` | 172 | 247 | 195 | 219 |

## Consolidators given identical bin sets

The comparison above lets each pipeline assemble for itself, so it cannot separate the consolidator
from everything else. This one gives six consolidators the same metaBAT2, SemiBin2 and COMEBin bin
sets and the same assembly, so the consolidation algorithm is the only variable.

![Six consolidators over identical bin sets on six datasets](figures/figure_3.png)

On the Hadza sample, clean high-quality MAGs with the near-complete subset in brackets:

| consolidator | clean MAGs |
|---|---|
| MetaWrap2 2.1.8 | **263** (154) |
| Binette | 260 (**155**) |
| UniteM | 243 (133) |
| MAGScoT | 240 (140) |
| MetaWrap1 1.3.0 | 230 (132) |
| DAS Tool | 180 (118) |

Against the CAMI3 toy truth the same arm recovers 317 distinct genomes at the high-quality tier and
254 near-complete.

Consolidation is the one step where MetaWrap2 is the expensive tool, because it scores every
candidate with its own CheckM2 call. Read panels h and i before sizing a machine for it.

## Choosing which samples to co-assemble

Co-assembling a whole cohort needs the most memory and recovers genomes no single sample can.
Assembling each sample alone is cheap and loses them. `group_samples` partitions the cohort under a
memory ceiling, from one sketching pass over the reads and before any assembly runs.

![Co-assembly grouping at matched group count and matched memory, and what the decision costs](figures/figure_4.png)

At a matched group count on 50 human gut metagenomes, this work leads MAGNETO by 4, 10, 27 and 13
dereplicated clean high-quality MAGs at 2, 4, 8 and 16 groups. Panels d and e show the same arms
against peak memory of the largest co-assembly, which is the number that decides whether a cohort
runs at all.

The decision itself is cheap, which matters because it is pure overhead:

| tool | CPU-hours, 50 gut metagenomes | peak memory |
|---|---:|---:|
| `group_samples` | 0.47 to 0.53 over five group counts | 0.89 GB |
| MAGNETO 1.3 | 2.15 | 13.50 GB |
| Bin Chicken 0.12.6 | 5.00, its once-per-cohort profiling pass | 59.51 GB |

Memory here is the maximum anonymous memory charged to the whole process tree. Two other
instruments were tried and neither is usable for a step that forks long-lived helpers: see the
figure legend in the paper before quoting any of these against a number measured another way.

## Filtering reads before assembly

`filter_reads` drops reads whose k-mers the co-assembly group already covers. It is new in 2.1.11
and `run` and `cohort` ask for it by default on each group's assembly.

![A k-mer read filter against two normalisers and a matched subsample](figures/figure_5.png)

**What it buys is assembly memory.** On the Hadza sample the assembly peaks at 25.3 GB against
61.8 GB for all reads, and on the faecal-transplant series at 9.0 GB against 47.1 GB, having
removed 70.6% and 80.4% of the reads. Across all six datasets the saving is 54% to 81%.

**What it does to yield is smaller and mixed.** On the two real datasets, clean high-quality MAGs go
to 198 from 180 on the Hadza sample and to 90 from 79 on the faecal-transplant series. Against the
truth on the four simulated cohorts the high-quality count moves by -4 to +2. The filter is not a
way to recover more genomes; it is a way to assemble a group that would otherwise not fit.

It is compared against Diginorm, digital normalisation as the `normalize-by-median` command of
khmer, and against BBTools' `bbnorm`, with a depth-matched random subsample as the negative
control. Diginorm reaches a similar yield at roughly half the removal; `bbnorm` and the random
subsample both lose badly. The filter removes about twice what Diginorm does, so the two are nowhere
compared at a matched removal fraction.

## Function, taxonomy and resistance from one run

![Function, taxonomy and resistance for one cohort](figures/figure_6.png)

What one run returns after the MAGs: KEGG module completeness per genome, taxonomy, and antimicrobial
resistance in genomic context. The paper's Figure 6 and its supplementary series carry the
measurements behind the annotation defaults, including which quantifier is used for bin abundance
and why.

## Defaults chosen from measurement

Every default below was compared against the obvious alternative on real or simulated data, and the
comparison is published. The paper's Fig. S1 and its table of defaults carry the rest.

| setting | default | compared against | what decided it |
|---|---|---|---|
| read trimmer | fastp | Trim Galore | 0.83% more bases kept for 5.8% fewer CPU-hours and 29.3% less wall clock, on ten simulated samples. `read_qc` reports retention and warns below 70%, because one real 2x75 bp library went the other way |
| depth identity floor | 90% | 97%, which jgi and MetaWrap1 use | 47 against 35 clean high-quality MAGs from metaBAT2 on one gold assembly |
| binning aligner | minimap2 | bwa | AMBER F1 0.4519 against 0.4493 for 1.37 against 7.77 CPU-hours. The F1 difference is not interpretable at that size, so this rests on the 5.7-fold CPU difference |
| binners, `--preset default` | metaBAT2 + SemiBin2 | metaBAT2 + MaxBin2 + CONCOCT, MetaWrap1's set | 114 against 73 clean high-quality MAGs on one gold assembly |
| bin scorer | CheckM2 | CheckM 1.0.18, full tree | 730 s against 1,969 s on 103 input bins, scoring sequentially |
| bin abundance | sylph at `--min-ani 99` | salmon, CoverM, sylph at 95 | Spearman 0.868 against 0.827 for 0.126 against 1.078 CPU-hours |

One row of that table records a default the measurement did **not** support: hybrid-assembly
remapping keeps bwa although minimap2 passed more reads to the assembler. The paper says so rather
than quietly switching it.

## Which preset to run

`--preset default` runs metaBAT2 and SemiBin2. `--preset deep` adds COMEBin, which wants a GPU and
is most of the cost of that preset.

On the Hadza sample `deep` returns 235 clean high-quality MAGs against `default`'s 180, and on the
faecal-transplant series 106 against 85. Against the CAMI truth the two are within a few genomes of
each other in both directions, which is inside the run-to-run spread of the learned binner, so on
the simulated cohorts these data do not separate them. Run `deep` when a GPU is available and the
sample is deeply sequenced; run `default` otherwise and expect to lose little on a simulated-scale
cohort.

## Engineering measurements

These do not change a result, only what it costs to get one.

**The depth stage is about eleven times faster** as of 2.1.11, 60.1 seconds against 5.3 on 18 BAMs,
with a byte-identical depth table at every setting and BAM count tested. The row consumer is now a
small vendored Rust program compiled at install time.

![The depth stage before and after, by BAM count and by thread count](figures/depth_speedup.png)

**Sizing a machine from the simulated cohorts will not work for a deeply sequenced real sample.**
Binning memory is where the cost actually moves across datasets, and it moves by more than an order
of magnitude. Consolidation memory, by contrast, is nearly flat in the size of the candidate pool.
Read the instrument before quoting any memory figure: resident set size misses the processes this
step forks, and the paper reports three instruments for the same runs that disagree four to five
fold.

## Caveats that apply to every comparison

A few things the paper states that a summary tends to drop.

- **Two runs of the same preset are not identical.** Two binning passes of `deep` over one
  co-assembly at one consolidator differ by 9 to 23 AMBER genomes on the simulated cohorts. That is
  wider than the gap between the `deep` and `default` presets, so these data do not separate the
  two presets, and a difference of that size between any two arms should not be read as an effect.
- **COMEBin cannot be asked how long it trained.** It is run with `--earlystop`, and its early stop
  writes nothing to the log, so a run that converged and a run that finished its 200-epoch schedule
  look identical there. The epoch count can only be read from COMEBin's own `training.log`.
- **A measurement that does not exist is drawn as a labelled blank, never as a zero**, in every
  figure of the paper. Several cells are blank for stated reasons.
- **Chimera shares are not comparable across tools without matching the denominator**, because this
  pipeline cuts its delivered set at the requested threshold and most competitors report every bin
  they emit.

## Where the data is

The full comparisons, every arm definition, the per-bin tables and the scripts that draw each
figure are in the paper repository, one directory per benchmarking project. Each project README
states what was run, on what substrate, with which release, and what it does not establish.
Supplementary Table 2 carries every arm and dataset with both chimera denominators; Table 2 defines
every arm.
