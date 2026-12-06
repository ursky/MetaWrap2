# Benchmarks

MetaWrap2 is a Python-native rewrite of MetaWrap1. This page lists what it adds over MetaWrap1 and
the measured effect of each addition. MetaWrap1 is the baseline throughout.

| | MetaWrap1 | MetaWrap2 |
|---|---|---|
| cohort runs | one sample at a time, by hand | `run` / `cohort` from a sheet, resumable per step |
| which samples are co-assembled | all of them, or one at a time | `group_samples`: a partition under a memory ceiling, 89 clean MAGs against 22 at one per sample |
| cross-sample coverage | none | `coverage`: one depth table, N alignments instead of N² |
| dereplication | none | `dereplicate`: a cohort's bins collapsed to organisms |
| binners | metaBAT2, MaxBin2, CONCOCT | those three plus SemiBin2, VAMB, COMEBin, GPU-capable |
| which binners run | one fixed set | `--preset default` or `deep`, 114 and 177 clean MAGs |
| depth table | `jgi_summarize_bam_contig_depths` | own implementation; identity floor measured and moved |
| chimera detection | none | GUNC on every final bin set, on by default |
| consolidation | CheckM on every combination | unions and differences of overlapping bins added (2.1.6); MetaWrap1's method as `--mw1-refinement`, minus repeat and ruled-out calls |
| bin abundance | salmon | sylph default, four quantifiers measured |
| read capping for reassembly | none | `--max-coverage`, default 50× |
| defaults chosen by | the author | `metawrap2 benchmark`, results committed |
| install | one env, manual | 9 workflow envs, `install-env` / `install-db` / `doctor` |

---

# Methods

Data. CAMI2 human microbiome challenge, short read: gastrointestinal samples 0, 1 and 10 unless
stated, plus three oral and three skin samples in §2.1 to §2.3. CAMI2 ships a pooled gold-standard
assembly and a contig-to-genome truth table.

There are two designs, and no figure mixes them:

- End-to-end arms give each pipeline the same raw reads to assemble itself; used for the MetaWrap1
  comparison (§2) and the comparison with other pipelines (§3). AMBER cannot score them from CAMI's
  own truth table, since it refers to gold-assembly contig names. §3 builds a per-arm truth map by
  alignment instead.
- Binner arms bin the gold assembly directly, removing assembler variance and allowing AMBER.

Quality. CheckM2 assigns MIMAG tiers (near-complete ≥90% complete / ≤5% contaminated, high-quality
≥70/≤10) and GUNC scores chimerism. The headline metric is clean high-quality MAGs: bins that are
≥70/≤10 and non-chimeric, counted by joining the two reports per bin (an HQ count times a per-set GUNC pass fraction
understated one arm by 18 genomes, §10). The same CheckM2 and GUNC score every arm, including
MetaWrap1, which refines internally with CheckM 1.0.18. The exception is the CAMI2
gastrointestinal end-to-end comparison (§2): its MetaWrap2 arms are scored with CheckM1 and GUNC,
and MetaWrap1 with CheckM2 and GUNC.

Where AMBER applies, it adds bp-weighted F1, purity and completeness. A bin that is 95% one genome
and 5% another loses little bp-weighted purity, so AMBER is reported with GUNC.

Cost. CPU-hours from reaping each child with `os.wait4`; wall time depends on the cores a tool is
given. Runs outside the harness record no cost and are not used. Cost and quality are reported in
separate columns. A quality-per-cost ranking once selected a default that recovered fewer genomes
than MetaWrap1.

Harness. `metawrap2 benchmark list|fetch|run|score`. Comparisons are declared in
`benchmarks/configurations.toml` and results go to a committed TSV. `fetch` runs only when asked and
refuses to cross a disk ceiling. It checks every file against its published md5, or decompresses it
where none is published, before accepting it. A matching size alone does not pass a file: one
resumed download had the declared length and a corrupt gzip stream. Where `aria2c` is
available, transfers use several ranged connections, 6-10x the throughput of one connection from a
host that throttles per connection. `metawrap2 score` rescores any bin set with the same CheckM2 and
GUNC outside the harness ([Scoring genomes](score.md)).

External arms. A variant can run another pipeline: it declares an `external` table instead of
`args`, with the `command`, the `bins` path its output lands in (relative to `{output}`), the conda
`env` its tools live in, and a `version` or a `version_command` run in that env. The command is a
template over inputs the runner has already resolved: `{assembly}`, `{reads}`, `{output}`,
`{threads}`, `{memory}`, `{bins}`, `{r1}`, `{r2}`, `{sample}`. It cannot name an input of its own,
so an external arm runs on the same data, samples and grant as the native arms. It is measured by
the same `os.wait4` call. Its bins are published as `<arm>_bins` through per-file symlinks
(MetaWrap1 writes `bin.1.fa` and the scorer counts `.fasta`), and scored by the same path.
A declaration is refused at load if it has no command, bins path, env or version, uses a
placeholder the runner cannot fill, does not reference its module's inputs, or backgrounds or
submits its work (which would be measured as the submission). `benchmarks/configurations.toml`
ends with a commented MetaWrap1 arm.

External arms replace driver scripts outside the repository. In the MetaWrap1 comparison those
scripts left one arm with bins and no cost measurement, and defaulted to ten samples where the rows
they were compared against used three.

Baseline. MetaWrap1 from its own conda environment at its recipe's pinned versions: metaBAT2
2.12.1, MaxBin2 2.2.5, CheckM 1.0.18, bwa 0.7.18, Python 2.7.15. It runs its own read QC, assembly,
binning and refinement in §2 to §2.3, and its own binning and refinement on the Hadza and
faecal-transplant samples (§2.5). On the gold assemblies (§2.4) and the gut and water
co-assemblies (§2.5) only its refinement runs, over metaBAT2, MaxBin2 and CONCOCT bins made through
MetaWrap2 from MetaWrap2's depth table.

---

# Results

## 1. Cohort support

- `metawrap2 run` / `cohort` execute a study sheet (samples, read paths, steps, per-module options).
  Each step's manifest is fingerprinted on its inputs, and `--resume` reruns only steps whose inputs
  changed.
- `metawrap2 coverage` gives each contig's depth in every sample, from N alignments instead of N², in
  one table the binners read.
- `metawrap2 dereplicate` collapses per-sample bin sets into one catalogue of organisms. Every cohort
  figure here is post-dereplication.

![Cohort designs](figures/cohort.png)

The top two bars give the binner one depth column per sample; co-assembly is MetaWrap1's cohort
workflow.

| | clean MAGs | near-complete | genomes | CPU-h |
|---|---|---|---|---|
| co-assembly, 3 coverages *(MetaWrap1's workflow)* | 34 | 18 | 43 | 85.1 |
| per-sample assembly, 3 coverages *(`coverage`)* | 34 | **23** | **46** | 90.9 |

Per-sample assembly gives equal clean MAGs, 5 more near-complete and 3 more organisms for 7% more
CPU, and keeps bins attributable to their sample.

Ablations:

- One coverage column instead of three (bottom bar): 29 clean MAGs against 34, 19 near-complete
  against 23. Building the table costs 2.26 CPU-hours and saves 1.2 in binning, which reads the table
  instead of aligning.
- `--coverage fairy` (k-mer sketches): the coverage step is 53× cheaper and loses 13 of 34 clean MAGs.
  The step is 2.5% of the pipeline, so fairy is not the default.

Co-assembly's assembler sees 3× the reads here and would see 20× at twenty samples. The 50-sample
measurement of that trade-off, and of the partitions between the two extremes, is in
[§4](#4-co-assembly-grouping-for-cohorts). For small cohorts, `coassemble = true` in a sheet
selects one co-assembly of everything.

## 2. End-to-end comparison with MetaWrap1

![MetaWrap1 vs MetaWrap2](figures/mw1_vs_mw2.png)

| arm | high-quality | clean | CPU-h *(binning + refinement)* | GPU-h |
|---|---|---|---|---|
| **MetaWrap1** | **52** | **48** | **52.5** | - |
| `--preset default` | 56 | **53** | **43.8** | 0.6 |
| `--preset deep` | 64 | **60** | 120.7 | 2.4 |

MetaWrap1's bins are rescored with CheckM2 and GUNC. The `default` and `deep` counts come from
the CheckM1 and GUNC table that `bin_refinement` wrote; no CheckM2 rescore of them exists, so the
two scorers' counts are not on an identical scale.

All arms share the same assemblies (83 CPU-hours, excluded; including them would reduce the 2.8×
spread between `default` and `deep` to 1.6×). GPU-hours are the wall time of binners run with
`--device cuda`; the CPU-hours for `default` and `deep` assume a GPU.

- `default`: 10% more clean MAGs than MetaWrap1 for 17% less CPU. Default tier since 2026-10-09.
- `deep`: 25% more clean MAGs for 130% more CPU, with SemiBin2 and COMEBin on a GPU (2.4
  GPU-hours). Three bin sets give 7 hybrid combinations to refine, against `default`'s 3.

The former `fast` and `very-fast` presets (metaBAT2 + MaxBin2, and metaBAT2 alone) returned 41 and
36 clean MAGs for 13.8 and 8.8 CPU-hours, fewer than MetaWrap1, and are no longer documented.

A plain `metawrap2 run` needs `metawrap2-learned` (~1.5 GB of pytorch), which `quickstart` builds.

These costs are for CAMI2 (3 samples, 17-63k contigs). MaxBin2 slows with more contigs and samples:
on a 418k-contig co-assembly of 36 samples one EM iteration took about 53 minutes, so the default
50 iterations take about 40 hours. `--maxbin2-max-iteration` sets the
limit.

![Cost per step](figures/mw1_steps.png)

MetaWrap1's binning costs 38.4 CPU-hours against 32.5 for MetaWrap2 default (minimap2 instead of
bwa; metaBAT2 + SemiBin2, with SemiBin2 on a GPU, instead of three binners).
Refinement of two bin sets scores 3 combinations instead of 7.

![Share of CPU by step](figures/cost_landscape.png)

Assembly is about 65% of a default run (83 of 127.1 CPU-hours) and does not depend on the binners.
The tiers differ more on the gold assembly (§5).

### 2.1 Other body sites

Oral and skin, three samples each, per-sample assembly. Skin is a low-diversity community dominated
by a few genera.

![MetaWrap2 and MetaWrap1 on three body sites](figures/body_sites.png)

| body site, 3 samples | MetaWrap1 | `--preset default` | difference | CPU-h end to end, mw1 vs mw2 |
|---|---|---|---|---|
| gastrointestinal | 48 clean (52 HQ) | **53 clean** (56 HQ) | +10% | 132.0 vs 127.1 |
| oral | 45 clean (49 HQ) | **51 clean** (57 HQ) | +13% | 172.6 vs 184.9 |
| skin | 41 clean (48 HQ) | **50 clean** (57 HQ) | +22% | 136.2 vs 200.2 |

The oral and skin counts and MetaWrap1's gastrointestinal count use the per-bin CheckM2 ∩ GUNC
join; the MetaWrap2 gastrointestinal count uses CheckM1 ∩ GUNC (§2). The figure adds `--preset deep`, with a binning-plus-refinement cost panel.

Per sample, `default` wins five of the six oral and skin samples and ties one (oral 20/17, 13/10,
18/18; skin 14/10, 17/16, 19/15 clean).

Cost is comparable only within a site. The gastrointestinal arm trained SemiBin2 on a GPU (0.6
GPU-hours) and the oral and skin arms on CPU, the default: 32 against 124-139 CPU-hours of binning.
Against MetaWrap1, MetaWrap2 is 4% cheaper on gastrointestinal, 7% more expensive on oral and 47%
more expensive on skin (9 more clean MAGs for 64 more CPU-hours).

### 2.2 Presets on CAMI2 oral

Same scoring. Cost is binning plus refinement on the `default` arm's assemblies. `default` ran
SemiBin2 on CPU and `deep` on a GPU, so their costs are not comparable; likewise in §2.3.

![Binning presets on CAMI2 oral](figures/oral_tiers.png)

| arm | binners | device | clean | HQ | CPU-h *(binning + refinement)* |
|---|---|---|---:|---:|---:|
| **MetaWrap1** | metaBAT2 + MaxBin2 + CONCOCT | cpu | **45** | 49 | 123.4 |
| `--preset default` | metaBAT2 + SemiBin2 | cpu | 51 | 57 | 132.8 |
| `--preset deep` | + COMEBin | cuda | **59** | 63 | 80.3 |

- `deep` recovers 16% more clean MAGs than `default` (13% on gastrointestinal, 60 vs 53) and wins on
  each sample (23/20, 15/13, 21/18). A user-testing run on MetaHIT reads gave +58%.

`deep`'s cost with SemiBin2 and COMEBin on CPU is not measured on this dataset. COMEBin on CPU costs
about 33x more per training epoch than on one GPU (§3).

### 2.3 Presets on CAMI2 skin

![Binning presets on CAMI2 skin](figures/skin_tiers.png)

| arm | binners | device | clean | HQ | CPU-h *(binning + refinement)* |
|---|---|---|---:|---:|---:|
| **MetaWrap1** | metaBAT2 + MaxBin2 + CONCOCT | cpu | **41** | 48 | 81.0 |
| `--preset default` | metaBAT2 + SemiBin2 | cpu | 50 | 57 | 147.7 |
| `--preset deep` | + COMEBin | cuda | **54** | 59 | 122.3 |

- `deep` recovers 8% more clean MAGs than `default`, against 16% on oral and 13% on gastrointestinal.
  Per sample it wins two and ties one (15/14, 17/17, 22/19); on the tie it made one more high-quality
  bin, which GUNC failed.

On sample_17, CheckM1 inside `bin_refinement` needed `--reduced_tree` for COMEBin's bin set, so that
sample's hybrid choice used a slightly different scorer; the counts still come from the CheckM2 ∩
GUNC join.

Not yet run: CAMI2 airways and urogenital, and the PacBio-simulated versions of all 49 samples. Each
site takes about 10.5 hours of wall time for the two end-to-end arms.

### 2.4 Gold assemblies scored by AMBER

![Synthetic communities: CAMI2 and CAMI3](figures/synthetic_benchmarks.png)

Each pipeline bins the pooled gold assembly of a CAMI2 site (all samples mapped to it) or of the
CAMI3 toy dataset, and AMBER scores the refined set against the gold standard. Per bin,
completeness is the share of its majority genome's bases it holds and contamination the share of
its own bases from other genomes. This contamination is not CheckM's: it counts bases, not
duplicated markers, and cannot exceed 100%.

The MetaWrap1 column is MetaWrap1's `bin_refinement` (CheckM 1.0.18) over the metaBAT2 and
MaxBin2 bin sets that MetaWrap2 made, plus CONCOCT run through MetaWrap2, all from MetaWrap2's
alignments and depth table. It measures MetaWrap1's refinement and binner set, not its binning
module.

Bins by truth-based quality (CAMI3 against its prokaryote-only truth, since its gold standard also
holds the human host and fungi):

| | MetaWrap1 | default | `deep` |
|---|---:|---:|---:|
| gastrointestinal, ≥90% / ≤5% | 115 | 135 | 179 |
| gastrointestinal, ≥70% / ≤10% | 134 | 157 | 196 |
| oral, ≥90% / ≤5% | 146 | 156 | 247 |
| oral, ≥70% / ≤10% | 175 | 191 | 291 |
| skin, ≥90% / ≤5% | 101 | 135 | 197 |
| skin, ≥70% / ≤10% | 139 | 186 | 258 |
| CAMI3 toy, ≥90% / ≤5% | 175 | 161 | 215 |
| CAMI3 toy, ≥70% / ≤10% | 238 | 233 | 273 |

bp-weighted F1:

| | MetaWrap1 | default | `deep` |
|---|---:|---:|---:|
| CAMI2 gastrointestinal | 0.67 | 0.75 | 0.85 |
| CAMI2 oral | 0.36 | 0.39 | 0.53 |
| CAMI2 skin | 0.38 | 0.47 | 0.59 |
| CAMI3 toy | 0.21 | 0.23 | 0.23 |

Purity is 0.98-1.00 throughout, so F1 follows completeness. Wall-clock time (binners one after
another, plus refinement) is in the figure and the README.

### 2.5 Real samples

Four datasets with no known answer, scored with CheckM2 and GUNC. One read QC pass and one assembly
per dataset are shared by all arms.

- Gut and water from the MetaWrap1 paper: 50 MetaHIT gut and 36 Baltic Sea water samples, one
  MEGAHIT co-assembly each. The MetaWrap1 arm is MetaWrap1's `bin_refinement` over
  metaBAT2, MaxBin2 and CONCOCT bins made through MetaWrap2 on the same co-assemblies, with
  MetaWrap2's depth table.
- One deeply sequenced Hadza gut sample (ERR7745335, published assembly).
- A faecal-transplant series of three samples (one MEGAHIT co-assembly). Final sets for this and the
  Hadza sample were rescored with `metawrap2 score`. On these two, MetaWrap1 ran its own
  binning and refinement on the shared assembly.

![Real samples](figures/real_samples_binning.png)

| Clean MAGs (wall-clock time) | Gut, 50 samples | Water, 36 samples | Gut, 1 sample | Gut, 3 samples |
|---|---:|---:|---:|---:|
| MetaWrap1 | 94 (36.5 h) | 183 (98.5 h) | 158 (15.4 h) | 72 (5.0 h) |
| MetaWrap2 default | 110 (1.5 h) | 184 (2.7 h) | 207 (3.0 h) | 78 (2.2 h) |
| MetaWrap2 `deep` | 125 (6.4 h) | 197 (13.3 h) | 267 (11.1 h) | 115 (4.8 h) |

The `deep` cells for the one- and three-sample gut datasets use the 2.1.6 default consolidator,
from the [consolidator benchmark](#consolidators), which re-consolidated the same `deep` bin sets.
The extra refinement wall time (1.6 h on the single sample, 0.05 h on three samples) is an
estimate: those runs reused some scores, so their time was scaled to the share of candidates scored
fresh. All other cells, and the CAMI tables, were measured with the 2.1.5 consolidator, now
`--mw1-refinement`.

Notes on the one- and three-sample runs:

- MetaWrap1 kept 186 and 87 bins at `-c 70 -x 10` by its internal CheckM1 scores; 174 and 83 of
  them meet those thresholds under CheckM2.
- MetaWrap1 aligned the reads itself with bwa instead of reusing MetaWrap2's minimap2 alignments.
  With metaBAT2 on the same three-sample assembly, bwa alignments gave 269 bins and minimap2 gave 288
  (592 and 587 on the single sample).
- Alignment and the depth table took 53.8 minutes on the single sample and 66.6 on three samples.
  Alignment per sample was longer on the single sample (53.8 minutes, against 22 per sample on
  three) because its library is much deeper.
- MaxBin2 inside MetaWrap1 ran single-threaded for several hours on the single sample. MetaWrap1
  binning took 14.1 hours there.
- Arms sometimes ran at the same time on one machine, so wall-clock times include some contention.

### 2.6 Refinement speed

![bin_refinement: scoring bin sets in parallel](figures/refine_speedup.png)

Three-binner refinement with the MetaWrap1 method (`--mw1-refinement` from 2.1.6; metaBAT2 26,
MaxBin2 21 and CONCOCT 56 bins on a 16,527-contig assembly), `-c 70 -x 10`, seven hybrid sets.

| | one set at a time | sets in parallel | final bins |
|---|---:|---:|---|
| CheckM2 (default) | 730 s | 539 s | identical; one bin's completeness moved by 0.04 |
| CheckM1, full tree (`--checkm1 --full-tree`) | 1,969 s | 798 s | identical, and every stats value identical |

pplacer (64% of CheckM1's time in refinement) holds about 34 GB per process whatever its thread
count, and 23 bins took 184 s at 1 thread, 151 s at 8 and 158 s at 24. Running sets in parallel
uses the machine better than more threads per call. Splitting one set into several CheckM calls was
slower, since each call loads the reference package again.

## 3. End-to-end pipelines

Five pipelines from reads to a final bin set on six datasets: MetaWrap2 2.1.8, VEBA 2.5.3,
nf-core/mag 5.5.0, Aviary 0.14.0 and metagenome-ATLAS 19.0.1.

This comparison and the consolidator comparison in [Consolidators](#consolidators) answer different
questions, and both are needed. The consolidator comparison hands every tool the same bin sets made
from a CAMI gold-standard assembly, which isolates the consolidation algorithm. Here every pipeline
assembles, bins and consolidates for itself. Gold-standard contigs are slices of reference genomes, the
longest 5.5 to 6.7 Mb, and a MEGAHIT assembly of the same reads has an N50 of 9 to 14 kb, so a
consolidator result on gold contigs cannot be set beside a pipeline that assembles its own contigs.

![Clean MAGs, chimeric bins and cost per end-to-end pipeline](figures/e2e_pipelines_clean_hq.png)

MetaWrap2 recovers the most clean high-quality MAGs on all six datasets and has the lowest share of
chimeric bins on all six. VEBA recovers more clean near-complete MAGs on four of six. MetaWrap2 also
used the most CPU, mostly in binning and almost all of that COMEBin on CPU.

### Method

Held constant for every arm: MEGAHIT as the assembler, one co-assembly of all of a dataset's
samples, and fastp trimming with no host removal. Each arm otherwise runs at its own documented
defaults, which is why the number of bin sets reaching its consolidator ranges from 2 to 9.

| arm | version | bin sets into its consolidator | consolidator |
|---|---|---|---|
| MetaWrap2 | 2.1.2 | 3: metaBAT2, SemiBin2, COMEBin | `bin_refinement`, the MetaWrap1 method |
| VEBA | 2.5.3 | 4: metaBAT2, SemiBin2-global, metaDecoder, VAMB | Binette |
| nf-core/mag | 5.5.0 | 6: MetaBAT2, MaxBin2, CONCOCT, COMEBin, MetaBinner, SemiBin2 | DAS Tool |
| Aviary | 0.14.0 | 9: Rosella, SemiBin2, metaBAT2, metaBAT1 at four presets, VAMB, MetaCAT | DAS Tool |
| metagenome-ATLAS | 19.0.1 | 2: metaBAT2, MaxBin2 | DAS Tool |

Datasets. Three primary, which no competing pipeline can have tuned against: one deeply sequenced
Hadza gut sample (ERR7745335), a three-sample faecal-transplant series (PRJNA701961) and the CAMI3
toy dataset (20 samples). Three secondary: CAMI2 gastrointestinal, oral and skin, 10 samples each.
Every count below is of a dataset's one co-assembly.

Quality. One scorer for every arm, CheckM2 1.1.0 and GUNC 1.1.1 joined per bin, as elsewhere on this
page. No pipeline's self-reported bin QC is used. The two scoring passes behind the table agree
three ways: one pass over the other's 98 VEBA bins on CAMI2 gastrointestinal returns the same values
on all ten metrics, all five nf-core/mag cells reproduce exactly, and two independent Aviary runs of
the faecal-transplant series, scored separately, land within one bin (100 / 53 against 99 / 52).

Cost. CPU-hours from `os.wait4` rusage over whole process trees, summing every attempt whose output
survived. Arms ran at the same time on one large shared server, so wall time is not compared, and
cost is reported beside quality rather than divided into it.

### Clean MAGs

Clean HQ (≥70% complete, ≤10% contaminated, passes GUNC) and clean NC (≥90% / ≤5%, passes GUNC),
decided per bin:

| | MetaWrap2 `deep` | MetaWrap2 `default` | VEBA | nf-core/mag | Aviary | ATLAS |
|---|---:|---:|---:|---:|---:|---:|
| Hadza | **244 / 98** | 180 / 57 | 226 / 99 | 153 / 63 | 195 / 72 | 74 / 36 |
| faecal transplant | **119 / 64** | 85 / 38 | 105 / 58 | 88 / 46 | 100 / 53 | 35 / 16 |
| CAMI3 toy | **118 / 87** | 103 / 74 | 108 / 82 | 96 / 75 | 111 / 71 | 49 / 32 |
| CAMI2 gastrointestinal | 78 / 48 | **80 / 43** | 78 / 52 | 68 / 46 | 73 / 46 | 40 / 33 |
| CAMI2 oral | **88 / 48** | 81 / 44 | 84 / 52 | 64 / 44 | 74 / 45 | 32 / 21 |
| CAMI2 skin | **70 / 37** | 68 / 37 | 60 / 43 | 60 / 34 | 56 / 34 | 29 / 18 |

MetaWrap2 recovers the most clean HQ MAGs on all six datasets, by 4 MAGs on Hadza and by 15 on the
faecal-transplant series, CAMI3 toy and CAMI2 skin. VEBA recovers the most clean NC MAGs on four of
six, Hadza and the three CAMI2 datasets; MetaWrap2 takes clean NC on the faecal-transplant series
and CAMI3 toy. Any summary of this table carries both results. The same split appears in the
consolidator comparison, so it holds under end-to-end assembly, which that comparison could not
test. nf-core/mag's Hadza cell is blank because the run had not
finished; a blank cell is an absent measurement, never zero.

Bins in each consolidated set:

| | MetaWrap2 | VEBA | nf-core/mag | Aviary | ATLAS |
|---|---:|---:|---:|---:|---:|
| Hadza | 240 | 362 | | 995 | 119 |
| faecal transplant | 129 | 149 | 122 | 311 | 70 |
| CAMI3 toy | 138 | 145 | 135 | 317 | 80 |
| CAMI2 gastrointestinal | 92 | 98 | 89 | 138 | 49 |
| CAMI2 oral | 96 | 102 | 89 | 157 | 48 |
| CAMI2 skin | 85 | 97 | 82 | 155 | 41 |

More input bin sets mechanically yields more candidate bins, so raw bin counts are not comparable
between arms. Aviary produces the largest raw sets (995 on Hadza) and converts them into fewer clean
MAGs than VEBA's 362 bins.

### Bins failing GUNC

Share of each consolidated set that fails GUNC:

| | MetaWrap2 | VEBA | nf-core/mag | Aviary | ATLAS |
|---|---|---|---|---|---|
| Hadza | 10 (4.2%) | 49 (13.5%) | | 390 (39.2%) | 28 (23.5%) |
| faecal transplant | 9 (7.0%) | 24 (16.1%) | 24 (19.7%) | 125 (40.2%) | 27 (38.6%) |
| CAMI3 toy | 12 (8.7%) | 25 (17.2%) | 29 (21.5%) | 66 (20.8%) | 26 (32.5%) |
| CAMI2 gastrointestinal | 8 (8.7%) | 12 (12.2%) | 12 (13.5%) | 29 (21.0%) | 6 (12.2%) |
| CAMI2 oral | 6 (6.2%) | 8 (7.8%) | 13 (14.6%) | 43 (27.4%) | 12 (25.0%) |
| CAMI2 skin | 10 (11.8%) | 22 (22.7%) | 15 (18.3%) | 47 (30.3%) | 9 (22.0%) |

MetaWrap2 has the lowest share on all six datasets, by a factor of 1.3 (CAMI2 oral, 6.2% against
VEBA's 7.8%) to 3.2 (Hadza, 4.2% against VEBA's 13.5%). Eleven Aviary bins carry no GUNC verdict (6
on Hadza, 2 on the faecal-transplant series, 1 on CAMI2 oral, 2 on CAMI2 skin) and count neither as
clean nor as failing.

The causes differ between arms, so the rate belongs per dataset and per stage:

- Aviary's arm-level rate comes from a post-consolidation splitting step. Its direct DAS Tool picks
  fail at 10.5% on CAMI3 toy, 13.8% on CAMI2 gastrointestinal, 15.7% on CAMI2 oral, 19.5% on CAMI2
  skin, 21.6% on Hadza and 34.6% on the faecal-transplant series, close to VEBA's Binette on the
  four synthetic datasets. The `_sub` bins that step writes fail at 25.9% (CAMI2 gastrointestinal)
  to 47.0% (Hadza) and yield almost no clean MAGs. Of the 23 `_unbinned` residue bins across the
  six datasets, 20 fail.
- ATLAS is the only arm whose two binners include MaxBin2 with no third binner to outvote it. On the
  gold assembly MaxBin2 is also the lowest-scoring binner here (§5).

GUNC changes the counts: 10 to 24 of each nf-core/mag dataset's failing
bins are high quality by CheckM2, and ATLAS reports 53 high-quality bins on the faecal-transplant
series where 35 survive GUNC.

### Truth-based scoring with AMBER

Each arm assembled its own contigs, so CAMI's contig-to-genome table does not apply to them. A
per-arm map was built by aligning each assembly to CAMI's pooled gold-standard assembly with
minimap2 at 95% identity and ≥50% contig coverage. It labels 97.9 to 100.0% of assembled bases,
with 2.0 to 19.3% residual ambiguity (2.2 to 5.1% on CAMI2 gastrointestinal and CAMI3 toy, 12.8 to
19.3% on CAMI2 oral and skin), and a nine-combination threshold sweep moves average purity by
0.0042. The residual ambiguity bounds how small a purity difference can be read, and it is largest
on the two datasets where the purity ordering is closest. Hadza and the faecal-transplant series
are real samples with no gold standard, so they have no AMBER cells at all, which is a different
fact from an absent measurement.

| | metric | MetaWrap2 | VEBA | nf-core/mag | Aviary | ATLAS |
|---|---|---:|---:|---:|---:|---:|
| CAMI2 gastrointestinal | bins ≥70% / ≤10% | 72 | 70 | 66 | 67 | 35 |
| CAMI2 oral | bins ≥70% / ≤10% | 72 | 69 | 61 | 58 | 33 |
| CAMI2 skin | bins ≥70% / ≤10% | 60 | 50 | 52 | 48 | 30 |
| CAMI3 toy | bins ≥70% / ≤10% | 90 | 81 | 84 | 90 | 45 |
| CAMI2 gastrointestinal | bins ≥90% / ≤5% | 43 | 47 | 40 | 42 | 21 |
| CAMI2 oral | bins ≥90% / ≤5% | 43 | 36 | 41 | 32 | 16 |
| CAMI2 skin | bins ≥90% / ≤5% | 32 | 32 | 23 | 27 | 10 |
| CAMI3 toy | bins ≥90% / ≤5% | 57 | 48 | 54 | 53 | 20 |
| CAMI2 gastrointestinal | purity, bp | 0.959 | 0.925 | 0.943 | 0.870 | 0.928 |
| CAMI2 oral | purity, bp | 0.887 | 0.883 | 0.890 | 0.784 | 0.875 |
| CAMI2 skin | purity, bp | 0.883 | 0.837 | 0.868 | 0.742 | 0.910 |
| CAMI3 toy | purity, bp | 0.888 | 0.847 | 0.850 | 0.811 | 0.842 |

A second scorer on different reference data puts MetaWrap2 first on truth-based high-quality bins on
all four synthetic datasets, tied with Aviary on CAMI3 toy. On purity it is first on CAMI2
gastrointestinal and CAMI3 toy and above VEBA and Aviary on all four; nf-core/mag is 0.003 higher on
CAMI2 oral and ATLAS 0.027 higher on CAMI2 skin. Neither of those differences is interpretable:
both are within one standard error (about 0.02) and both datasets carry 12.8 to 19.3% mapping
ambiguity. ATLAS also reaches its figure with half as many bins.

The two scorers fail differently, so they are reported side by side and never averaged: AMBER
purity is bp-weighted and lenient about a bin that is 95% one genome and 5% another, the bin GUNC
flags.

AMBER's average completeness is not quotable here. Its denominator pads each genome to the size
CAMI declares, and the genome-relative and assembly-relative values differ by about a factor of two
(MetaWrap2 on CAMI2 gastrointestinal, 0.309 against 0.516). Purity is the same under both.

### Cost

CPU-hours per cell. A `+` marks an incomplete cell, which is a lower bound and not a total.

| | MetaWrap2 | VEBA | nf-core/mag | Aviary | ATLAS |
|---|---:|---:|---:|---:|---:|
| Hadza | 96.7+ | 638.7 | 418+ | 432.4+ | 202.8 |
| faecal transplant | 692.2 | 158.6 | 1,423 | 293.3 | 96.0 |
| CAMI3 toy | 1,785.7 | 333.8 | 2,135 | 281.3 | 163.1 |
| CAMI2 gastrointestinal | 880.3 | 203.8 | 1,460 | 298.4 | 132.7 |
| CAMI2 oral | 1,528.4 | 217.2 | 1,494 | 264.5 | 122.3 |
| CAMI2 skin | 2,180.3 | 196.5 | 1,643 | 247.0 | 116.4 |
| all datasets | 7,164+ | 1,749 | 8,155 over five | 1,817+ | 833 |

MetaWrap2 used the most CPU across all six datasets. nf-core/mag is the most expensive per dataset,
about 1,532 CPU-hours per 10-sample synthetic dataset, and its total covers five datasets against
everyone else's six. Quality and cost stay in separate columns: a MAGs-per-CPU-hour ranking once
selected a default that recovered fewer genomes than MetaWrap1 (Methods).

Three of the MetaWrap2 runs have a per-stage record, CAMI2 oral, CAMI2 skin and CAMI3 toy. Over the
three, binning cost 4,922.6 CPU-hours against 533.3 for assembly, 37.7 for consolidation and 4.6 for
read QC, so binning is 90% of those runs. Binning is mostly COMEBin on CPU, and removing
COMEBin from the binner set brings MetaWrap2 to VEBA's cost:

| | measured | without COMEBin | VEBA, same dataset |
|---|---:|---:|---:|
| CAMI2 skin | 2,180 | about 211 | 197 |
| CAMI2 oral | 1,528 | about 224 | 217 |
| CAMI3 toy | 1,786 | about 261 | 334 |

COMEBin was measured on both devices on the Hadza sample: about 0.95 hours per epoch on CPU against
102.5 s per epoch on one GPU, about 33x. On the GPU, 200 epochs take 5.69 hours of training and 6.60
hours end to end, with a peak GPU memory of 4.7 GB, and `--preset deep` defaults to `--device cuda`
for the speedup.

**Two things that ratio does not say.** The CPU side is wall-clock hours on one machine and does not
transfer: a later run of the same training at a much higher thread count took 0.237 wall-hours per
epoch, four times faster in wall time, while costing 16.74 CPU-hours per epoch. CPU-hours per epoch
is the portable figure and it differs about thirtyfold across the machines measured here, so quote
the machine with the rate. And **COMEBin does finish on CPU, with 200 being a ceiling rather than a
requirement**: one run on a 10-sample CAMI2 cohort printed "Training has finished" at epoch 107 of
200, saved its checkpoint, ran its final inference over 80,924 contigs and delivered 179 bins,
exiting 0 after 25.3 wall-hours at 1,791 CPU-hours and a peak of 11.66 GB. Its own stopping rule
ended training with top-1 accuracy at 99.0% and the loss flat near 0.24 over the last ten epochs.
The eight measured runs stopped at 81, 90, 107, 113, 114, 115, 117 and 117 epochs, and that spread
is the stopping rule firing at different points rather than eight truncations: counting epochs
against 200 is not the way to tell whether this tool finished.

So the cost of a finished CPU training run is a measurement, 1,791 CPU-hours for one 10-sample
cohort, and not an extrapolation. What remains true is that a reader cannot plan from wall-clock
hours, because they move fourfold with the thread count on identical work.

### Capabilities

Compiled from each pipeline's installed source rather than its documentation prose. The annotation,
taxonomy, viral and eukaryotic stages were not executed in this comparison, since they do not change
the bin set, so this table is a documentation exercise and not a measurement.

| capability | MetaWrap2 | VEBA | nf-core/mag | Aviary | ATLAS |
|---|---|---|---|---|---|
| short-read assembly | yes | yes | yes | yes | yes |
| long-read assembly | yes, metaFlye | yes | yes | yes | hybrid only |
| consolidation | `bin_refinement` or DAS Tool | Binette | DAS Tool | DAS Tool plus a refinement pass | DAS Tool |
| chimera check with GUNC | yes | no | not assessed | no | yes |
| per-bin reassembly | yes | no | no | partial, not for short-read-only input | no |
| eukaryotic binning | **no** | yes | yes, metaeuk | no | no |
| viral recovery | yes | yes | yes | no | no |
| taxonomy | Kraken2, GTDB-Tk, phylogeny | all three domains | GTDB-Tk, Kraken2 | GTDB-Tk, Metabuli, SingleM | GTDB-Tk |
| function | Bakta, KOfam, Pfam, dbCAN, KEGG modules | UniRef, Pfam, KOfam | Prokka, metaeuk | eggNOG-mapper | gene catalogue, eggNOG, DRAM |

Each `no` was checked by searching the installed package; the one `not assessed` cell was not
established either way. Eukaryotic binning is a
MetaWrap2 gap: only VEBA and nf-core/mag bin eukaryotes, and on CAMI3 toy eukaryotes are 49.6% of
the sequence (2.3% of the genomes, so AMBER's genome-averaged metrics barely move when its truth is
restricted to prokaryotes). It is a
known gap rather than a planned feature. Per-bin
reassembly is MetaWrap2's alone. ATLAS also filters chimeric bins with GUNC (`run_gunc` and
`filter_chimieric_bins` in its own rules), and whether nf-core/mag 5.5.0 runs a chimera check was
not established here, so that cell is not assessed. What the counts above support is that MetaWrap2
returns the lowest share of chimeric bins, not that it is the only arm looking for them: the bins
ATLAS published here still fail the uniform rescore at 12.2% to 38.6%, and whether its own filter
ran in these runs, and at what threshold, was not checked.

Three defaults differ from what the pipelines' prose documentation states, and the installed code
decided each one: ATLAS 19.0.1 ships `vamb` commented out of its binner list, so it runs two
binners at any sample count; VEBA 2.5.3 defaults to metaBAT2, SemiBin2-global, metaDecoder and VAMB,
where its documentation lists MaxBin2, CONCOCT and DAS Tool; Aviary 0.14.0 defaults to nine bin sets
and to metaSPAdes as its assembler.

### Caveats

- **The MetaWrap2 arm ran 2.1.2**, whose `bin_refinement` default is the MetaWrap1 consolidation
  method, now `--mw1-refinement`. Re-consolidating the same six bin sets with the 2.1.6 default
  gives 123, 239, 126, 83, 88 and 73 clean HQ MAGs (faecal transplant, Hadza, CAMI3 toy, CAMI2
  gastrointestinal, oral, skin) against 120, 230, 126, 84, 90 and 75 here: it gains on both real
  datasets, ties on CAMI3 toy and loses 1 to 2 on each CAMI2 site, +7 over the six
  ([Consolidators](#consolidators)). The table is therefore close to the 2.1.6 release on the
  synthetic cohorts and below it on the real ones, not a uniform floor. The default has since moved
  again, to `--consolidator refiner`, which is not an arm here, so none of these cells describe the
  current default.
- MetaWrap2's three binners are `--preset deep`'s, which trains SemiBin2 and COMEBin on a GPU.
- nf-core/mag has five of six cells: its Hadza run had not finished.
- MetaWrap2's Hadza COMEBin model trained for the full 200 epochs on a GPU, while the CPU-trained
  models on the other five datasets stopped early near epoch 113. The Hadza bin set is not an
  equal-training-budget comparison with the other five.
- MetaWrap2's and Aviary's Hadza cost cells are incomplete (96.7+ and 432.4+).
- ATLAS cannot co-assemble: its assembly is keyed on the sample, so each dataset was presented to it
  as one pooled sample. That costs it differential coverage and both of its multi-sample binners. A
  native per-sample ATLAS run is not measured.
- Aviary's own default assembler is metaSPAdes, so holding MEGAHIT constant is a deviation from its
  default.
- Annotation and taxonomy were not executed, so the capability table above is compiled from source
  and not measured.
- One run per arm per dataset.

## 4. Co-assembly grouping for cohorts

Which samples of a cohort share an assembly, measured end to end on four cohorts. Every arm of a
cohort runs the same path (MEGAHIT, metaBAT2, then scoring), so the only variable is which samples
were pooled. Quality comes from the cohort's own authority and the two authorities never share an
axis: where a gold standard exists, distinct genomes at true completeness ≥70% and true
contamination ≤10%, deduplicated by truth; where it does not, dereplicated clean MAGs from the
per-bin AND of CheckM2 (≥70% / ≤10%) and a GUNC pass. Cost is the measured peak resident memory of
the largest single co-assembly, and it sits beside quality rather than being divided into it.

| cohort | n | type | pooling headroom | role |
|---|---:|---|---:|---|
| simulated, 20 samples | 20 | gold standard, with a designed optimum and an abundance decoy | 48.5% | can say whether a grouping is *right* |
| Baltic Sea water, 36 samples | 36 | real, no gold standard | 8.2% | real-data generalisation |
| CAMI3 toy, 20 samples | 20 | gold standard | 3.4% | tests whether to pool at all |
| MetaHIT gut, 50 runs | 50 | real, 44 bp reads, 18 donors | 22.2% | only complete matched-k sweep of a published method; heavy caveats below |

Headroom is the share of content too shallow to assemble in any single sample that occurs in 3 or
more samples, the quantity that decides whether pooling can rescue anything. Three CAMI2 cohorts
were excluded for having none (1 of 268 genomes rescuable on gastrointestinal, 5 of 799 on oral, 0
of 610 on skin, where the top-scoring arm was a random partition); their null results say what a
cohort needs in order to benchmark this question and are not evidence about any method.

### How these arms may be compared

Four rules, each forced by a measurement, and they are the reason several numbers here are smaller
than an earlier version of this page claimed.

- **Quality is monotone in pooling.** On the water cohort, taking the best arm at each group count,
  it runs 162 clean MAGs at 1 group, 150 at 2, 149 at 4, 140 at 8, 138 at 16 and 56 at 36, with the
  older seven- and ten-group arms at 147 and 144 between them. A method whose own choice of group count happens to
  return a coarser partition therefore scores higher without grouping any better, so a comparison
  holds the group count fixed or holds the memory budget fixed, and the two extremes are reported as
  bounds rather than as competing arms.
- **The noise floor is ±4 genomes.** Four independent runs of one identical partition on the
  simulated cohort returned 127, 128, 129 and 131 distinct genomes; the spread is assembly, binning
  and scoring nondeterminism. A margin of 4 or fewer is a tie.
- **Some arms are the same partition scored twice.** Checked group by group: on the simulated cohort
  at k = 4 the shipped default, MAGNETO with its paper's distance, the designed optimum and Ward
  linkage on a presence/absence distance are one partition (131, 128, 127, 129); on CAMI3 toy at
  k = 10 the shipped default, MAGNETO, Bin Chicken and the cohort's own sample metadata are one
  partition (213, 212, 216, 215). Those are convergence of independent methods, not a margin in
  either direction.
- **Matched k is not enough; match memory too.** A lopsided partition and a balanced one at the same
  k can differ fourfold in peak memory: on the gut cohort at k = 10 the default returns
  [25, 17, 1×8] at 31.4 GB against MAGNETO's [13, 7, 6, 5, 4, 3, 3, 3, 3, 3] at 8.5 GB, so most of
  that margin is extra pooling rather than better grouping. The matched-memory table below is the
  one to quote.

### Matched memory

For each competing arm, the best MetaWrap2 arm at a comparable measured peak memory. Ours is at or below the
competitor's on 12 of the 22 pairs and above it by at most 11.7% on the rest, so read both memory columns
before quoting a row.

| cohort | competing arm | theirs | peak RSS | MetaWrap2 | ours | verdict |
|---|---|---:|---:|---|---:|---|
| gut | MAGNETO as published (k=18) | 58 | 8.4 GB | `linkage -k 10`, abundance distance | 67 | +9 |
| gut | MAGNETO, k=10 | 57 | 8.5 GB | `linkage -k 10`, abundance distance | 67 | +10 |
| gut | MAGNETO, k=5 | 73 | 17.5 GB | `anneal -k 5` | 89 | +16 |
| gut | MAGNETO, k=2 | 82 | 28.1 GB | the default at k=5, 22.8 GB | 89 | +7, and at less memory |
| gut | Bin Chicken | 43 | 3.1 GB | | | no arm of ours runs that small |
| water | Bin Chicken, n=2 | 66 | 12.5 GB | the default under a 2-sample cap | 71 | +5 |
| water | Bin Chicken, n=4 (full) | 75 | 19.4 GB | the default under a 4-sample cap | 86 | +11 |
| water | Bin Chicken, n=4 | 77 | 19.4 GB | the default under a 4-sample cap | 86 | +9 |
| water | MAGNETO, Bray-Curtis, k=7 | 118 | 30.8 GB | Ward linkage, presence/absence, k=4 | 135 | +17 |
| water | MAGNETO, k=4 | 123 | 32.3 GB | Ward linkage, presence/absence, k=4 | 135 | +12 |
| water | MAGNETO, k=7 | 104 | 32.3 GB | Ward linkage, presence/absence, k=4 | 135 | +31 |
| water | MAGNETO, Bray-Curtis, k=4 | 137 | 43.9 GB | annealed, abundance distance, k=2 | 150 | +13 |
| water | MAGNETO as published (k=2) | 147 | 50.3 GB | annealed, abundance distance, k=2 | 150 | tie |
| water | MAGNETO, Bray-Curtis, as published | 148 | 51.3 GB | annealed, abundance distance, k=2 | 150 | tie |
| simulated | Bin Chicken, n=2 | 76 | 7.7 GB | the default under a 2-sample cap | 79 | tie |
| simulated | Bin Chicken, n=4 | 118 | 15.5 GB | the default under a 4-sample cap | 121 | tie |
| simulated | MAGNETO | 128 | 19.4 GB | the default at k=4 | 131 | same partition |
| simulated | MAGNETO, Bray-Curtis | 118 | 22.4 GB | the default at k=4 | 131 | +13 |
| CAMI3 toy | Bin Chicken, n=2 | 216 | 7.8 GB | the default | 213 | same partition |
| CAMI3 toy | MAGNETO | 212 | 7.8 GB | the default | 213 | same partition |
| CAMI3 toy | MAGNETO, Bray-Curtis | 214 | 7.8 GB | the default | 213 | same partition |
| CAMI3 toy | MAGNETO, k=5 | 143 | 23.3 GB | the default | 213 | +70 |
| CAMI3 toy | Bin Chicken, n=10 | 110 | 38.9 GB | the default | 213 | +103 |

A tie means a margin inside the ±4 floor. One comparison is unanswerable: Bin Chicken's gut arm runs
below any memory footprint MetaWrap2 has an arm for there, so no claim can be made against it at
that budget. Read as a step function over the gut cohort's 24 arms with a memory cell, MetaWrap2 holds
or ties the best arm at every budget where both tools ran: 63 and 67 against MAGNETO's 58 and 57 at
8.4 to 8.5 GB, 73 at 11.9 GB where MAGNETO needs 17.5 GB for the same 73, and 89 against 73 at
19.3 GB. Below 6.1 GB no MetaWrap2 arm ran, so that part of the frontier is an absent measurement
and not a loss, and the earlier claim of a MAGNETO-led band between 17.5 and 19.3 GB is retracted:
it was computed before the arm that reaches 73 at 11.9 GB existed.

### Matched group count

| cohort, k | MetaWrap2 default | best other MetaWrap2 arm | MAGNETO | Bin Chicken | random at the same k |
|---|---:|---:|---:|---:|---|
| simulated, k=4 | **131** | 130 | 128 / 118 | | 74-95 (5 seeds) |
| water, k=4 | **149** | 144 | 137 / 123 | | 103-110 (3 seeds) |
| water, k=7 | **147** | 134 | 118 / 104 | | 70-76 (3 seeds) |
| CAMI3 toy, k=10 | 213 | 178 | 212 / 214 | 216 | not run |
| gut, k=5 | **89** | 89 | 73 | | 50-52 (3 seeds) |
| gut, k=2 | 86 | 82 | 82 | 70 at 30 realised groups | 71-86 (4 seeds), the best level with ours |
| gut, k=4 | **81** | | 71 | 52 at 26 | 43 |
| gut, k=8 | **94** | | 67 | 46 at 35 | 36 |
| gut, k=16 | **73** | | 60 | 32 at 40 | 22 |
| water, k=2 | **150** | | 147 / 148 | 120 at 19 | 137 |
| water, k=8 | **140** | | 110 | 77 at 9, matched | 62 |
| water, k=16 | **138** | | 97 | 66 at 18, matched | 45 |

MAGNETO's two cells are its paper's distance and the Bray-Curtis its released code computes. On the
simulated cohort the designed optimum recovered 127 and the partition designed to trap an
abundance-weighted distance 117; the default returns the designed optimum itself, group for group,
so it reaches that partition rather than beating it, and is not caught by the trap. On CAMI3 toy the
top five arms are one partition four of those methods agree on, and the real margin there is against
the arms that searched at the same group count (178 and 153) and against coarser partitions. The two
fixed ends bound each cohort instead of competing in it: one assembly per sample recovers 59
(simulated), 56 (water), 193 (CAMI3 toy) and 22 (gut), and pooling everything 120 at 78.8 GB, 162 at
73.1 GB and 87 at 80.4 GB.

**The k by method grid is complete, 54 of 54 cells over three cohorts, and it carries a result the
per-cell margins do not.** Over a factor of 8 in group count the shipped grouper holds 150, 149, 140
and 138 clean MAGs on the water cohort, 8% off its own best, while MAGNETO falls 148, 137, 110 and 97
and a random partition at the same counts falls 137, 94, 62 and 45, 34% and 67% off theirs. So the
yield of this grouping is nearly flat in the number of assemblies you pay for and both comparators
degrade steeply in it, which would hold even if every single matched cell were a tie. On the gut
cohort the same ordering holds less cleanly, 86, 81, 94 and 73 against 82, 71, 67 and 60 and against
83, 43, 36 and 22, non-monotonic because that cohort's best arm is at 8 groups. Bin Chicken selects a
group size rather than a group count, so only 2 of the 8 cells it was asked for across the two real
cohorts came back at the count requested; the rest are reported at the count they returned.

**One band of the water cohort's memory frontier runs against this software, and it is a measurement
of a memory ceiling rather than of a grouping.** Every arm of this work below 25.34 GB on that cohort
is capped on group size instead of grouped freely, and in that band MAGNETO's 16-group arm leads a
capped arm by 11 MAGs, 97 against 86 at 22.5 GB, with four random partitions leading by 5 to 24.
Above the band this work leads by 2 to 16 MAGs at every budget MAGNETO reaches. Its own 16-group arm
is the most expensive arm it has there, 138 MAGs at 54.1 GB, so no cheaper uncapped arm is coming:
if you need to stay under about 25 GB on a cohort like this one, a coarser grouping is the cheaper
way to buy a MAG than capping group size is.

Grouping also returns purer bins where a gold standard can measure it, as a share of each arm's own
bins because the arms emit between 220 and 1,373 of them: on the simulated cohort at k = 4 the
content-aware arms are 13.0% to 14.8% chimeric and the random partitions 15.9% to 18.1%. Pooling
everything is the one arm that buys recovery with chimerism, and only the share shows it: it is the
most chimeric arm of that cohort at 19.5% of its bins while its 43 chimeric bins are the lowest raw
count of any arm, because it emits a fifth as many bins as one assembly per sample.

### The algorithm, and the measurement that forced each part

| step | choice | what forced it |
|---|---|---|
| sketch | FracMinHash, k=21, scaled=1000, abundance, min_abund=2 | 0.8-1.7 GB peak against Simka's 108.6 GB |
| regime test | rare content in ≥3 samples ≥ **0.05** | the search gains +19 (gut) and +9 to +31 (water) above this and **loses 30** below it (CAMI3 toy) |
| depth-limited branch | union search, cap 0.5n, **lopsided allowed** | the winners *are* lopsided: [23,22,2,2,1] on gut, [21,13,1,1] on water. A universal balance constraint would have cost both |
| occurrence-limited branch | balanced Ward at the knee, **no search** | CAMI3 toy went 120 → 213 by switching to a balanced [2×10] |
| distance | selected by the union-assemblable objective | no distance wins everywhere: the simulated cohort wants presence/absence (129 against 118), water wants abundance (144 against 132). The objective picks the measured winner on both |
| k, depth-limited branch | **user input**, the knee as fallback | the memory predictor needed to automate it is not accurate enough to ship (below) |
| binning in every arm | metaBAT2 | COMEBin added +2 and +5 genomes for roughly 100× the CPU and needs a GPU |

### Cost of the grouping decision itself

| cohort | MetaWrap2 CPU-h | MetaWrap2 peak RAM | MAGNETO CPU-h | MAGNETO peak RAM | MAGNETO temp disk |
|---|---:|---:|---:|---:|---:|
| simulated, 20 samples | 1.66 | **0.83 GB** | 2.93 | 108.6 GB | 71 GB |
| water, 36 samples | 1.32 | **1.65 GB** | | | |

The ratio matters less than what it does to the binding constraint: the co-assemblies these
groupings produce peak at 19.4 GB on the simulated cohort, so MetaWrap2's planning step is
negligible against the job it plans, while MAGNETO's Simka step needs 5.6× more memory than the
assembly itself. Choosing groups to make a co-assembly affordable is defeated if planning them is
the larger allocation. Against a whole arm the decision is about 1.7% of its CPU and 4% of its
memory; Simka's step is 560% of that memory.

The four cohorts' 119 arms cost 17,101 CPU-hours in total, 9,087 on the water cohort, 3,375 on
CAMI3 toy, 3,166 on the simulated cohort and 1,473 on the gut cohort, at 143.7 CPU-hours per arm and
a single-arm wall time of 3.1 to 97.0 hours. Within a cohort the CPU is roughly flat (the water
cohort's arms span 213 to 356 CPU-hours) because every arm assembles the same sequence, only
partitioned differently, while peak RSS spans 7.9 to 73.1 GB. That is why memory and not CPU is the
cost axis throughout this section.

### Read normalization before co-assembly

Four groups of one cohort, assembled from all reads, from digital normalization, and from a random
subsample at the same read count as the normalized set.

| group | all reads | diginorm | depth-matched subsample | CPU-h, all reads | CPU-h, diginorm |
|---|---:|---:|---:|---:|---:|
| 1 | 69 | 70 | | 22.0 | 15.3 |
| 2 | 60 | 60 | 51 | 21.4 | 16.6 |
| 3 | 70 | 72 | 55 | 19.9 | 17.4 |
| 4 | 73 | 73 | 57 | 17.9 | 15.5 |

Normalization is free rather than beneficial on quality (+0.75 genomes over four groups, inside the
noise floor) while saving about 20% of total CPU on about 25% of the reads **on this cohort**. That
CPU saving does not transfer, and the paragraphs after the table are the ones to plan from. The comparison the
feature rests on is the third column: against a random subsample at the same read count,
normalization is +14.0 genomes over the three groups where that control was sized correctly, so the
k-mer selectivity is doing the work and blind data reduction at that depth loses genomes. On the one
group where all four read-handling arms ran, the totals are 69 genomes at 22.0 CPU-hours from all
reads, 70 at 15.3 with digital normalization, 63 at 19.2 from a depth-matched random subsample and
66 at 52.1 with `bbnorm`, which is why `bbnorm` is excluded as strictly dominated. Nothing in
MetaWrap2 normalizes reads before co-assembly: this is a measurement, not a feature.

**On two real cohorts the CPU saving disappears, and memory is the benefit instead.** A later run
over 26 units of the 50-run gut cohort and the 36-sample water cohort, counting normalization plus
assembly because a filter that costs more than it saves is not a saving:

| treatment | genomes | mean total CPU | mean peak assembly RSS |
|---|---|---:|---:|
| this project's normalizer | 5 ties | +0% (-7% to +5%) | **-18%** (-43% to -3%) |
| digital normalization | 3 ties | **+18%** (+11% to +25%) | -12% |
| `bbnorm` | 4 ties | -35% | -48% |
| depth-matched random subsample | 4 ties, 1 worse | -19% | -23% |

Digital normalization saved 13% to 30% on the four designed-cohort groups above and costs 12% to 17% more
here. The likely reason is read length and depth: the gut cohort's quality-controlled reads are 44 bp
over groups of 2 to 25 samples, so there is far less over-abundant content to remove than in the
designed cohort's 5-sample groups of 2x150 bp reads.

What it does buy is assembly headroom, and how much depends strongly on the group. Six groups carry
a raw-read baseline beside this project's normalizer: peak assembly memory falls 43% on the largest
gut group, 25 samples, from 24.75 GB to 14.10, then 23%, 12% and 11% on three small gut groups,
8.6% on an 18-sample water group and 3% on another water group. Treat the saving as spanning **3%
to 43%** and as a property of the group rather than of the method; the mean of 18% is not a figure
to plan with.

**On large cohorts the sign is not settled, and the first complete one goes the other way.** A
second benchmark on larger co-assemblies has its first cohort finished, 10 samples with all five
arms scored identically: this project's normalizer returns **71** clean high-quality MAGs against
**61** from all the reads, +10 and two and a half times the noise floor, with `diginorm` +7,
`bbnorm` -9 and a depth-matched random subsample -9. That is the opposite direction from the 18-sample
water group below. Taken together the three regimes say the genome effect is **cohort-dependent in
sign** rather than a property of the normalizer: ties where a count cannot discriminate, a 21-MAG
loss on one group, a 10-MAG gain on another. One cohort of six is finished, so this is the first
data point of that study rather than its conclusion.

**It is not free, and the one group with the power to tell says so.** Five of the six groups tie
within the four-genome noise floor, scoring 2 to 36 clean MAGs where the floor swallows most of
what they could show. The sixth, an 18-sample group with 118 recoverable genomes, returns **118
clean high-quality MAGs from raw reads and 97 under this normalizer**, 21 fewer, 5.25 times the
floor, while saving 8.6% of assembly memory; `bbnorm` loses 30 on the same group and a
depth-matched random subsample 40. So the selectivity result holds wherever a count cannot
discriminate, and where one can, normalization costs genomes.

**Read those counts as differences between arms, never as this software's recovery on those
cohorts.** Each arm of that benchmark concatenates a group's samples into one read pair, so its
depth table has a single abundance column instead of one per sample, and differential coverage
across samples is the signal metaBAT2 and SemiBin2 mostly bin on. The same design on three CAMI2
cohorts returns 53 to 65 clean MAGs where a three-binner run on per-sample depth returns 73 to 88.
Every arm shares the design, so the comparison between them holds. **Gate this on memory pressure rather
than on CPU**: it is worth doing when a co-assembly would otherwise not fit, and not for the CPU.

**Where each method lands, over the five groups that pair against their own all-reads control**, by
the benchmark's own roll-up: this project's normalizer ties on genomes at 2% less CPU and 18% less
assembly memory; `diginorm` ties at **12% to 17% more** CPU and 14% less memory, two summations of
the same runs disagreeing on the magnitude and not on the sign; `bbnorm` ties at 25% less CPU and
43% less memory while destroying 18% to 47% of the assembled bases; and a depth-matched random
subsample is the only arm to lose genomes beyond the noise floor. So the case for normalizing is
memory, and `diginorm` is not a default.

**What the normalization step itself costs, over six larger cohorts** (24 runs of a second
benchmark, all four normalizers on each cohort's pooled reads; these are step costs and are
unaffected by that benchmark's depth design): this project's normalizer 4.5 to 9.2 CPU-hours,
`diginorm` 4.7 to 8.0, `bbnorm` **11.9 to 58.6**, and a depth-matched random subsample 0.3 to 0.6.
So `bbnorm` costs two to six times what the others do for the same step, which is the CPU it was
supposed to save. Its own peak is 66 GB against this project's 64 and `diginorm`'s 60, and all
three of those are declared ceilings rather than measurements, since each allocates its table up
front. Reads kept: 15 to 41% here, 23 to 73% for `diginorm`, 28 to 66% for `bbnorm`. That memory column was blank in the first roll-up because the scoring wrapper asked each
cost record for `peak_rss_gb` where the writer emits `max_rss_gb`; the measurement was there all
along and re-reading the files backfilled 26 rows without changing a single non-memory cell.

Two cautions on the memory figures. A normalizer's own peak is a declared ceiling rather than a
measurement, 32.01 GB against a 32 GB request, because the sketch is allocated up front. And
`bbnorm` overshoots its own `-Xmx32g`, peaking at 33.0 to 33.2 GB, so budget above that flag.

**Selectivity is what carries the quality claim, and it now holds on a real cohort too.** The one gut
group with enough genomes for the four-genome floor not to swallow the signal gives 36 clean MAGs
from all reads, 34 under this project's normalizer, a tie, and 24 under a random subsample of
comparable depth, 12 worse. Two independent cohorts now agree that selective thinning preserves
genomes where blind thinning of the same depth does not.

**Cite the right paper for any of this.** Three are routinely conflated: the algorithm preprint
(Brown et al., arXiv:1203.4802, with no journal version), the khmer counting paper (Zhang et al.,
*PLoS One* 9:e101271, 2014), which reports 33% of reads kept at C=20 and a soil metagenome falling
from 245 GB to 145 GB but evaluates assembly on a **single genome** and quantifies **memory, not
runtime**, and the soil application paper (Howe et al., *PNAS* 2014), which is the one that measured
the abundance question and found against filtering for abundant organisms: the unfiltered assembly
recovered significantly more of the highest-abundance references. The cost case rests on the second
and the abundance caveat on the third.

### Dereplication reverses the ranking

The arm order holds only after dereplication, and inverts before it. On the gut cohort a random
partition at k=5 has 116 clean high-quality bins where the annealed partition has 106; after one
dereplication pass the same two arms are 52 and 89. Random groups each see most of the cohort's
community and recover the same abundant organisms five times (352-373 bins collapsing to 116-130
clusters), while groups of similar samples each specialise (289-321 bins collapsing to 176-231). One
assembly per sample is the extreme, 375 bins into 62 clusters, a duplication ratio of 10.0. Any
comparison of grouping strategies read off raw bin counts, assembled base pairs or N50 reaches the
opposite conclusion from the dereplicated one. Dereplication clusters counted irrespective of
quality mislead the same way: pooling all 36 water samples returns 456 clusters and 162 clean
high-quality MAGs.

### Registered arm

`[sample_grouping]` in `benchmarks/configurations.toml` compares the shipped groupers:
`anneal` (the default), `linkage_k5` and `budget`, on the same reads with the same memory grant.
Its metrics are truth-free (`union_assemblable_kmers`, `max_group_kmers`, `grouping_groups`,
`grouping_redundancy`), because there is no gold-standard grouping for a real cohort and scoring an
arm on MAG counts means assembling, binning and dereplicating it. The MAG counts above were
measured outside the registry.

### What these cohorts cannot answer

- **The 0.05 regime threshold is fitted on four cohorts with exactly one boundary case** (water at
  8.2%, where the search wins, and CAMI3 toy at 3.4%, where it loses). All three headroom statistics
  separate the two groups in the same direction, so the split is not fragile in kind, but its
  location between 3.4% and 8.2% is not established. It is a measured heuristic, not a calibrated
  constant.
- **k is not chosen automatically in the depth-limited branch.** Peak memory predicted from distinct
  k-mer count, calibrated per cohort on that cohort's own single-sample arm, underestimates by 14%
  to 27% on the water cohort and by 73% to 83% on the simulated one, and the implied k-mers per
  gigabyte differs about sixfold between cohorts while holding to within 8% to 23% inside one. A
  default that silently returned a full co-assembly when the user asked for a 20 GB ceiling would be
  worse than no feature.
- **The gut cohort carries real confounds.** 21 of its 50 runs are 44 bp and the 50 runs come from
  18 donors, so absolute counts there are depressed and "which samples are similar" is partly "same
  donor", a structure that makes the clustering task easier rather than harder. MAGNETO's own
  silhouette picks k=18 there, exactly the donor count, and recovers 58. Use that cohort for
  matched-k and matched-memory relative comparison only.
- **Two of its blocks carry no evidence about any method.** At k=2 a random partition leads every
  method (86 against 82 for both MetaWrap2 and MAGNETO), and Bin Chicken's 43 MAGs measure a
  read-length precondition rather than Bin Chicken: SingleM's marker window needs an open reading
  frame of ≥72 nt inside a single read, and the 21 runs at 44 bp yielded no windows at all. On the
  water cohort, where its reads are long enough, its arms recover 66 to 86 clean MAGs, which
  overlaps the random controls at 7 groups (70 to 76), while at matched memory MetaWrap2's arms lead
  them by 5 to 11. Both facts stand together.
- **Binning is metaBAT2 alone in every arm and refinement does not run**, so every count here is
  lower than a `--preset default` or `deep` run of the same cohort would give.
- One run per arm, except where a seed count is given.

## 5. Binning

Gold-assembly arms (long, clean contigs), every count after refinement.

![Binner sets](figures/binner_sets.png)

The figure has fourteen arms; MetaWrap1's trio ranks in the middle. `deep` recovers 1.55× the clean MAGs of `default`
here and 1.13× end to end (§2).

![Single binners](figures/binners_alone.png)

Against the truth table, all three learned binners (VAMB 0.82, SemiBin2 0.78, COMEBin 0.77 F1)
score above all three of MetaWrap1's (CONCOCT 0.72, metaBAT2 0.64, MaxBin2 0.43). CONCOCT is
third and costs more than all others combined, so it is opt-in.

### `--preset`

![Presets](figures/presets.png)

| tier | binners | clean MAGs, end to end | clean MAGs, gold assembly | extra install |
|---|---|---|---|---|
| `default` | metaBAT2 + SemiBin2 | **53** | 114 | `install-env learned` |
| `deep` | metaBAT2 + SemiBin2 + COMEBin | **60** | **177** | `install-env learned` |

- In `default`, metaBAT2 reuses SemiBin2's depth table and costs ~1.3 CPU-hours. On the gold assembly
  the pair gives 114 clean MAGs against SemiBin2's own 116.
- A preset never overrides a binner named explicitly.
- `metawrap2-learned` holds SemiBin2, VAMB and COMEBin with a CUDA-capable pytorch, serving both
  `--device cpu` and `--device cuda`.

### Binner combinations

Each clean high-quality gold-assembly bin was assigned to the reference genome owning most of its
sequence, and unions were taken over pairs and trios.

| binner | clean MAGs | genomes recovered | of those, found by nothing else |
|---|---|---|---|
| COMEBin | 176 | 176 | **39** |
| SemiBin2 | 116 | 116 | 4 |
| VAMB | 80 | 80 | 0 |
| metaBAT2 | 35 | 35 | 0 |
| MaxBin2 | 33 | 33 | 1 |
| CONCOCT | 28 | 28 | 0 |

COMEBin finds most of what the others find. The best pair is COMEBin + SemiBin2 at 181 genomes. The
best trio is COMEBin + SemiBin2 + MaxBin2 (182); COMEBin + SemiBin2 + metaBAT2 reaches 181.

`deep` uses the trio with metaBAT2, one genome short of the best trio. Of the trios within one genome
of the best it is cheaper by an order of magnitude: metaBAT2 costs ~1.5 CPU-hours, against VAMB's 4.9 CPU-hours on a GPU (0.29 hours of wall time), MaxBin2's 24.5 CPU-hours and CONCOCT's
238. It covers three algorithm families: contrastive (COMEBin), self-supervised (SemiBin2) and
composition-plus-coverage (metaBAT2).

The union of 182 assumes refinement picks the right version of every bin. Whether COMEBin's 39 unique
genomes generalise is untested beyond this dataset.

### `--device`

![GPU arms](figures/gpu_arms.png)

One switch covers all three learned binners; `auto` asks each environment whether torch sees a
device. The default `cpu` gives the same MAGs on any hardware. On a GPU, COMEBin's run on the gold
assembly took 39.6 CPU-hours and 66 minutes of wall time. COMEBin also finishes on CPU, at about
33x the GPU's cost per epoch on the one machine where both were run: a 10-sample CAMI2 cohort
completed training by COMEBin's own stopping rule at epoch 107 of a 200 ceiling and delivered 179
bins for 1,791 CPU-hours and 25.3 wall-hours. That is the cost of a finished CPU run, measured, and
it is why the default preset does not include this binner (§3).

Run GPU arms with `metawrap2 --gpu-strict benchmark ...` or `[limits] gpu_strict = true`. A step that
shares a card has an inflated wall time and a GPU trace that covers both jobs, so its own GPU cost
cannot be recovered. With `--gpu-strict` the step refuses to start on a busy card.

VAMB refuses to start on the gold assembly because it contains 20 records with no A, C, G, T or U
(masked reference genomes, 28.9 Mbp, the largest 6.6 Mbp). metaBAT2, MaxBin2 and CONCOCT accept such
contigs and cannot place them. `binning` and `coverage` drop them.

## 6. Coverage estimation

MetaWrap2 computes its own depth table with the algorithm of `jgi_summarize_bam_contig_depths`;
means agree with jgi at Pearson 0.9992 across all 210,632 CAMI2 contigs. The invalid MaxBin2 depths
from jgi (§10) were found by comparing two runs of the C++ binary against it.

![Identity floor](figures/identity_sweep.png)

jgi discards reads below 97% alignment identity. On this strain-rich data a 90% floor gives more
complete, purer and less chimeric bins: 47 clean MAGs against 35. AMBER purity and GUNC show no sign of
strains merged through reads from related genomes. The default is 90, the only parameter that differs from jgi;
`--min-identity 97` reproduces a jgi (and MetaWrap1) table. Measured on one dataset with one binner.

![Coverage fidelity](figures/coverage_fidelity.png)

Per contig, CoverM reports 2× bwa's depth because it applies no identity filter, so it cannot
directly replace the depth table.

## 7. Refinement

![Refinement savings](figures/refinement_savings.png)

The default consolidator up to 2.1.5, MetaWrap1's method (`--mw1-refinement` from 2.1.6), hybridises
every combination of its input bin sets and runs CheckM to choose which version of each bin to keep:
2ⁿ−1 CheckM runs. The measurements in this section before [Consolidators](#consolidators) are of
that method. Two kinds of call are skipped without changing any result:

- Bins already scored, identified by a hash of their sorted contig ids: a third of the calls.
- Bins outside 200 kb–20 Mb, which cannot be ≥70%-complete genomes. CheckM's cost scales with bases,
  and metaBAT2's unbinnable remainder reaches 159 Mb. `--score-everything` disables this filter.

GUNC runs on every final bin set by default. On one arm, 4 of 60 final bins pass CheckM at 70/10 and are chimeric by GUNC; the two input
bin sets were 12.0% and 36.0% chimeric and the consolidated set 6.7%. GUNC annotates bins and does
not drop them. `--skip-gunc` opts out, along with its 6.7 GB database.

`--consolidator dastool` scores input bins once on single-copy genes instead of running CheckM on every
combination. On one sample, the MetaWrap1 method keeps 13 MAGs for 4.52 CPU-hours and DAS Tool keeps
10 for 0.62.

`--consolidator strict-refiner`, the default in 2.1.6, adds unions and differences of overlapping
input bins to the intersections and keeps a derived bin only if it outscores the original bins and
intersections it would block (see [Consolidators](#consolidators)).

`--consolidator refiner` is the default from this version. It selects from the same candidate pool
without a completeness gate; the measurement that moved the default, and the caveats on it, are in
[The refiner](#the-refiner). No arm in [Consolidators](#consolidators)
below is that method, so every number in this section describes a method that is not the
default. The `consolidator` comparison now has an arm for each so the two can be measured against
one gold standard.

### Consolidators

Seven consolidation arms, each given the same input: the metaBAT2, SemiBin2 and COMEBin bin sets
of `--preset deep` and the assembly they came from. The arms here share one bin set made from a gold
assembly, which isolates the consolidation step; the five pipelines in §3 each assemble and bin for
themselves, which measures a whole pipeline. Results from the two designs are not compared with each
other. Input bins outside 200 kb–20 Mb were removed
for every arm, the window `bin_refinement` applies internally. For the clean HQ tables, arms with
quality thresholds ran at `-c 70 -x 10` or its equivalent; DAS Tool and MAGScoT kept their own
scoring defaults. Every arm with thresholds was also run at 90/5 for the near-complete table.

| arm | tool |
|---|---|
| MetaWrap2 | MetaWrap2 `bin_refinement --consolidator strict-refiner`, the default in 2.1.6: intersections, unions and differences over cliques of overlapping bins, lookahead guard, contamination weight 5, CheckM2. Not the current default; see [The refiner](#the-refiner) |
| MetaWrap1 | MetaWrap1 `bin_refinement` (CheckM 1.0.18) |
| `--consolidator dastool` | MetaWrap2 `bin_refinement --consolidator dastool` |
| DAS Tool | DAS Tool 1.1.7 |
| Binette | Binette 1.2.1 |
| MAGScoT | MAGScoT (commit 0b561ef) |
| UniteM | UniteM 1.2.6, greedy |

Datasets: the pooled gold assemblies of CAMI2 gastrointestinal, oral and skin and of the CAMI3 toy
dataset (§2.4), one deeply sequenced Hadza gut sample (ERR7745335, published assembly) and a
three-sample faecal-transplant series (PRJNA701961, one MEGAHIT co-assembly). Every arm's output
was rescored with the same CheckM2, GUNC and MIMAG tagging; no tool's own scores are used. Cost is
CPU-hours of the whole path from bin sets and assembly to the final set, including each tool's own
gene prediction and marker search. Arms ran at the same time on one large shared server, so wall
time is not compared. One run per arm.

The MetaWrap2 arm ran the algorithm as a standalone implementation, scored with CheckM2, before it
was moved into `bin_refinement`. The `--consolidator dastool` arm ran development code based on
2.1.3 (see the end of this section). Binette orders equally scored candidates by a key that depends
on the Python hash seed (`PYTHONHASHSEED`), so its counts are one draw each; in three runs on the
same input its candidate pool had the same size and the labels of one or two candidates changed.

![Clean MAGs and chimeric bins per consolidator](figures/consolidators_clean_hq.png)

Clean HQ MAGs:

| | CAMI2 gastrointestinal | CAMI2 oral | CAMI2 skin | CAMI3 toy | Hadza | faecal transplant |
|---|---:|---:|---:|---:|---:|---:|
| MetaWrap2 | 190 | 292 | 255 | 267 | 267 | 115 |
| MetaWrap1 | 191 | 286 | 255 | 260 | 230 | 99 |
| `--consolidator dastool` | 184 | 267 | 229 | 225 | 169 | 73 |
| DAS Tool | 185 | 269 | 231 | 226 | 180 | 73 |
| Binette | 187 | 291 | 257 | 255 | 260 | 104 |
| MAGScoT | 191 | 279 | 244 | 249 | 240 | 101 |
| UniteM | 189 | 280 | 247 | 237 | 243 | 106 |

Clean VHQ MAGs (≥90% complete, ≤5% contaminated, passes GUNC) in the same 70/10 runs; the
near-complete table further down uses runs at 90/5:

| | CAMI2 gastrointestinal | CAMI2 oral | CAMI2 skin | CAMI3 toy | Hadza | faecal transplant |
|---|---:|---:|---:|---:|---:|---:|
| MetaWrap2 | 170 | 242 | 189 | 230 | 143 | 61 |
| MetaWrap1 | 172 | 239 | 189 | 222 | 132 | 51 |
| `--consolidator dastool` | 165 | 230 | 178 | 191 | 115 | 48 |
| DAS Tool | 165 | 230 | 178 | 191 | 118 | 48 |
| Binette | 172 | 242 | 196 | 225 | 155 | 62 |
| MAGScoT | 172 | 241 | 187 | 219 | 140 | 56 |
| UniteM | 170 | 237 | 185 | 201 | 133 | 55 |

CPU-hours:

| | CAMI2 gastrointestinal | CAMI2 oral | CAMI2 skin | CAMI3 toy | Hadza | faecal transplant |
|---|---:|---:|---:|---:|---:|---:|
| MetaWrap2 | 26.7 | 46.6 | 51.7 | | | |
| MetaWrap1 | 48.6 | 69.9 | 72.9 | 82.3 | 21.8 | 18.5 |
| `--consolidator dastool` | 8.0 | 12.7 | 12.2 | 15.5 | 6.1 | 2.7 |
| DAS Tool | 1.4 | 2.5 | 2.4 | 6.0 | 2.3 | 0.9 |
| Binette | 2.2 | 3.0 | 3.1 | 4.5 | 2.8 | 1.4 |
| MAGScoT | 1.5 | 2.3 | 2.2 | 5.3 | 2.2 | 0.9 |
| UniteM | 4.7 | 6.7 | 6.9 | 10.9 | 5.8 | 2.6 |

A blank cell was not measured cleanly: on those datasets the MetaWrap2 arm reused CheckM2 scores of
candidates that an earlier development arm on the same bin sets had scored. On CAMI2 it scored
2,177, 6,588 and 6,289 candidates for 26.7, 46.6 and 51.7 CPU-hours, with a peak memory of
15-16 GB. That is less than MetaWrap1 (48.6, 69.9 and 72.9) and 12-17x Binette (2.2-3.1).
CheckM2 predicts genes and runs DIAMOND on each candidate bin separately, so a contig shared by many
candidates is processed many times. Binette predicts genes and runs DIAMOND once over the assembly,
builds each candidate's CheckM2 features by summing per-contig counts and runs the CheckM2 models
in process; in a wall-time comparison on the faecal-transplant series this was about 17 times
faster per candidate. The 90/5 run of MetaWrap2 scores the same candidates as the 70/10 run.

Final bins, and of those the bins that fail GUNC:

| | CAMI2 gastrointestinal | CAMI2 oral | CAMI2 skin | CAMI3 toy | Hadza | faecal transplant |
|---|---:|---:|---:|---:|---:|---:|
| MetaWrap2 | 194 / 4 | 297 / 5 | 270 / 15 | 280 / 13 | 277 / 10 | 123 / 8 |
| MetaWrap1 | 197 / 4 | 299 / 6 | 272 / 10 | 277 / 14 | 251 / 10 | 114 / 8 |
| `--consolidator dastool` | 193 / 7 | 281 / 10 | 249 / 18 | 266 / 39 | 183 / 9 | 83 / 9 |
| DAS Tool | 208 / 7 | 336 / 14 | 288 / 20 | 336 / 47 | 241 / 16 | 102 / 17 |
| Binette | 193 / 6 | 301 / 10 | 277 / 19 | 279 / 24 | 281 / 19 | 120 / 16 |
| MAGScoT | 206 / 5 | 368 / 24 | 319 / 29 | 319 / 29 | 332 / 32 | 138 / 23 |
| UniteM | 235 / 10 | 568 / 66 | 389 / 39 | 451 / 82 | 550 / 76 | 200 / 45 |

The same as a share of final bins failing GUNC:

| | CAMI2 gastrointestinal | CAMI2 oral | CAMI2 skin | CAMI3 toy | Hadza | faecal transplant |
|---|---:|---:|---:|---:|---:|---:|
| MetaWrap2 | 2.1% | 1.7% | 5.6% | 4.6% | 3.6% | 6.5% |
| MetaWrap1 | 2.0% | 2.0% | 3.7% | 5.1% | 4.0% | 7.0% |
| `--consolidator dastool` | 3.6% | 3.6% | 7.2% | 14.7% | 4.9% | 10.8% |
| DAS Tool | 3.4% | 4.2% | 6.9% | 14.0% | 6.6% | 16.7% |
| Binette | 3.1% | 3.3% | 6.9% | 8.6% | 6.8% | 13.3% |
| MAGScoT | 2.4% | 6.5% | 9.1% | 9.1% | 9.6% | 16.7% |
| UniteM | 4.3% | 11.6% | 10.0% | 18.2% | 13.8% | 22.5% |

In these 70/10 runs MetaWrap2 has a lower share of bins failing GUNC than Binette, MAGScoT, UniteM
and DAS Tool on every dataset, and the lowest of all seven arms on CAMI2 oral, CAMI3 toy, Hadza and
the faecal-transplant series. MetaWrap1 is lower on CAMI2 gastrointestinal (2.0% against
2.1%) and skin (3.7% against 5.6%). MAGScoT here ran at its own default thresholds; a MAGScoT run
at 70/10 had 4.5% failing on Hadza (10 of 221), against 3.6% for MetaWrap2. At 90/5 MAGScoT is
cleaner on two CAMI2 datasets (see the near-complete table below).

Mean rank by clean HQ MAGs over the six datasets (1 is best; tied arms share the better rank).
The per-dataset ranks are in the column order of the tables above:

| arm | mean rank | ranks per dataset |
|---|---:|---|
| MetaWrap2 | 1.50 | 3, 1, 2, 1, 1, 1 |
| Binette | 2.67 | 5, 2, 1, 3, 2, 3 |
| MetaWrap1 | 3.00 | 1, 3, 2, 2, 5, 5 |
| UniteM | 3.67 | 4, 4, 4, 5, 3, 2 |
| MAGScoT | 3.83 | 1, 5, 5, 4, 4, 4 |
| DAS Tool | 6.00 | 6, 6, 6, 6, 6, 6 |
| `--consolidator dastool` | 6.83 | 7, 7, 7, 7, 7, 6 |

Head to head on clean HQ MAGs, MetaWrap2's wins-losses-ties over six datasets:

| against | MetaWrap2 |
|---|---|
| MetaWrap1 | 4-1-1 |
| Binette | 5-1-0 |
| MAGScoT | 5-1-0 |
| UniteM | 6-0-0 |
| DAS Tool | 6-0-0 |
| `--consolidator dastool` | 6-0-0 |

**MetaWrap2.** On the two real datasets it recovered more clean HQ MAGs than any other arm: 267 on
Hadza against 260 for Binette and 230 for MetaWrap1, and 115 on the faecal-transplant series
against 106 for UniteM and 99 for MetaWrap1. It also recovered the most on CAMI2 oral (292)
and CAMI3 toy (267). It was second on CAMI2 skin (255 against 257 for Binette) and third on
gastrointestinal (190 against 191 for MetaWrap1 and MAGScoT). Binette has the most clean VHQ
MAGs in the 70/10 runs on Hadza (155) and CAMI2 skin (196).

Unions and differences, measured by turning them off (intersections only, the same selection and
weight 5):

| | CAMI2 gastrointestinal | CAMI2 oral | CAMI2 skin | CAMI3 toy | Hadza | faecal transplant |
|---|---:|---:|---:|---:|---:|---:|
| MetaWrap2 | 190 | 292 | 255 | 267 | 267 | 115 |
| intersections only | 188 | 289 | 254 | 267 | 258 | 111 |
| difference | +2 | +3 | +1 | 0 | +9 | +4 |

The lookahead guard and iterating the candidate building over several rounds were tested during
development; the guard ships and iteration does not.

**Near-complete MAGs.** `-c`/`-x` are the target a consolidator selects for, so a near-complete
count read off a 70/10 run measures a target the tool was not given. Every tool was therefore run
again at 90/5 in its own units (`-c 90 -x 5`; Binette `--min_completeness 90
--max_contamination 5`; UniteM `-x 90 -y 5`; MAGScoT `-t 0.9 --max_cont 0.05`) and scored for clean
VHQ MAGs. MAGScoT was also run at 70/10 (`-t 0.7 --max_cont 0.10`), so it has three runs. Each cell
below is the better of that tool's runs, and the run is given. The MetaWrap2 row is its 90/5 run.

| clean VHQ MAGs | CAMI2 gastrointestinal | CAMI2 oral | CAMI2 skin | CAMI3 toy | Hadza | faecal transplant |
|---|---:|---:|---:|---:|---:|---:|
| MetaWrap2, 90/5 | 173 | 247 | 193 | 233 | 153 | 63 |
| MetaWrap1, 70/10 [b] | 172 | 239 | 189 | 222 | 132 | 51 |
| `--consolidator dastool`, 70/10 [b] | 165 | 230 | 178 | 191 | 115 | 48 |
| DAS Tool [a] | 165 | 230 | 178 | 191 | 118 | 48 |
| Binette | 173 (90/5) | 242 (90/5) | 196 (70/10) | 226 (90/5) | 155 (70/10) | 62 (70/10) |
| MAGScoT [b] | 172 (defaults) | 241 (defaults) | 190 (70/10) | 220 (70/10) | 140 (defaults) | 56 (defaults) |
| UniteM | 170 (90/5) | 237 (90/5) | 185 (90/5) | 201 (90/5) | 133 (90/5) | 55 (70/10) |

- [a] DAS Tool has no completeness or contamination threshold, so its one run is in both tables.
- [b] A run at a looser target recovered more clean VHQ MAGs than the 90/5 run. For MAGScoT and
  UniteM the thresholds are a hard filter applied to the selected bins, not a selection target, so
  a stricter threshold removes genomes instead of choosing different versions of them: MAGScoT at
  90/5 kept 30 clean VHQ MAGs on the faecal-transplant series against 56 at its defaults. UniteM's
  two runs gave the same bin counts on every dataset.

MetaWrap2 recovered the most clean VHQ MAGs on the faecal-transplant series (63 against 62 for
Binette), CAMI3 toy (233 against 226) and CAMI2 oral (247 against 242), tied with Binette on CAMI2
gastrointestinal (173), and was second on Hadza (153 against 155 for Binette) and CAMI2 skin (193
against 196). Against its own 70/10 run it gained on every dataset: 143 to 153 on Hadza, 61 to 63
on the faecal-transplant series, 242 to 247 on oral, 170 to 173 on gastrointestinal, 189 to 193 on
skin and 230 to 233 on CAMI3 toy.

Share of final bins failing GUNC in the 90/5 runs:

| | CAMI2 gastrointestinal | CAMI2 oral | CAMI2 skin | CAMI3 toy | Hadza | faecal transplant |
|---|---:|---:|---:|---:|---:|---:|
| MetaWrap2 | 1.7% (3 / 176) | 1.6% (4 / 251) | 4.9% (10 / 203) | 4.5% (11 / 244) | 1.3% (2 / 155) | 6.0% (4 / 67) |
| MetaWrap1 | 1.7% (3 / 180) | 2.4% (6 / 254) | 3.8% (8 / 212) | 4.8% (12 / 251) | 3.2% (5 / 155) | 7.9% (5 / 63) |
| Binette | 2.8% (5 / 178) | 3.2% (8 / 251) | 4.9% (10 / 204) | 8.1% (20 / 247) | 4.4% (7 / 159) | 10.1% (7 / 69) |
| MAGScoT | 0.6% (1 / 168) | 2.5% (6 / 240) | 2.6% (5 / 192) | 5.4% (11 / 203) | 2.2% (2 / 93) | 15.0% (6 / 40) |
| UniteM | 4.3% (10 / 235) | 11.6% (66 / 568) | 10.0% (39 / 389) | 18.2% (82 / 451) | 13.8% (76 / 550) | 23.0% (46 / 200) |

At 90/5 MAGScoT's runs on CAMI2 gastrointestinal (0.6% against 1.7%) and skin (2.6% against 4.9%)
have a lower share failing GUNC than MetaWrap2, at comparable bin counts (168 against 176, 192
against 203); MetaWrap2 recovers 11 and 15 more clean VHQ MAGs there (173 against 162, 193 against
178). MetaWrap1's 90/5 run is also lower on CAMI2 skin (3.8%).

**MetaWrap1's method is subtractive.** Binning_refiner keeps a contig in a hybrid set only when
every input set it combines has the contig in a bin, and groups contigs by the bins they share, so
every candidate is an input bin or an intersection of input bins. On all six datasets every final
bin of MetaWrap1 is a subset of one input bin, and none holds a contig that no input bin had
(between 85 and 226 final bins per dataset are an input bin unchanged). No final bin can hold more
of a genome than the input bin it came from. Binette and MetaWrap2 also build unions, which can
hold more of a genome than any one input bin.

**MAGScoT and UniteM** return more bins than MetaWrap2 and Binette on every dataset, and more of
their bins fail GUNC: on CAMI3 toy 29 (MAGScoT) and 82 (UniteM), against 13 for MetaWrap2. Neither
recovers more clean HQ MAGs than MetaWrap2 on any dataset except MAGScoT on CAMI2
gastrointestinal (191 against 190).

**`--consolidator dastool`** costs 2.6–5.5x the CPU-hours of DAS Tool run on its own (2.57x on
CAMI3 toy, 5.55x on CAMI2 gastrointestinal). MetaWrap2 skips hybridisation and the per-set CheckM
runs for this consolidator, but prepares the inputs and scores the consolidated set with CheckM,
here CheckM1 on the full tree (peak memory 36.8–37.4 GB). It recovered as many or fewer clean HQ
MAGs than DAS Tool alone on every dataset: 169 against 180 on Hadza, 73 against 73 on the
faecal-transplant series, and 1 or 2 fewer on CAMI.

The `--consolidator dastool` arm ran development code based on 2.1.3, whose default scorer was
CheckM1 on the full genome tree; in this release that is `--checkm1 --full-tree`, and `--checkm1`
alone uses the reduced tree.

### Near-threshold margin

`--near-threshold-margin C,X` at `-c 90 -x 5` on the same gold-assembly bin sets, scored against
the contig-to-genome truth rather than against CheckM2, because the question is whether the extra
bins are real. A *genome* column counts distinct truth genomes recovered as a clean bin, so two
bins of one organism count once; *dirty bins* counts bins in which a genome other than the dominant
one holds more than 10% of the assigned base pairs; *ceiling* is how many genomes are truly
near-complete anywhere in the input bin sets, the most any selection rule could deliver.

| dataset | margin | bins | NC genomes | HQ genomes | dirty bins | ceiling |
|---|---|---:|---:|---:|---:|---:|
| CAMI2 gastrointestinal | none | 176 | 163 | 172 | 4 | 180 |
| | `10,0` | 186 | 165 | 179 | 7 | 180 |
| | `0,5` | 178 | 165 | 174 | 4 | 180 |
| | `10,5` | 188 | 167 | 181 | 7 | 180 |
| CAMI2 oral | none | 251 | 233 | 239 | 12 | 261 |
| | `10,0` | 265 | 234 | 251 | 14 | 261 |
| CAMI2 skin | none | 204 | 183 | 193 | 11 | 189 |
| | `10,0` | 243 | 184 | 226 | 16 | 189 |
| | `10,5` | 255 | 184 | 234 | 20 | 189 |
| CAMI3 toy | none | 244 | 51 | 53 | 191 | 167 |
| | `10,0` | 257 | 52 | 58 | 198 | 167 |
| | `10,5` | 272 | 53 | 61 | 210 | 167 |

What the flag buys is bins that are genuinely high-quality (+7, +12, +33 and +5 HQ genomes at
`10,0`) and very little at the near-complete tier it was asked about (+2, +1, +1 and +1). Widening
the contamination side as well adds 2, 12 and 15 more bins on the three datasets where both ran,
for +2, 0 and +1 near-complete genomes and 0, +4 and +12 more genuinely dirty bins, which is why
`10,0` is the recommendation: the contamination CheckM2 under-reports is the contamination it cannot
see, so a contamination margin spends the gate on bins the estimator was wrong about in the
unhelpful direction, and it costs most on the strain-rich dataset where that error is largest. For
the same reason no
contamination term was added to the candidate ranking: measured per bin against the truth, CheckM2's
contamination is near-random (§11) and GUNC's pass/fail catches a minority of real chimerism, so
ranking harder on either would be ranking on noise.

**The requested tier is unchanged, and that was tested rather than assumed.** On 5 of 6 datasets the
tier-0 bins of a margin run are identical by content to the bins of the same run without the margin.
On the sixth the tier-0 count is identical (251 against 251) and two bins differ by a few contigs.
That is inside the consolidator's own run-to-run variation: over 14 cold repeat comparisons with
identical inputs, flags and build, the bin count was identical every time and the content differed
by one or two bins in 6 of them, on the larger, strain-richer datasets. Comparing two separate runs therefore cannot test the guarantee
on that dataset; the invariant is a property of one invocation's tiering, and the unit tests assert
it inside a single run.

### The refiner

**This is the default consolidator from this version**, at the setting that does not ship
redundancy: `--consolidator refiner` with `--max-recall` off. The method gated on `-c`/`-x`
that was the default in 2.1.6 is unchanged and still selectable as `--consolidator strict-refiner`.
The measurement below is the whole reason for the change, so read the claim and the three caveats
under the table together.

**Every refiner arm here ran with the method's own 50% contamination ceiling alone**, which is how
the method was built and swept. The shipped default applies the stricter of `-x` and that ceiling, so
a run at a strict `-x` (the 90/5 and 70/10 a MAG analysis asks for) delivers fewer bins than these
rows. The rows are measurements and are not restated: read them as the method's recall at its own
ceiling, and expect a 90/5 run to deliver a subset of what the `refiner` row counts.

The refiner is a second selection method over the same candidate pool, measured on the same
inputs as the arms above: the metaBAT2, SemiBin2 and COMEBin bin sets of one `deep` run per CAMI
cohort. Counts are **distinct genomes recovered**, so a genome recovered twice counts once, with the
bin count beside them, because a method that gains genomes by emitting more bins has not
consolidated anything. NC is 90% complete / 5% contaminated, HQ is 70/10.

Every arm in this table was scored in one AMBER 2.0.7 run per cohort against one gold standard built
here from the substrate's own contig-to-genome truth, so completeness is assembly-relative. **That
is a different denominator from the AMBER numbers in the table above**, which pad each genome to its
CAMI reference size, so the two tables are never merged and no cell of one is compared with a cell
of the other.

| cohort | arm | bins | genomes NC/HQ | bins NC/HQ | bins per NC genome |
|---|---|---:|---|---|---:|
| CAMI2 gastrointestinal | refiner, `--max-recall` | 440 | 190 / 204 | 249 / 302 | 2.3x |
| | **refiner (the default)** | 265 | 183 / 204 | 183 / 204 | 1.4x |
| | MAGScoT | 206 | 181 / 193 | 181 / 193 | 1.1x |
| | Binette | 208 | 180 / 193 | 180 / 193 | 1.2x |
| | input: COMEBin | 303 | 180 / 199 | 180 / 199 | 1.7x |
| | UniteM | 235 | 178 / 196 | 178 / 196 | 1.3x |
| | DAS Tool | 208 | 172 / 186 | 172 / 186 | 1.2x |
| | input: SemiBin2 | 249 | 129 / 152 | 129 / 152 | 1.9x |
| | input: metaBAT2 | 169 | 86 / 106 | 86 / 106 | 2.0x |
| CAMI2 oral | refiner, `--max-recall` | 838 | 291 / 328 | 328 / 403 | 2.9x |
| | **refiner (the default)** | 623 | 284 / 322 | 284 / 322 | 2.2x |
| | UniteM | 568 | 277 / 314 | 277 / 314 | 2.1x |
| | input: COMEBin | 846 | 276 / 305 | 276 / 305 | 3.1x |
| | Binette | 385 | 275 / 310 | 275 / 310 | 1.4x |
| | MAGScoT | 368 | 265 / 286 | 265 / 286 | 1.4x |
| | DAS Tool | 336 | 262 / 279 | 262 / 279 | 1.3x |
| | input: SemiBin2 | 555 | 141 / 189 | 141 / 189 | 3.9x |
| | input: metaBAT2 | 241 | 95 / 122 | 95 / 122 | 2.5x |
| CAMI2 skin | refiner, `--max-recall` | 879 | 237 / 270 | 311 / 414 | 3.7x |
| | Binette | 327 | 228 / 267 | 228 / 267 | 1.4x |
| | MAGScoT | 318 | 227 / 256 | 227 / 256 | 1.4x |
| | **refiner (the default)** | 577 | 227 / 274 | 227 / 274 | 2.5x |
| | UniteM | 389 | 225 / 264 | 225 / 264 | 1.7x |
| | DAS Tool | 288 | 221 / 240 | 221 / 240 | 1.3x |
| | input: COMEBin | 717 | 209 / 257 | 209 / 257 | 3.4x |
| | input: SemiBin2 | 512 | 144 / 193 | 144 / 193 | 3.6x |
| | input: metaBAT2 | 254 | 84 / 123 | 84 / 123 | 3.0x |
| CAMI3 toy | refiner, `--max-recall` | 1278 | 265 / 316 | 459 / 623 | 4.8x |
| | **refiner (the default)** | 905 | 254 / 317 | 254 / 317 | 3.6x |
| | input: COMEBin | 1171 | 251 / 296 | 251 / 296 | 4.7x |
| | Binette | 311 | 240 / 282 | 240 / 282 | 1.3x |
| | UniteM | 432 | 238 / 311 | 238 / 311 | 1.8x |
| | MAGScoT | 309 | 235 / 273 | 235 / 273 | 1.3x |
| | DAS Tool | 316 | 211 / 266 | 211 / 266 | 1.5x |
| | input: SemiBin2 | 571 | 152 / 234 | 152 / 234 | 3.8x |
| | input: metaBAT2 | 426 | 142 / 190 | 142 / 190 | 3.0x |

**The defensible claim is narrower than "best everywhere".** Nine arms share this gold standard:
the two refiner settings, Binette, DAS Tool, MAGScoT, UniteM and the three input binners. Both
MAGScoT and UniteM first appeared to fail here and both failures were ours, not theirs: MAGScoT had
been handed a marker table built at hmmsearch's default reporting threshold where its documented
invocation uses `--cut_nc`, so surplus weak hits read as duplicated markers in its own scoring
function, and UniteM's profile step had been killed partway through, leaving a directory the runner
treated as finished. Fixed, both reproduce their published bin counts, so they are measured arms
here rather than absent ones.

With them in, **`--max-recall` wins both tiers on all four cohorts, and the shipped default, with
it off, wins both tiers on three of four.** On CAMI2 skin it is one near-complete genome
behind Binette (227 against 228) and level with MAGScoT, while leading every arm at the
high-quality tier (274 against Binette's 267). That is the shape of the result for the
setting that ships.

The strict refiner (`--consolidator strict-refiner`) has a cell in this table on one cohort of
four: on CAMI3 toy it and MetaWrap1's method have now been scored through this same gold standard,
the refiner's 254 near-complete and 317 high-quality genomes against the strict refiner's 230 and
276 and MetaWrap1's 235 and 277. **On the other three cohorts the table still says only that this
method beats every competing tool it could be put through the same gold standard as.** The nine
cells that would complete it need those cohorts' bin sets staged where this gold standard and its
harness are, so on three cohorts of four the change of default still rests on the comparison against
other tools plus the real-sample numbers below.

Read the last two columns together. For the plain refiner arm the bin counts equal the genome
counts on every cohort, which is what no redundancy among clean bins looks like. With
`--max-recall` they do not: CAMI3 toy returns 459 near-complete bins for 265 near-complete
genomes, so that setting recovers more genomes partly by emitting more than one bin for some of
them. The two settings exist because recall and redundancy are in genuine tension here: across the
sweeps every setting that maximised genomes averaged above 4 bins per genome, and none reached a
mean redundancy of 2.5x or below.

**That is why the shipped default leaves `--max-recall` off.** It recovers 7 to 11 more
near-complete genomes per cohort (183 to 190 on CAMI2 gastrointestinal, 254 to 265 on CAMI3 toy) and
takes total bins per near-complete genome from 1.4-3.6x to 2.3-4.8x; without it the near-complete
bin count equals the near-complete genome count on every cohort, so no clean bin it delivers is a
duplicate of a genome it already recovered. A default that ships redundancy makes every downstream
count per bin wrong until the user dereplicates, so the extra recall stays behind
`--max-recall`.

**On CAMI3 toy some delivered bins carry no score, which is a property of that cohort's truth.** Its
gold standard has the human host and 46 fungal genomes removed, so 21 of 796 delivered bins at
70/10 and 15 of 765 at 90/5 hold no contig that appears in it and AMBER emits no row for them; the
differences close exactly, bin by bin, and the other six cells have none. The genome counts are over
scored bins, which is the correct denominator for a truth-based count. The consequence worth carrying
is that 2.6% of that cohort's delivered bins are invisible to this gold standard, so any per-bin rate
quoted for it needs the delivered count as its denominator rather than the scored one.

**The operating point is the best of its grid, measured after release 2.1.8.** A sweep holding the
recall setting off, extending the novelty threshold down to 0.20 and applying `-x` the way the
release applies it found the shipped point, contamination weight 2 with novelty 0.20, to be the best
cell in 8 of 8 cohort and target combinations: no setting of the 30-cell grid beats it at either tier
on any cohort. That sweep ran a standalone harness whose absolute counts sit below the figures above
by about 8 genomes on the one cohort where both exist, and the offset is unexplained, so only its
internal comparison is usable and its counts must not be read beside this section's.

#### Why the method is built this way, measured

| choice | the measurement behind it |
|---|---|
| completeness ranked from CheckM2 | CheckM2 completeness correlates r = 0.909 with true completeness over 3,635 CAMI bins; a marker-gene completeness reaches 0.798, so a marker-only scorer discards the better signal |
| CheckM2 contamination demoted to a ceiling | it separates truly contaminated bins at AUC 0.530, which is chance, so `completeness - 5 x contamination` ranks on noise in the term meant to punish chimeras |
| no completeness gate before selection | on CAMI3 toy the estimator puts the best input bin of a truly near-complete genome at a median 12.2% completeness, so a 90/5 gate cannot see those genomes at all |
| pruning the chosen set instead | a genome already represented keeps its bin, and only bins no analysis would use are dropped; thresholds were swept and only settings costing zero genomes adopted |
| novelty instead of pairwise containment | pairwise containment normalises by the smaller of two bins, so it cannot see sequence shared with several kept bins at once: on one real 46-sample dataset tightening containment from 0.65 to 0.50 moved the output from 1,111 bins to 1,030, while dereplicating that same output on cumulative shared base pairs cut it to 577 and showed 246 of its 502 clean high-quality MAGs were duplicates |
| GUNC kept for reporting, not selection | it catches 84 of the 818 bins that CheckM2 calls clean and the truth says are over 20% contaminated, which is 10% |

Approaches measured and rejected, recorded so they are not tried again: re-scoring every candidate
after each pick (158 against 179 genomes, because removing contigs destroys candidates that were
about to be selected); using the marker-set profile as an organism fingerprint (collapses to 2
genomes, since every complete bacterium carries the same ~120 single-copy markers); connected-
component clustering on shared contigs (components chain-merge until the cohort is one cluster);
requiring a derived candidate to beat its parents (rejects the merges that recover fragmented
genomes); any quality cutoff before selection (reproduces the gate's loss exactly); promoting GUNC
into selection; a fragmentation penalty on the existing consolidator (the candidates it would
reorder were never admitted by the gate, so 51 genomes became 51, 52 and 52); and dereplication off
entirely (the best genome counts of any setting, at 30,000+ bins and 38x redundancy, which is not a
bin set).

**On real samples, where there is no gold standard, the advantage mostly disappears.** Clean MAGs
there are counted per bin, and this method emits 3 to 4 times as many bins as the arms it is
compared with, so a genome recovered twice counts twice. Dereplicating its own output on cumulative
shared base pairs removes most of the apparent margin:

| dataset | arm | bins | clean HQ | clean NC | bins after derep | clean HQ | clean NC |
|---|---|---:|---:|---:|---:|---:|---:|
| faecal transplant | refiner | 247 | 104 | 61 | 243 | 104 | 61 |
| | refiner, max recall | 512 | 237 | 103 | 209 | 105 | 62 |
| | MetaWrap2 2.1.6 default | 132 | 123 | 60 | | | |
| | Binette | 158 | 117 | 62 | | | |
| | MetaWrap1 | 104 | 88 | 45 | | | |
| | DAS Tool | 100 | 72 | 47 | | | |
| Hadza | refiner | 643 | 254 | 153 | 634 | 254 | 153 |
| | refiner, max recall | 1111 | 502 | 245 | 577 | 256 | 154 |
| | MetaWrap2 2.1.6 default | 249 | 239 | 81 | | | |
| | Binette | 375 | 234 | 101 | | | |
| | MetaWrap1 | 273 | 236 | 77 | | | |
| | DAS Tool | 207 | 150 | 71 | | | |
| gut, 50 samples | refiner | 290 | 108 | 46 | 289 | 108 | 46 |
| | refiner, max recall | 579 | 240 | 88 | 258 | 107 | 47 |
| | input: COMEBin | 483 | 121 | 47 | | | |
| | input: metaBAT2 | 263 | 91 | 30 | | | |
| water, 36 samples | refiner | 595 | 181 | 114 | 588 | 181 | 114 |
| | refiner, max recall | 948 | 354 | 195 | 511 | 177 | 111 |
| | input: COMEBin | 926 | 179 | 109 | | | |
| | input: metaBAT2 | 449 | 163 | 91 | | | |

Judged after dereplication the real-sample verdict is a clear win on the Hadza sample (154
near-complete against 81 for the 2.1.6 default), a small win on the water cohort, and a loss on
high-quality MAGs on the faecal-transplant series (105 against 123) and the gut cohort. **This is
the second caveat on the change of default**, and it is the one a user on real data meets first:
on real samples, counted per bin, the advantage is largely an artefact of the bin count, and after
dereplication the method loses high-quality MAGs on two of the four datasets.
The shipped default, with `--max-recall` off, needs no dereplication to be read per bin on these datasets
(247 bins to 243 on the faecal-transplant series, 643 to 634 on Hadza), but it also carries none of
the extra recall: 104 clean high-quality MAGs there against the 2.1.6 default's 123. The CAMI
results above are unaffected, because distinct-genome counting is redundancy-proof by construction.
The two real cohorts have two input bin sets rather than three, and a first measurement that
reported roughly double the clean MAGs on every real sample was withdrawn: it counted per bin
without dereplicating.

**Chimerism says the same thing as dereplication, through a different instrument.** GUNC 1.1.1 per
arm, where `HQ+chimeric` counts bins that pass 70/10 on CheckM2 and fail GUNC, which are the bins a
user would ship and should not:

| dataset | arm | bins | GUNC pass | pass % | median CSS | HQ+pass | HQ+chimeric |
|---|---|---:|---:|---:|---:|---:|---:|
| faecal transplant | refiner | 247 | 179 | 72.5 | 0.23 | 104 | 16 |
| | refiner, max recall | 512 | 368 | 71.9 | 0.24 | 237 | 28 |
| Hadza | refiner | 643 | 555 | 86.3 | 0.19 | 254 | 19 |
| | refiner, max recall | 1111 | 929 | 83.6 | 0.18 | 502 | 40 |
| gut, 50 samples | refiner | 290 | 191 | 65.9 | 0.26 | 108 | 25 |
| | refiner, max recall | 579 | 334 | 57.7 | 0.35 | 240 | 65 |
| | input: metaBAT2 | 263 | 183 | 69.6 | 0.26 | 91 | 19 |
| | input: COMEBin | 483 | 264 | 54.7 | 0.37 | 121 | 14 |
| water, 36 samples | refiner | 595 | 524 | 88.1 | 0.15 | 181 | 27 |
| | refiner, max recall | 948 | 765 | 80.7 | 0.19 | 354 | 56 |
| | input: metaBAT2 | 449 | 375 | 83.5 | 0.18 | 163 | 21 |
| | input: COMEBin | 926 | 849 | 91.7 | 0.08 | 179 | 17 |

The plain arm passes a higher fraction and carries fewer chimeric high-quality bins than the
max-recall arm on all four datasets, so the extra bins `--max-recall` emits are disproportionately
chimeras, which is the same ordering dereplication gives. Against an input bin set the comparison is
mixed and is reported that way: COMEBin alone on the water cohort passes 91.7% with 17 chimeric
high-quality bins, higher than any refiner arm, while recovering 179 clean high-quality MAGs
against the plain arm's 181. A bin with no GUNC verdict is counted as such and never as a pass or a
fail.

**Cost.** 44 recorded steps, 295.4 CPU-hours, 17.7 wall-hours summed, all on CPU. The cost is
dominated by reporting rather than by the method: GUNC rescoring is 223.1 CPU-hours, 76% of it, and
the method never calls GUNC; CheckM2 rescoring is the other 72.3. Selection itself is seconds of
single-core work per cohort once candidates are scored, and the expensive input is the CheckM2 pass
over the candidate shortlist, which is what buys the accuracy. Peak memory never exceeded about
19 GB in any step.

**What the shipped default does not include.** This is the first caveat on the change of default.
The method as measured also carried a marker-gene contamination term, from duplicated single-copy
markers, weighted separately from CheckM2's. Nothing in MetaWrap2 computes marker genes for
candidate bins, so what ships ranks on CheckM2 completeness and CheckM2 contamination alone; the API
keeps the marker term, and a run that supplies it would reproduce the measured configuration
exactly. Treat the table above as the measurement of the method, and the default as the CheckM2-only
part of it that ships today. The swept settings also varied the contamination weight and the novelty
threshold per cohort (weights of 0, 1 and 2, novelty of 0.5 to 0.8); the default ships one setting
of each, weight 2 and `--max-covered 0.20`, so no cohort gets exactly the configuration its
own sweep chose.

**The three caveats that travel with the refiner**, collected: it is the CheckM2-only variant of the
method that was measured; on real datasets counted per bin its advantage largely disappears after
dereplication and it loses high-quality MAGs on two of the four; and it has been scored against
`--consolidator strict-refiner` through one gold standard on one cohort of four, CAMI3 toy, where it
leads that method by 24 near-complete and 41 high-quality genomes, so on the other three cohorts the
table says it beats every competing tool and not what it does against the method it replaces.

## 8. Bin abundance

![Quantifiers](figures/quantifiers.png)

MetaWrap1 uses salmon. MetaWrap2 offers four quantifiers and defaults to sylph, which ranks bins
best and estimates magnitude worst; salmon is the reverse. sylph is the default because most
abundance tables are used for ranking.

`--quantifier depth` aligns nothing: it takes a length-weighted mean per bin from the depth table
binning already wrote, the same values the binner clustered on. It costs 0.013 CPU-hours, 180× less
than CoverM, and ranks second of four on magnitude and last on ordering.

Values are not interchangeable across quantifiers:

- salmon reports a length-weighted median contig coverage, CoverM a percentage of the sample, sylph a
  k-mer sequence abundance.
- A CoverM zero means "mapped, but under `--min-covered-fraction` covered"; a sylph zero means "not
  detected above `--min-ani`".
- MetaWrap2 sets sylph's `--min-ani` to 99 instead of sylph's default 95. At 95, more than half the
  abundance in one sample went to four bins whose genomes are absent from it.

## 9. Smaller changes

- `read_qc` trims with fastp: 0.83% more bases and 0.4% more Q30 bases kept for 5.8% less CPU
  (cutadapt stops scaling at 4 threads). Trim Galore remains supported and peaks at 0.1 GB of memory
  against fastp's 1.4.
- `reassemble_bins --max-coverage` (default 50) thins each bin's recruited reads to 50× of its
  assembled length, in pairs, with a fixed seed, since SPAdes' time grows with reads. `0` keeps every
  read.
- `blobology` no longer uses bowtie2. `--aligner` offers binning's three choices from one shared
  registry.
- `mw2` is the same CLI under a shorter name.
- Nine conda environments; modules that run in sequence and share tools share one. Four are separate:
  CheckM2 has no common solution with CheckM1 + GUNC + DAS Tool, nor GTDB-Tk with taxator-tk. GUNC, DAS Tool,
  CoverM, fairy and Bakta are installed by default.
- All two dozen entry points print defaults and accepted values from one formatter, read off the
  parser. A numeric option declares its range once: `-c/--completeness` reads
  `[0-100] [default: 70]` and rejects `-5`.

## 10. Defects found and fixed

Each produced wrong numbers or lost runs without an error, and each has a regression test.

Pipeline:

- MaxBin2 binned on values from `jgi_summarize_bam_contig_depths --noIntraDepthVariance` that are not
  depths, affecting every bin it produced.
- An all-N contig broke VAMB and was binned by everything else.
- Four modules treated the unbinned leftovers as a candidate genome.
- `--resume` on `bin_refinement` deleted the output it was resuming from and reported success; the same
  two defects were in `reassemble_bins`.
- metaBAT2 had no seed, so identical input did not reproduce.
- A crashed aligner read as a successful run.
- With one input bin set nothing applied the quality thresholds: refining a single COMEBin run left 376
  bins in `metawrap_70_10_bins`, of which 178 pass.
- `reassemble_bins` recruited reads that are not reads and scored unknowns as perfect.
- A study sheet selecting any `--preset` without MaxBin2 failed at refinement: the driver resolved binner
  flags but not presets, and passed refinement two directories that were never created.
- The gut cohort's arms span two read sets, and four of them are on the wrong one. A re-fetch of
  that cohort restored the reads as deposited rather than the quality-controlled reads the other 26
  arms used: on aggregate 7.6% more pairs, but up to 3.18x on an individual sample and at a
  different read length, so the difference is concentrated rather than uniform. The four arms on the
  re-fetched reads are the ones that named the shipped default directly, so the comparison that
  looked strongest on that cohort was the one comparison across read sets, and the inflated side was
  ours. A volume increase of 7.6% cannot produce 30 extra MAGs, which is itself the signal that the
  read set rather than the partition was doing the work.

  Resolved: three of those arms were withdrawn and the five-group one was re-run on the
  quality-controlled reads, where it recovers 89 clean MAGs at 22.8 GB rather than 113 at 27.2 GB.
  The cohort's matched-group-count result is 89 against MAGNETO's 73 at five groups and 67 against
  57 at ten, with a partition check confirming the arms compared are different partitions, and the
  annealed partition reaches the same 89 at 19.3 GB from a different partition again.

- **The `coverage` deadlock is withdrawn: that stage is O(assembly bases x BAMs) and the group
  needed about three hours.** One 18-sample group was reported here as a reproducible deadlock, on
  the strength of both `samtools depth` processes sitting in kernel wait state `anon_pipe_write`
  while MetaWrap2 held the read end at 0.0% CPU. Every one of those observations is what a healthy
  pipeline with a slow consumer looks like from the outside, and the measurements that settle it
  came from the cohort that owns the group:

  That group's assembly is 1,116,321,756 bases over 368,636 contigs. `samtools depth -a` emits one
  line per base per BAM, so at 18 BAMs the stage pushes about 20.1 billion lines through a pipe into
  a chunked `pandas.read_csv`, which is where the work is. One full pass took 2.96 h, about 1.9
  million lines per second, and produced a 106 MB depth table with no intervention. When the
  consumer is the bottleneck the writer is always blocked on the pipe, so `anon_pipe_write` is the
  expected steady state rather than a fault. The 0.0% CPU readings were an artefact of `ps`, whose
  %CPU is a lifetime average and useless for a long-lived process, and of a mis-sampled `ps -p`
  that printed an unrelated kernel thread.

  So nothing is open here, the group is measured, and the cost is a property of the design: the
  depth stage's row count is the assembly's length times the number of samples in the group,
  independent of coverage, because `-a` emits a row for every position including the zeros. Plan a
  large co-assembly group accordingly and watch the output file rather than `ps` before deciding a
  run is stuck. The withdrawn attribution of the earlier 0% CPU hang stays withdrawn: this group is
  not evidence for it either, since only two pileups ran at a time and the stage finished.

- One conda activation per tool call. `<env_manager> run -n <env>` activates the environment in a
  subshell for every invocation, and the `coverage` module launches one per sample. The runner now
  executes the env's own binary when the env holds it, with that env's `bin` first on `PATH` and
  `CONDA_PREFIX` set, and falls back to the env manager otherwise; provenance records keep the
  portable `run -n` form. An env carrying `etc/conda/activate.d` scripts is never shortcut, because
  a hook can export a database path, a library path or a tool's own configuration, which `PATH` and
  `CONDA_PREFIX` do not reproduce. Both guards exist because the unguarded form of this shortcut is
  known to fail: run without the `PATH` injection it left 1,159 bins binned but unscoreable, since
  CheckM2 shells out to prodigal and diamond and could not find them.

  This is a cost change and not a fix for the hang that first prompted it. That hang was attributed
  to concurrent wrappers, the attribution was withdrawn when groups of 50, 36, 26 and 22 samples all
  completed, and a separate defect has since been found that the withdrawal does not cover: see
  below.

Harness:

- No multi-binner arm had been ranked: refinement writes into a subdirectory and the scanner only read
  the variant root.
- A re-score that changed an arm's bin set was added to the old one, so COMEBin's 178 MAGs read as 356.
- Clean-MAG counts were estimated as `HQ × GUNC pass fraction`, which understated COMEBin by 18 genomes
  and reversed a default.
- `benchmark score` run from outside the repository wrote a second results file and reported success.
- AMBER scored one bin set twice as two arms, and was skipped on any variant already through CheckM.
- The ranker summed fractions, so the variant measured on the most samples won.

Found in a later harness review. The first, second and fourth change numbers in the committed
results table, and the affected sections need re-scoring.

- `read_qc` figures are one mate's count: measurements are keyed on (dataset, comparison, variant,
  sample, metric), so the per-mate rows collapsed to the last mate. `reads_kept`, `bases_kept` and
  `q30_bases_kept` in §9 are half the real counts; both arms are halved, so the 0.83%/0.4% margins hold.
- A refinement arm used only three of its bin sets, alphabetically: the runner zipped the bin
  directories onto `("-A", "-B", "-C")`, and `zip` truncates. With
  `comebin/concoct/maxbin2/metabat2/semibin2/vamb` that drops metaBAT2. It also fed a previous
  refinement's output back in as an input set. Refinement arms above four binners need re-running;
  the arms in §7 use two.
- A crashed variant's partial output was scored and published with cost "unmeasured", like a finished
  arm whose rusage was lost. Failed variants are now skipped; `--score-failed` overrides.
- Abundance was scored over the intersection of table and truth, so a quantifier that omitted a bin
  was scored on fewer bins (the salmon path writes only rows salmon emitted; the CoverM path pre-seeds
  one per bin). Missing bins now count as zero and are reported as `abundance_missing_bins`. §8's
  ordering result needs re-scoring; the sylph-salmon gap is wide enough that it is unlikely to reverse.
- `samtools view | samtools depth` could deadlock: both stderr pipes went unread until the depth
  stream was consumed, and one warning per record fills the 64 KiB buffer, hanging the run with no
  output and no timeout. Both pipes are now drained concurrently.
- The disk monitor interrupted the main thread without re-checking whether the watched step had
  finished, so under `run` or `cohort` the `KeyboardInterrupt` could land in the next step, which was
  reported as a disk stop.

## 11. Limitations

Everything except §2.1 to §2.5, the pipeline comparison in §3, the grouping comparison in §4 and
the consolidator comparison in §7 is CAMI2 gastrointestinal, mostly three samples. The identity floor most needs re-testing elsewhere; it should matter less on self-assembled contigs, whose fragmented
consensus already absorbs some strain variation.

Open issues:

- CONCOCT costs ~4× more under MetaWrap2 than under MetaWrap1 for the same version and flags, on
  assemblies agreeing to one contig in 19,054. Capping each forked worker's OpenBLAS to one thread
  recovered 1.3×. The next candidate is the build (Python 3.12 and scikit-learn 1.9 against Python
  2.7 and a much older scikit-learn). CONCOCT is opt-in.
- `metabat2_comebin`, the cheap half of the three-binner ensemble, is unmeasured.
- A dereplication comparison needs a scorer that does not exist.
- The grouping comparison in §4 now covers four cohorts, but every threshold, distance and search
  decision was made on the gut cohort, whose 50 runs come from 18 donors, so similarity partly
  tracks donor identity there. The regime threshold has one boundary case between the two cohorts
  that straddle it, binning is metaBAT2 alone with no refinement in every arm, and the group count
  stays a user input in the branch that searches.
- **CheckM2's contamination disagrees with the truth, and that limits every threshold in this
  page.** Measured per bin on the CAMI gold standards, its completeness tracks truth (median
  -0.01 points) but its contamination does not: 864 bins read more than 20 points below their true
  contamination and none read above it, and 818 of 3,500 bins CheckM2 calls clean are in truth more
  than 20% dirty, 709 of them on the strain-rich CAMI3 toy dataset. GUNC catches a minority of that:
  it fails 33 of 359 truly chimeric bins. Any count gated on an estimate therefore understates
  contamination in the same direction for every arm, which is why arms are compared against truth
  wherever a gold standard exists.
- **The refiner is now the default, and its claim is bounded by which arms share a
  gold standard.** Nine arms do: both refiner settings, Binette, DAS Tool, MAGScoT, UniteM and the
  three input binners. On CAMI3 toy the strict refiner and MetaWrap1's method now share it too,
  measured after this release: the refiner's 254 near-complete and 317 high-quality genomes lead the
  strict refiner's 230 and 276 and MetaWrap1's 235 and 277 there, and the shipped default's 248 and
  306 lead both as well. That is one cohort of four, so on the other three "wins both tiers" is still
  a statement about competing tools and not about the method it replaces. With `--max-recall` it wins both tiers
  on all four cohorts; at the shipped setting, with it off, on three of four, one near-complete
  genome behind Binette on CAMI2 skin while leading every arm there at the high-quality tier. Its
  own gold standard is assembly-relative and must not be read against the padded AMBER numbers
  of §7. On real samples, counted per bin and then dereplicated, it is a clear win at the
  near-complete tier on one dataset, a small win on another and a loss on high-quality MAGs on two.
  The marker-gene contamination term it was measured with is not computed by MetaWrap2, so what
  ships is the CheckM2-only part of the method.
- MetaDecoder and binny are not started.

Open decisions:

1. A different default on GPU machines. VAMB on a GPU beats the default tier on every axis including
   cost, and COMEBin on a GPU gives the best catalogue measured; most users have no GPU.
2. The identity floor, moved on one dataset and revertible in one line. Its denominator is `qlen`,
   which counts soft-clipped and inserted bases where jgi uses the aligned length, so the effective
   floor is looser than requested. Given Pearson 0.9992 on means the aggregate effect is small, but
   tightening it moves every depth table and needs re-measuring.

The test suite passes, ruff, black, isort and mypy are clean over 91 source files, and `doctor` reports
12/12 modules healthy.
