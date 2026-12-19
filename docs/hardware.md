# Hardware

8 cores and 64 GB of RAM is a reasonable minimum; requirements scale with the data. The figures
below come from the runs' usage records. Steps are reaped with `os.wait4`, which reports their peak
memory, and a step that uses a GPU has its peak VRAM sampled while it runs.

## Memory

Peak RAM per step on the three CAMI2 skin samples (`--preset default`):

| Step | Peak RAM | Driven by |
|:---|---:|:---|
| `read_qc` | 1.3 GB | streaming, so read volume barely matters |
| `assembly` (MEGAHIT) | 4.1-5.5 GB | the k-mer graph |
| `binning` (metaBAT2 + SemiBin2) | 18.4-21.7 GB | SemiBin2's per-sample contig-by-contig matrices, below five samples |
| `bin_refinement` (CheckM2 + GUNC) | 34.0-34.1 GB | the two reference databases |

**Size the binning step by contig count, and expect the most memory below five samples.** The
18.4-21.7 GB above is three shallow samples. The same step at `--preset default` peaked at
**365.6 GB** on one deeply sequenced sample, against **24-26 GB** on cohorts of 10 to 20 samples.
The cause is SemiBin2. With fewer than five samples it builds a dense contig-by-contig matrix for
each sample, so its memory grows with the square of the number of contigs rather than with read
depth: 311,234 contigs of at least 1 kb on that one sample predict one 361 GiB matrix, and 92,227
contigs on a three-sample series predict three of 32 GiB, against measured peaks of 366 and 97 GB.
With five or more samples SemiBin2 takes a different path and does not build these matrices.
`binning` estimates this before it starts and stops when it cannot fit, naming a minimum contig
length that would; raising `-l` is the practical remedy.

These settings affect memory more than the sample does:

- **`-m` is a reservation, not a cap, for the assemblers.** MEGAHIT and metaSPAdes size their
  pools from it, so a ceiling larger than the memory actually free fails the run minutes in rather
  than making it wait: sum `-m` across the runs you start at once and keep the total inside the
  machine. `assembly` warns when the ceiling it is about to pass exceeds what is free.
- **Assembler.** On three co-assembled CAMI2 gastrointestinal samples metaSPAdes peaked at 140 GB
  and MEGAHIT at 15 GB; metaSPAdes gave a 38% longer N50. `assembly -m` sets the ceiling.
- **Co-assembly.** It holds every sample's reads at once, so memory grows with the study.
  Per-sample assembly with `cohort` avoids this.
- **GTDB-Tk.** `classify_bins --gtdbtk` needs about 140 GB for `classify_wf`, by GTDB-Tk's own
  documentation.

## Where the wall clock goes

Cores do not help every step equally, and on a co-assembly study the longest step is the one that
cannot use them. Whole `run` invocations at `--preset default`, timed end to end, with the per-stage
split taken from the run's own sequential logs:

| Step | 1 deep sample | 3 samples | 10 samples | 20 samples |
|:---|---:|---:|---:|---:|
| **`read_qc`** | **25.9 h (55%)** | **8.3 h (35%)** | **11.2 h (51%)** | **23.2 h (56%)** |
| `assembly` | 6.5 h | 2.3 h | 5.0 h | 5.3 h |
| `binning` | 3.1 h | 1.7 h | 1.7 h | 3.9 h |
| `bin_refinement` | 0.7 h | 0.4 h | 0.3 h | 0.5 h |
| `reassemble_bins` | 10.4 h | 4.9 h | 2.3 h | 6.9 h |
| `quant_bins` | 0.3 h | 0.1 h | 0.3 h | 0.2 h |
| whole run | 47.1 h | 23.8 h | 21.9 h | 41.4 h |

`read_qc` is a third to over half of a whole run's wall clock, and host removal inside it is
effectively single-threaded: `bmfilter` and `srprism` process one sample at a time against the
host index, so that stage occupies about one core however many the machine has. Its share *rises*
with sample count across the cohorts, 35% at three samples, 51% at ten and 56% at twenty, because
it is serial work inside an otherwise parallel pipeline. The one deeply sequenced sample shows what
actually drives it: at a single sample the share is 55%, because the stage is serial *per sample*
and that sample is very large. What matters is total read volume, not how many files it arrives in.

Two consequences when planning a run:

- Give `run` the cores for the other steps, but do not expect them to shorten `read_qc`. On a
  large server the assembly and binning steps scale and that stage does not, so past a modest core
  count the whole-run wall clock is mostly set by host removal.
- `-j/--jobs` does not help a co-assembly study. It parallelises across groups, and a co-assembly
  study is one group. It does help `cohort`, where each sample is its own group.

If host removal is not needed, because the reads are already host-depleted or the sample is not
from a host, skipping it removes most of this. The whole-run and per-stage figures above are wall
clock on a shared machine, so they are upper bounds; CPU-hours for the same runs were 416, 209, 253
and 351 and are unaffected by sharing. The single-sample run also peaked at 365.8 GB against 41 to
97 GB for the cohorts, the case the Memory section above describes.

## GPUs

GPUs are optional. Only the three learned binners can use one (SemiBin2, VAMB and COMEBin, in the
`learned` environment). They default to the CPU (`--device cpu`) so that results are the same on any
machine, except under `--preset deep` and `--preset exhaustive`, which train the learned binners they
include with `--device cuda`.
`--device cuda` or `--device auto` turns the GPU on for any binner, and an explicit `--device`
overrides the preset.

Peak VRAM on a single device, sampled every 5 s on NVIDIA GPUs, in GiB:

| Binner | Peak VRAM (GiB) | Measured on | Grows with the assembly |
|:---|---:|:---|:---|
| VAMB | 0.56 | one run, input not recorded | not measured |
| SemiBin2 | 0.41-2.75 | two CAMI2 skin samples (0.41 and 0.68), four CAMI gold assemblies (0.66-1.68), the 36-sample water co-assembly (2.75) | yes |
| COMEBin | 5.71 | the two skin samples and the four gold assemblies | no, set by batch size |

An 8 GB card runs all three on this data. For assemblies larger than the water co-assembly, allow
more than 2.75 GiB for SemiBin2.

**SemiBin2 on a CPU is practical at single-sample scale and not at large co-assembly scale.** On a
large server with no GPU, three concurrent SemiBin2 runs over co-assemblies of six cohorts did
not finish **one of fifteen epochs in 100 minutes**, each holding about 10 cores and 9.6 GB, with
nothing written past `data.csv`; the projection was about a day per co-assembly. Three concurrent
runs is not a single-run measurement, and that is roughly how a cohort benchmark uses the machine.
Use `--device cuda` for a co-assembly of this size, or metaBAT2 alone if no GPU is available. COMEBin, which `--preset deep` adds, needs the most VRAM and gains
the most from a GPU: on one deeply sequenced sample it trained at about 0.95 hours per epoch on CPU
against 102.5 s per epoch on one GPU, about 33x, and its 200-epoch GPU run took 5.69 hours of
training, 6.60 hours end to end, peaking at 4.7 GB in that run
([Benchmarks](benchmarks.md#which-preset-to-run)). **It does finish on CPU**, and 200 is a
ceiling its own stopping rule need not reach: a 10-sample CAMI2 cohort finished training at epoch
107, delivered 179 bins and cost 1,791 CPU-hours over 25.3 wall-hours. Budget for that, not for a
cheaper partial run: metaBAT2 and MaxBin2 together took 7.1 CPU-hours on a comparable arm, so this
binner is three orders of magnitude more expensive on CPU and that, rather than any failure to
complete, is why the default preset leaves it out. The
wall-clock rate also depends heavily on the machine, from 0.95 down to 0.237 hours per epoch across
the runs measured, so plan with CPU-hours per epoch rather than with hours.

The per-step cost line and `.metawrap2/run_steps/manifest.json` of each run give peak memory, CPU
time and, for a GPU step, `peak_gpu_memory_bytes`.

## Refinement

`bin_refinement` scores its hybrid bin sets with CheckM2 several at a time when memory allows
(`--checkm-jobs`): about 24 GB per CheckM2 call, or with `--checkm1` 16 GB per call on CheckM1's
reduced tree and 40 GB with `--full-tree`. Timings are in [Benchmarks](benchmarks.md#consolidators-given-identical-bin-sets).
