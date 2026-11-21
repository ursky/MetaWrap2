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
| `binning` (metaBAT2 + SemiBin2) | 18.4-21.7 GB | depth tables and the learned binner's model |
| `bin_refinement` (CheckM2 + GUNC) | 34.0-34.1 GB | the two reference databases |

These settings affect memory more than the sample does:

- **Assembler.** On three co-assembled CAMI2 gastrointestinal samples metaSPAdes peaked at 140 GB
  and MEGAHIT at 15 GB; metaSPAdes gave a 38% longer N50. `assembly -m` sets the ceiling.
- **Co-assembly.** It holds every sample's reads at once, so memory grows with the study.
  Per-sample assembly with `cohort` avoids this.
- **GTDB-Tk.** `classify_bins --gtdbtk` needs about 140 GB for `classify_wf`, by GTDB-Tk's own
  documentation.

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
more than 2.75 GiB for SemiBin2. COMEBin, which `--preset deep` adds, needs the most VRAM and gains
the most from a GPU: on one deeply sequenced sample it trained at about 0.95 hours per epoch on CPU
against 102.5 s per epoch on one GPU, about 33x, and its 200-epoch GPU run took 5.69 hours of
training, 6.60 hours end to end, peaking at 4.7 GB in that run
([Benchmarks](benchmarks.md#3-end-to-end-pipelines)). It finishes on CPU at that cost per epoch: one
CAMI2 arm of three samples passed 280 CPU-hours and was stopped before it finished, where metaBAT2
and MaxBin2 together took 7.1 CPU-hours.

The per-step cost line and `.metawrap2/run_steps/manifest.json` of each run give peak memory, CPU
time and, for a GPU step, `peak_gpu_memory_bytes`.

## Refinement

`bin_refinement` scores its hybrid bin sets with CheckM2 several at a time when memory allows
(`--checkm-jobs`): about 24 GB per CheckM2 call, or with `--checkm1` 16 GB per call on CheckM1's
reduced tree and 40 GB with `--full-tree`. Timings are in [Benchmarks](benchmarks.md#26-refinement-speed).
