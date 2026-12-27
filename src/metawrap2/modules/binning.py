"""MetaWrap2 binning: bin contigs with metaBAT2/MaxBin2/CONCOCT/SemiBin2/VAMB/COMEBin.

Reads back to the assembly are aligned to produce coverage, then each selected binner runs.
Run the bin_refinement module afterwards to QC, consolidate, and reassemble the bins.

``--depth <table>`` bins from an existing contig x sample depth table without aligning, so a cohort
needs one mapping pass per sample instead of one per sample per assembly. It works with metaBAT2
and MaxBin2 only; the other four binners read the alignments themselves.

Tool commands are in the COMMANDS block below and tunable numbers in the CONSTANTS block; edit
flags there.
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import re
import shutil
from typing import IO, Dict, List, Optional, Sequence, Tuple

from .. import binsplit as _binsplit
from .. import checkm as _checkm
from .. import cleanup as _cleanup
from .. import depth as _depth
from .. import limits as _limits
from .. import longreads as _long
from ..aligners import ALIGNERS, DEFAULT_ALIGNER, INDEX_SUFFIXES
from ..checkpoint import stage_options
from ..cliformat import bounded_int, make_parser, percent
from ..command import THREAD_LIMITS, ToolError, capture_in_env
from ..config import MODULE_ENVS, load_settings
from ..constants import BIN_EXTENSION, FASTA_EXTENSIONS, STATS_SUFFIX, UNBINNED_NAME, bin_filename
from ..io.seqio import contig_id, is_binnable, iter_fasta
from ..scorecache import scorer_name
from ..utils import short_tmpdir
from ._common import (
    Raw,
    absolutize_paths,
    add_score_cache_arg,
    add_scorer_args,
    align_read_sets,
    announcement,
    check_disk_space,
    check_fasta,
    check_fastq,
    comm,
    dry_run,
    ensure_dir,
    env_for,
    error,
    fill_command,
    finish_run,
    item_progress,
    listdir,
    make_checkpoint,
    memory_arg,
    merge_paired_read_args,
    open_score_cache,
    optional_env_for,
    paired_read_args,
    quoted_words,
    resolve_memory_gb,
    resolve_threads,
    run,
    scorer_notes,
    scorer_preflight,
    start_run,
    threads_arg,
    validate_inputs,
    warning,
)

CONDA_ENV = MODULE_ENVS["binning"]

# ─── COMMANDS (edit flags here) ──────────────────────────────────────────────────────────
# The aligner-into-samtools-sort command is in metawrap2.modules._common (ALIGN_SORT,
# SORT_THREADS, align_read_sets), shared with the cohort coverage stage.
SAMTOOLS_INDEX = "samtools index -@ {threads} -b {bam}"
#: Uses the single depth table, built without ``--noIntraDepthVariance`` even for MaxBin2; see
#: :func:`_depth_table`.
METABAT2 = (
    "metabat2 -i {assembly} -a {depth} -o {out}/metabat2_bins/bin -m {metabat_len}"
    " -t {threads} --seed {seed} --unbinned"
)
MAXBIN2 = (
    "run_MaxBin.pl -contig {assembly} -markerset {markers} -thread {threads}"
    " -min_contig_length {min_len} -out {maxbin_out}/bin -abund_list {abund_list}"
    " -max_iteration {max_iteration}"
)
#: MaxBin2's EM iteration limit. 50 is MaxBin2's own default; it is passed explicitly so it can be
#: lowered with `--maxbin2-max-iteration`. Cost per iteration scales with contigs x abundance
#: columns: a user measured ~53 min/iteration on a 418k-contig water co-assembly with 36 samples,
#: so MaxBin2 alone could run ~40 hours there (13.8 CPU-hours on CAMI2 for metaBAT2 + MaxBin2,
#: the former `fast` preset).
MAXBIN2_MAX_ITERATION = 50

CONCOCT_CUTUP = "cut_up_fasta.py {assembly} -c 10000 --merge_last -b {bed} -o 0"
CONCOCT_COVERAGE = "concoct_coverage_table.py {bed} {bams}"
CONCOCT = (
    "concoct -l {min_len} -t {threads} --coverage_file {cov} --composition_file {comp}"
    " -b {concoct_out} --seed {seed}"
)
CONCOCT_MERGE = "merge_cutup_clustering.py {clustering}"
#: ``single_easy_bin`` takes one contig set and several BAMs (multi-sample coverage of one
#: assembly), which is the input unless --binsplit is given.
#: ``--compression none`` writes plain fastas, like the other binners; the default gzips each bin.
#: ``--self-supervised`` is SemiBin2's default, passed explicitly because semi-supervised training
#: needs GTDB for MMseqs2 (~100 GB, not in this env).
SEMIBIN2 = (
    "SemiBin2 single_easy_bin --input-fasta {assembly} --input-bam {bams} --output {out}"
    " --threads {threads} --min-len {min_len} --compression none --self-supervised"
    " --random-seed {seed} --tmpdir {tmp} --engine {engine}"
)
#: ``multi_easy_bin`` runs on a concatenated catalogue whose contig names carry a sample prefix
#: (--binsplit). ``-s`` is the separator between sample label and contig name (SemiBin2's default
#: is ``:``; MetaWrap2 writes ``~``, see binsplit.SEPARATOR).
#:
#: single_easy_bin fits one sample's contigs with every sample's coverage; multi_easy_bin fits all
#: samples' contigs at once, so an organism seen in several samples contributes evidence from each.
SEMIBIN2_MULTI = (
    "SemiBin2 multi_easy_bin --input-fasta {assembly} --input-bam {bams} --output {out}"
    " --threads {threads} --min-len {min_len} --compression none --self-supervised"
    " --random-seed {seed} --tmpdir {tmp} --engine {engine} -s '{separator}'"
)
#: ``--minfasta`` has no default; without it VAMB writes a cluster TSV and no FASTA files.
#:
#: ``-o`` is the binsplit separator. For a single assembly it is empty, which disables
#: binsplitting: VAMB's default ``C`` (for ``<sample>C<contig>`` names) would split bins on any
#: contig id containing a capital C, and VAMB only warns when some ids lack the separator. For a
#: concatenated catalogue (--binsplit) it is set so VAMB splits bins per sample, the mode its
#: authors report gains for.
#:
#: ``--seed`` as for SemiBin2, though VAMB does not guarantee determinism with a seed.
#:
#: ``{cuda}`` expands to ``--cuda`` or nothing. VAMB takes a boolean, SemiBin2 a word and COMEBin a
#: device string; this module's ``--device`` sets all three (see LEARNED_DEVICES).
VAMB = (
    "vamb bin default --outdir {out} --fasta {assembly} --bamdir {bamdir}"
    " -m {min_len} -p {threads} --minfasta {minfasta} --seed {seed} -o '{separator}' {cuda}"
)
#: ``run_comebin.sh`` is the only entry point (there is no ``comebin`` on PATH). Like VAMB it globs
#: ``*.bam`` from a BAM directory, so ``work_files`` is passed.
#:
#: ``-d`` comes from ``--device``. COMEBin's default is ``cuda``, which fails on a machine without a
#: GPU; see DEFAULT_LEARNED_DEVICE.
#:
#: ``-s``: ``run_comebin.sh`` forwards a seed only when given one, so by default both the network
#: and the Leiden clustering vary between runs.
COMEBIN = "run_comebin.sh -a {assembly} -o {out} -p {bamdir} -t {threads} -d {device} -s {seed}"

# ─── CONSTANTS ───────────────────────────────────────────────────────────────────────────
MIN_CONTIG_LEN = 1000  # -l default; contigs shorter than this are not binned
METABAT_MIN_LEN = 1500  # metaBAT2 floors the minimum contig length at 1500 bp
MAXBIN_MARKERS_BACTERIAL = 107
#: Files metaBAT2 writes under its output prefix that are not genomes; they are removed from the
#: bin set.
METABAT2_NON_BINS = ("bin.unbinned.fa", "bin.lowDepth.fa", "bin.tooShort.fa")
#: metaBAT2's ``--seed`` default is 0, which means a random seed. Three benchmark runs with the same
#: depth table and command line gave 79, 79 and 78 bins. See SEMIBIN2_SEED; metaBAT2 is also the
#: baseline the other binners are compared against.
METABAT2_SEED = 1337
#: CONCOCT's own default, passed explicitly (as COVERM_MAPPER is in quant_bins) so a change of
#: upstream default ("0 gives a random seed") cannot change results. Kept at 1, not 1337, to
#: leave existing results unchanged.
CONCOCT_SEED = 1
MAXBIN_MARKERS_UNIVERSAL = 40  # --universal (better Archaea binning)
#: SemiBin2 trains a neural network, so without a fixed seed two runs on the same input give
#: different bins, which adds noise to benchmarks and makes MAGs irreproducible. The value itself
#: is arbitrary.
SEMIBIN2_SEED = 1337
#: Minimum contig length required for SemiBin2 self-supervised
#: must-link pair generation.
SEMIBIN2_MUST_LINK_LEN = 4000
#: Where SemiBin2 writes its bins under its output directory, given the flags in SEMIBIN2
#: (reclustering on, ``--write-pre-reclustering-bins`` off). The device default for SemiBin2 and the
#: other learned binners is DEFAULT_LEARNED_DEVICE.
SEMIBIN2_BIN_DIR = "output_bins"
#: ``multi_easy_bin`` (``--binsplit``) bins each sample separately and writes
#: ``<out>/samples/<sample>/output_bins`` rather than the single directory above. See
#: `_semibin2_multi_bins`.
SEMIBIN2_SAMPLES_DIR = "samples"
#: Smallest bin VAMB writes, in bases. 200 kb matches SemiBin2's minimum and roughly metaBAT2's,
#: so the binners use the same size cutoff. VAMB has no default; see VAMB.
VAMB_MIN_FASTA = 200000
#: VAMB rejects a minimum contig length below 250 and recommends 2000. Only the 250 minimum is
#: enforced, so -l is respected.
VAMB_MIN_CONTIG_LEN = 250
#: Where VAMB writes its bins, under its output directory.
VAMB_BIN_DIR = "bins"
#: VAMB does not guarantee determinism even with a seed, but a seed removes some variation. See
#: SEMIBIN2_SEED.
VAMB_SEED = 1337
#: See SEMIBIN2_SEED. COMEBin sets no seed by default. ``--comebin-seed`` changes it.
COMEBIN_SEED = 1337
#: What ``--device`` accepts, besides ``cuda:N``. Checked by :func:`device_name`, not argparse
#: ``choices``, because of the card index.
LEARNED_DEVICES = ("cpu", "cuda", "auto")
#: Other spellings ``--device`` takes for a GPU. SemiBin2 calls it ``gpu``.
DEVICE_ALIASES = {"gpu": "cuda"}


def device_name(value: str) -> str:
    """``--device``'s value in canonical form, or an argparse error for one it does not know.

    Case-folded, with ``gpu`` and ``gpu:N`` taken as ``cuda`` and ``cuda:N``. Any string used to be
    accepted and the binners tested only ``startswith("cuda")``, so ``--device gpu`` or
    ``--device CUDA`` trained SemiBin2 and VAMB on the CPU with no message, and COMEBin was given
    ``-d gpu``, which torch rejects after the augmentation stage.
    """
    text = str(value).strip().lower()
    kind, colon, index = text.partition(":")
    kind = DEVICE_ALIASES.get(kind, kind)
    if not colon and kind in LEARNED_DEVICES:
        return kind
    if colon and kind == "cuda" and index.isdigit():
        return "cuda:%d" % int(index)
    raise argparse.ArgumentTypeError(
        "invalid device %r: use cpu, cuda, cuda:N (a card number) or auto" % value
    )


#: Default device for the three learned binners.
#:
#: All three can train on a GPU but default to the CPU: most users do not have a GPU, and a GPU run
#: and a CPU run of the same seeded network need not agree, so results would depend on the host.
#:
#: The GPU path is much faster: COMEBin on CPU used over 280 CPU-hours on three CAMI2 samples
#: before it was stopped, against 7.1 for metaBAT2 and MaxBin2 together, and one CPU epoch costs
#: about COMEBIN_CPU_EPOCH_FACTOR times one GPU epoch. Use ``--device auto`` or ``--device cuda``;
#: `benchmark` measures the GPU arms separately. SemiBin2 and VAMB also train faster on a GPU, at
#: hours rather than days on a CPU (VAMB 4.9 GPU cpu-hours against 67). SemiBin2 is the exception
#: at co-assembly scale: three concurrent runs on a large server with no GPU did not finish one
#: of fifteen epochs in 100 minutes, about a day per co-assembly projected ([Hardware](
#: ../../docs/hardware.md)).
DEFAULT_LEARNED_DEVICE = "cpu"
#: The binners ``--device`` applies to: the ones that train a model. Used to decide whether the
#: CPU default is worth a note on a host that has GPUs.
LEARNED_BINNERS: Tuple[str, ...] = ("semibin2", "vamb", "comebin")
#: Where COMEBin writes its final bin set. The intermediate clusterings under
#: ``comebin_res/cluster_res`` are candidates, selected among on single-copy marker genes.
COMEBIN_BIN_DIR = os.path.join("comebin_res", "comebin_res_bins")
#: The minimum contig length COMEBin bins at. ``run_comebin.sh`` does not forward ``--contig_len``,
#: so the underlying defaults (1000/1001) always apply. When ``-l`` is higher, the assembly given to
#: COMEBin is pre-filtered; see _comebin_assembly.
COMEBIN_MIN_LEN = 1000
#: Epochs COMEBin trains for, from its own default. Used in the CPU cost note, and as the schedule
#: length when neither the training log nor ``config.yml`` states one.
COMEBIN_EPOCHS = 200
#: COMEBin's training log and the arguments it trained with, under its ``-o`` directory.
#: ``run_comebin.sh`` always trains with ``--earlystop``, which ends training after three
#: consecutive epochs above 99% top-1 accuracy from epoch 11 on and writes nothing when it does,
#: so a converged run and a full 200-epoch run end with the same lines. The epoch lines are the
#: only record of how far it went; see parse_comebin_training.
COMEBIN_TRAINING_LOG = os.path.join("comebin_res", "training.log")
COMEBIN_CONFIG = os.path.join("comebin_res", "config.yml")
#: Where the summary of COMEBin's training is written, in the module's output directory, and its
#: key in run_config.json.
COMEBIN_TRAINING_RECORD = "comebin_training.json"
COMEBIN_RECORD_KEY = "comebin_training"
#: One training epoch of the same dataset on a CPU and on one GPU, measured on a deeply sequenced
#: co-assembly. The CPU run does finish; in an end-to-end comparison over six datasets COMEBin on
#: CPU was 90% of the pipeline's whole CPU time.
COMEBIN_CPU_HOURS_PER_EPOCH = 0.95
COMEBIN_GPU_SECONDS_PER_EPOCH = 102.5
#: The ratio of the two, so the note and the preset help cannot drift from the measurements.
COMEBIN_CPU_EPOCH_FACTOR = round(COMEBIN_CPU_HOURS_PER_EPOCH * 3600 / COMEBIN_GPU_SECONDS_PER_EPOCH)
#: Peak GPU memory of that run, in GB, so the note can say what size of card is enough.
COMEBIN_PEAK_GPU_GB = 4.7
#: Warned before COMEBin trains on a CPU. The cost is why the `deep` preset defaults to
#: --device cuda; naming --comebin keeps the CPU default, so a CPU run is reported here.
COMEBIN_CPU_NOTE = (
    "COMEBin is training on the CPU, which costs about %dx more per epoch than on one GPU (about "
    "%.2f hours per epoch against %.1f seconds, over %d epochs). Train it on a GPU with "
    "--device cuda, or --device auto on a machine with one (the measured peak was %.1f GB of GPU "
    "memory), or run --preset default, which bins with metaBAT2 and SemiBin2 and leaves COMEBin "
    "out."
    % (
        COMEBIN_CPU_EPOCH_FACTOR,
        COMEBIN_CPU_HOURS_PER_EPOCH,
        COMEBIN_GPU_SECONDS_PER_EPOCH,
        COMEBIN_EPOCHS,
        COMEBIN_PEAK_GPU_GB,
    )
)
# ───────────────────────────────────────────────────────────────────────────────────────────

#: Every binner this module can run, in the order their bin sets are passed downstream. Each name
#: is both the flag (``--<name>``) and the output directory (``<name>_bins``). The `run` driver
#: reads this list for its -A/-B/-C wiring; a separate list there once omitted the learned binners,
#: so a sheet selecting ``--semibin2`` had its bins dropped before refinement.
BINNERS: Tuple[str, ...] = ("metabat2", "maxbin2", "concoct", "semibin2", "vamb", "comebin")

#: Where each binner's adopted bins land under the module's output directory.
BIN_DIRS: Tuple[str, ...] = tuple("%s_bins" % b for b in BINNERS)

#: Binners that read the alignments instead of a depth table, so they cannot use ``--depth``.
#: CONCOCT builds its own coverage table from the BAMs; SemiBin2, VAMB and COMEBin read the BAMs.
#: The error message names the binner that needs the alignment.
BAM_BINNERS: Tuple[str, ...] = ("concoct", "semibin2", "vamb", "comebin")

#: Binner tiers. Measured on CAMI2 gastrointestinal, three samples, after bin_refinement. "Clean
#: HQ" counts bins that are >=70% complete, <=10% contaminated and non-chimeric by GUNC, joined per
#: bin:
#:
#:     tier       binners                        HQ   clean HQ   clean/HQ   cpu-hours
#:     default    metaBAT2 + SemiBin2            131     114       87.0%      86.8  (17 on a GPU)
#:     deep       metaBAT2 + SemiBin2 + COMEBin  183     177       96.7%      52.8  (on a GPU)
#:
#: End to end on per-sample assemblies (reads in, MAGs out), `default` returns 53 clean MAGs and
#: `deep` 60, for 43.8 and 120.7 cpu-hours of binning and refinement, against MetaWrap1's 48
#: for 52.5.
#:
#: **Why `deep` is three binners rather than COMEBin alone.** On the gold assembly the trio and
#: COMEBin alone return 177 and 176 clean MAGs. End to end on per-sample assemblies the trio returns
#: 60 against COMEBin's 57. On the gold assembly the contigs are long and clean enough for one model
#: to place nearly everything; on a real assembly the binners make different errors.
#:
#: Members were chosen by complementarity: each clean high-quality bin was assigned to the reference
#: genome owning most of its sequence, and unions were taken over pairs and trios. The binners are
#: highly redundant here (COMEBin recovers 176 of the best trio's 182 genomes, 39 found by no other
#: binner), and one dataset cannot show whether COMEBin's lead is general. Contrastive (COMEBin),
#: self-supervised (SemiBin2) and composition-plus-coverage (metaBAT2) binners fail differently, and
#: consolidation keeps the best version of each bin.
#:
#: metaBAT2 is the third member on cost. The best trio by union, COMEBin + SemiBin2 + MaxBin2,
#: reaches 182 genomes against 181, but MaxBin2 costs 24.5 cpu-hours against metaBAT2's ~1.5, and
#: only 37.7% of all the bins in MaxBin2's own set pass GUNC. metaBAT2 reuses the depth table
#: SemiBin2 already built;
#: VAMB costs 4.9 cpu-hours on a GPU (67 on a CPU) and CONCOCT 238. metaBAT2 is also the most widely
#: validated of the six.
#:
#: `deep` is meant for a GPU. COMEBin on CPU reached epoch 20 of 200 after 305 cpu-hours and was
#: stopped; on one GPU the same run finishes in 40. A CPU run does finish, at about
#: COMEBIN_CPU_EPOCH_FACTOR times the cost per epoch (COMEBIN_CPU_NOTE says so before it starts).
#: `deep` therefore defaults to `--device cuda` (see GPU_PRESETS).
#:
#: The two hidden entries are the former `fast` and `very-fast` presets (metaBAT2 + MaxBin2, and
#: metaBAT2 alone). They still run, so existing sheets and scripts keep working, but they are left
#: out of --help, error messages and the docs: end to end they returned 41 and 36 clean MAGs, fewer
#: than MetaWrap1's 48.
#: `exhaustive` runs every binner MetaWrap2 can run. It is not a recommendation and no benchmark
#: supports it: on the datasets measured here, adding MaxBin2, CONCOCT and VAMB to `deep` costs far
#: more than it returns, and more input bin sets do not by themselves yield more genomes. It exists
#: because the consolidator takes any number of bin sets and some users want all of them, for a
#: single difficult sample or to see what each binner contributes. Like `deep` it needs a GPU to be
#: practical, and CONCOCT and MaxBin2 dominate its cost.
PRESETS: Dict[str, Tuple[str, ...]] = {
    "default": ("metabat2", "semibin2"),
    # Three different algorithm families. See the note above for the margin over COMEBin alone, and
    # for why the third member is metaBAT2 and not the binner that adds one genome to the union.
    "deep": ("metabat2", "semibin2", "comebin"),
    # Every binner, in BINNERS order so the bin sets reach the consolidator in a fixed order.
    "exhaustive": BINNERS,
    # Hidden: accepted, not listed.
    "fast": ("metabat2", "maxbin2"),
    "very-fast": ("metabat2",),
}

#: The presets --help, error messages and the docs list. The rest of PRESETS is hidden.
ADVERTISED_PRESETS: Tuple[str, ...] = ("default", "deep", "exhaustive")

#: Older preset names that are still accepted, mapped to the current name. `deep` was called `slow`
#: up to 2.1.3 and `gpu` in 2.1.4.
PRESET_ALIASES: Dict[str, str] = {"gpu": "deep", "slow": "deep"}

#: Presets whose learned binners need a GPU to finish in reasonable time. They default to
#: ``--device cuda``; an explicit ``--device`` overrides this.
GPU_PRESETS = frozenset({"deep", "exhaustive"})


def resolve_preset(name: Optional[str]) -> Optional[str]:
    """The current name of preset *name*, accepting the older aliases."""
    if name is None:
        return None
    return PRESET_ALIASES.get(name, name)


def preset_name(value: str) -> str:
    """argparse type for ``--preset``: any preset or alias. The error lists the advertised ones.

    ``choices=`` would print every accepted name in the usage line and in the error.
    """
    if value in PRESETS or value in PRESET_ALIASES:
        return value
    raise argparse.ArgumentTypeError(
        "invalid preset %r (choose from %s)" % (value, ", ".join(ADVERTISED_PRESETS))
    )


#: The tier a pipeline run uses when its sheet names no binner. Named here rather than as a second
#: list of flags in the driver, so the shipped default and the tier table cannot disagree.
#:
#: `default` beats MetaWrap1 on both counts end to end on per-sample assemblies: 53 clean
#: high-quality MAGs against 48, for 43.8 cpu-hours against 52.5.
#:
#: A plain run therefore needs metawrap2-learned (~1.5 GB of pytorch), which `quickstart` and
#: `install-env --binning-only` build.
DEFAULT_PRESET = "default"

#: The first three columns of a jgi-format depth table. Checked because metaBAT2 bins any TSV
#: without complaint.
DEPTH_HEADER: Tuple[str, ...] = ("contigName", "contigLen", "totalAvgDepth")


def _parse_args(argv: List[str]) -> argparse.Namespace:
    p = make_parser(
        prog="metawrap2 binning",
        usage="metawrap2 binning [options] -a assembly.fa -o output_dir "
        "reads_1.fastq reads_2.fastq ...",
        description="Bin assembly contigs with metaBAT2, MaxBin2, CONCOCT, SemiBin2, VAMB and/or "
        "COMEBin. "
        "Provide each replicate's reads separately (.gz accepted).",
    )
    p.add_argument("-a", "--assembly", required=True, help="metagenomic assembly fasta")
    p.add_argument("-o", "--output", required=True, help="output directory")
    threads_arg(p)
    memory_arg(p)
    p.add_argument(
        "-l",
        "--min-len",
        type=bounded_int(1),
        default=MIN_CONTIG_LEN,
        help="minimum contig length to bin; metaBAT2 never goes below 1500",
    )
    p.add_argument(
        "--preset",
        type=preset_name,
        metavar="{%s}" % ",".join(ADVERTISED_PRESETS),
        help="which binners to run. 'default' is metaBAT2 + SemiBin2. 'deep' adds COMEBin and "
        "trains SemiBin2 and COMEBin on a GPU (--device cuda unless --device is given); on CPU "
        "COMEBin costs about %dx more per training epoch. 'exhaustive' runs all %d binners (%s), "
        "which no benchmark here recommends: it costs far more than it returns and is offered for "
        "a single difficult sample or to see what each binner contributes. Ignored if you name "
        "binners yourself" % (COMEBIN_CPU_EPOCH_FACTOR, len(BINNERS), ", ".join(BINNERS)),
    )
    p.add_argument("--metabat2", action="store_true", help="bin with metaBAT2")
    p.add_argument("--maxbin2", action="store_true", help="bin with MaxBin2")
    p.add_argument("--concoct", action="store_true", help="bin with CONCOCT")
    p.add_argument(
        "--semibin2",
        action="store_true",
        help="bin with SemiBin2 (needs `metawrap2 install-env learned`, the env with pytorch "
        "shared by the three learned binners). It trains on the CPU unless --device says "
        "otherwise, which is practical for one sample and not for a large co-assembly: three "
        "concurrent CPU runs over cohort co-assemblies did not finish one of fifteen epochs in "
        "100 minutes",
    )
    p.add_argument(
        "--vamb",
        action="store_true",
        help="bin with VAMB (needs `metawrap2 install-env learned`, the env with pytorch "
        "shared by the three learned binners)",
    )
    p.add_argument(
        "--comebin",
        action="store_true",
        help="bin with COMEBin (needs `metawrap2 install-env learned`, the env with pytorch "
        "shared by the three learned binners)",
    )
    p.add_argument(
        "--comebin-seed",
        type=bounded_int(0),
        default=COMEBIN_SEED,
        metavar="N",
        help="random seed passed to COMEBin (its -s; default %d). The seed, the device and the "
        "epoch COMEBin stopped at are recorded in %s" % (COMEBIN_SEED, COMEBIN_TRAINING_RECORD),
    )
    p.add_argument(
        "--skip-memory-check",
        action="store_true",
        help="start even when the memory estimate says the step will not fit in the budget or "
        "the machine (it is then a warning). The estimate is printed before the step either way",
    )
    p.add_argument(
        "--device",
        type=device_name,
        default=None,
        metavar="{cpu,cuda,cuda:N,auto}",
        help="where the learned binners (SemiBin2, VAMB, COMEBin) train. 'auto' uses a GPU if "
        "torch can see one in that binner's env and the CPU otherwise; the default is cpu so that "
        "a run is reproducible on any host (see DEFAULT_LEARNED_DEVICE), except under "
        "--preset deep, which defaults to cuda",
    )
    p.add_argument(
        "--gpu-strict",
        "--strict-gpu",
        dest="strict_gpu",
        action="store_true",
        help="refuse to start a learned binner on a GPU another process is using, instead of "
        "warning and sharing it. Use it for benchmarks: a shared card inflates wall time and the "
        "GPU trace covers both jobs. Same as `[limits] gpu_strict = true`",
    )
    p.add_argument(
        "--universal", action="store_true", help="use universal (not bacterial) markers in MaxBin2"
    )
    p.add_argument(
        "--maxbin2-max-iteration",
        type=bounded_int(1),
        default=MAXBIN2_MAX_ITERATION,
        metavar="N",
        help="maximum MaxBin2 EM iterations (default: %d, MaxBin2's own). Each iteration "
        "costs more with more contigs x samples: ~53 min/iteration on a "
        "418k-contig, 36-sample co-assembly, so 50 iterations take ~40 hours"
        % MAXBIN2_MAX_ITERATION,
    )
    p.add_argument(
        "--run-checkm",
        action="store_true",
        help="score each binner's bins with CheckM2 (CheckM1 with --checkm1)",
    )
    add_scorer_args(p, "the bins (with --run-checkm)")
    add_score_cache_arg(p)
    p.add_argument(
        "--long-read-type",
        choices=sorted(_long.READ_TYPES),
        default=None,
        help="the reads are long reads of this platform. Sets minimap2's preset and "
        "SemiBin2's sequencing type; long reads mapped with the short-read preset give "
        "wrong coverage",
    )
    p.add_argument(
        "--aligner",
        choices=sorted(ALIGNERS),
        default=DEFAULT_ALIGNER,
        help="aligner used to measure coverage (default %s; see ALIGNERS for the reasons)"
        % DEFAULT_ALIGNER,
    )
    p.add_argument(
        "--keep-bams",
        action="store_true",
        help="keep the per-sample BAMs in work_files/ after the depth tables are built "
        "(roughly the size of that sample's compressed reads, and as much again in sort "
        "temporaries while it is written; discarded by default)",
    )
    _cleanup.add_cleanup_arg(
        p,
        "everything else in work_files/ as well (the assembly copy and its aligner index, "
        "CONCOCT's 10 kb fragments and coverage table, MaxBin2's abundance files, and SemiBin2's, "
        "VAMB's and COMEBin's own output trees)",
        kept="The depth table is kept; the BAMs go by default, and --keep-bams still keeps them.",
    )
    p.add_argument(
        "--bams",
        metavar="DIR",
        help="bin from existing BAMs (what `metawrap2 coverage --keep-bams` and "
        "`binning --keep-bams` leave in work_files/), with no alignment. Use it for CONCOCT and "
        "the learned binners, which read alignments and cannot use --depth. "
        "Reads are not needed. The BAMs are read in place, never deleted, and their headers are "
        "checked against the assembly first",
    )
    p.add_argument(
        "--depth",
        help="bin from a contig x sample depth table that already exists "
        "(the layout metawrap2 coverage and jgi_summarize_bam_contig_depths both write), aligning "
        "nothing. metaBAT2 and MaxBin2 only; "
        "the other binners read the alignments. Reads are not needed",
    )
    p.add_argument(
        # A required value, not nargs="?": with an optional value, `--binsplit r_1.fastq` took the
        # read file as the separator.
        "--binsplit",
        default="",
        metavar="SEP",
        # Concatenated, not %-formatted, because argparse interpolates help strings itself.
        help="treat the assembly as a concatenated multi-sample catalogue (what `metawrap2 "
        "coverage` writes), bin it as one unit, then split the bins per sample. SEP "
        "separates the sample label from the contig name; `coverage` writes '"
        + _binsplit.SEPARATOR
        + "'. This is multi-split binning: one model is fitted on all samples' contigs, "
        "reported to recover 19%% more bins and 79%% "
        "more high-quality bins. Pass the catalogue with -a and its depth table with --depth",
    )
    p.add_argument(
        "--min-identity",
        type=percent(),
        default=_depth.PERCENT_IDENTITY,
        metavar="PERCENT",
        help="minimum alignment identity for a read to count toward a contig's depth. 90 "
        "measured better than jgi's 97: 88 bins against 74, higher purity, and 47 clean "
        "high-quality MAGs against 35 (on strain-rich data 97 removes signal). "
        "Pass 97 for jgi's floor (identity here counts soft-clipped bases in the read length, "
        "so the table is close to jgi's but not the same), or 0 for no filter",
    )
    p.add_argument("--single-end", action="store_true", help="reads are single-end (*.fastq)")
    p.add_argument("--interleaved", action="store_true", help="reads are interleaved paired-end")
    p.add_argument("--config", help="path to metawrap2.toml")
    paired_read_args(p)
    p.add_argument(
        "reads",
        nargs="*",
        help="read files (paired *_1.fastq/*_2.fastq, or single/interleaved); "
        "omitted only with --depth",
    )
    args = p.parse_args(argv)
    merge_paired_read_args(p, args)
    return args


def _split_concoct_bins(clustering_csv: str, assembly: str, out_dir: str) -> None:
    """Split contigs into per-cluster bin files from a CONCOCT merged clustering CSV.

    ``merge_cutup_clustering.py`` has already merged ``cut_up_fasta.py``'s ``<contig>.<fragment>``
    ids back into contig names, so the keys are used verbatim. The original split_concoct_bins.py
    truncated names at the first '.', which broke contig names containing a dot (metaSPAdes'
    ``NODE_1_length_5000_cov_3.5``).
    """
    contig_bin = {}
    with open(clustering_csv) as fh:
        for line in fh:
            if line.startswith("contig_id"):
                continue
            cid, _, cluster = line.strip().partition(",")
            if cid:
                contig_bin[cid] = cluster
    ensure_dir(out_dir)
    handles: Dict[str, IO[str]] = {}
    try:
        for header, seq in iter_fasta(assembly, desc="binning: splitting CONCOCT bins"):
            contig = header.split()[0]
            contig_cluster = contig_bin.get(contig)
            # CONCOCT numbers clusters from 0; bins are numbered from 1, as for other binners.
            target = (
                bin_filename(int(contig_cluster) + 1)
                if contig_cluster is not None
                else UNBINNED_NAME
            )
            if target not in handles:
                # One handle per bin, closed in the finally below, to avoid reopening per contig.
                handles[target] = open(os.path.join(out_dir, target), "w")  # noqa: SIM115
            handles[target].write(">%s\n%s\n" % (contig, seq))
    finally:
        for handle in handles.values():
            handle.close()


def _align_reads(args, env, work, assembly_copy) -> None:
    """Align each read set back to the assembly, producing sorted BAMs in work/.

    Uses :func:`metawrap2.modules._common.align_read_sets`, shared with the cohort coverage stage.
    """
    align_read_sets(
        assembly_copy,
        args.reads,
        work,
        aligner=args.aligner,
        threads=args.threads,
        env=env,
        single_end=args.single_end,
        interleaved=args.interleaved,
        long_read_type=args.long_read_type,
        # Without this the sort keeps samtools' own 768 MB per thread, which eight sort threads
        # turn into about 6 GB whatever this run was given. `coverage` has always passed it.
        memory_gb=args.memory,
        desc="binning: aligning reads",
    )


#: What `_discard_alignments` removes: the BAMs and the aligner index beside the assembly copy.
#: `_align_reads` always rebuilds the index, which is large (1.7 GB for bwa, 5.3 GB for bwa-mem2 on
#: a 228 Mbp assembly). `assembly.fa` is kept because the binners read it.
SPENT_SUFFIXES = (".bam", ".bam.bai") + INDEX_SUFFIXES


def _discard_alignments(work: str, ckpt) -> None:
    """Delete the BAMs and the aligner index once every binner has its depth table.

    Nothing after binning reads them, and they are the largest thing a binning run leaves behind:
    roughly the size of the sample's compressed reads, plus the aligner index. On one deeply
    sequenced sample, 287 million read pairs against a 1.2 GB assembly, the finished BAM was 13 GB
    and the ``samtools sort`` temporaries beside it another 33 GB, for a 46 GB peak in
    ``work_files`` for that one sample; a ten-sample cohort of ordinary depth is tens of GB. The
    documented figure used to be "about 5 GB per sample", which was measured on a shallower sample
    and understated a deep one by about nine times. ``--keep-bams`` keeps them, and the learned
    binners need them: SemiBin2, VAMB, COMEBin and CONCOCT cannot read a depth table.

    A larger ``-m`` reduces the temporaries rather than the BAM: the sort buffer is a quarter of
    the memory budget per thread, and a bigger buffer means fewer and larger spill files.

    The align_reads and depth_table checkpoints are cleared too, so a later ``--resume`` that adds a
    binner realigns instead of running on missing BAMs. The depth table file is kept, but is rebuilt
    after realignment because the read set may differ.
    """
    spent = [f for f in listdir(work) if f.endswith(SPENT_SUFFIXES)]
    if not spent:
        return
    # A file can be gone between the listing and the use of it: a concurrent run, a resumed run
    # that already cleaned up, or an operator reclaiming space by hand. This is housekeeping that
    # runs after every binner has what it needs, so a file that has already gone is exactly the
    # outcome wanted and must not raise. Anything else that stops a delete is reported and the run
    # continues, because the deletion is an optimisation and the results are already written.
    freed, removed, failed = 0, 0, []
    for name in spent:
        path = os.path.join(work, name)
        try:
            size = os.path.getsize(path)
        except FileNotFoundError:
            continue
        except OSError as exc:
            failed.append("%s (%s)" % (name, exc.strerror or exc))
            continue
        try:
            os.remove(path)
        except FileNotFoundError:
            continue
        except OSError as exc:
            failed.append("%s (%s)" % (name, exc.strerror or exc))
            continue
        freed += size
        removed += 1
    ckpt.clear("align_reads")
    ckpt.clear("depth_table")
    if failed:
        warning(
            "could not remove %d alignment file(s) in %s: %s. Nothing downstream reads them, so "
            "the run continues; reclaim the space by hand if it matters."
            % (len(failed), work, ", ".join(sorted(failed)[:5]))
        )
    if removed:
        comm(
            "removed %d alignment file(s) from %s, freeing %.1f GB (--keep-bams to keep them)"
            % (removed, work, freed / 1024.0**3)
        )


def cleanup_targets(work: str, keep_bams: bool = False) -> List[str]:
    """What ``--cleanup`` removes from ``work_files``: the working data, keeping the depth table.

    Every binner's bins are moved out of ``work_files`` into ``<output>/<binner>_bins`` as it
    finishes (`_adopt_bins`, `_run_maxbin2` and `_split_concoct_bins`), so by the time this runs
    what is left is working data. The largest of it is the alignments, the assembly copy and its
    aligner index, CONCOCT's 10 kb fragments with their coverage table, and the learned binners'
    own output trees: COMEBin's holds the augmented assemblies and alignments its contrastive
    training needs, which are several times the assembly.

    Nothing outside ``work_files`` is a target, so every bin set, report and plot this run
    delivered is untouched, and no step in the study driver's plan declares anything under
    ``work_files`` as an input or an output.

    With *keep_bams* the alignments stay, which is what the narrower ``--keep-bams`` asks for, and
    the rest still goes. Supplied ``--bams`` are symlinked in, and the cleaner leaves symlinks
    alone, so a run that borrowed another run's BAMs cannot delete them.
    """
    keep = {DEPTH_TABLE}
    names = sorted(listdir(work))
    if keep_bams:
        keep.update(name for name in names if name.endswith(SPENT_SUFFIXES))
    return [os.path.join(work, name) for name in names if name not in keep]


def _cleanup_work_files(args, work: str) -> None:
    """Remove the binners' working data once every bin set is written (``--cleanup``)."""
    announcement("REMOVING THE BINNERS' INTERMEDIATE FILES")
    if args.keep_bams:
        comm(
            "--keep-bams was given with --cleanup: the BAMs, their indexes and the aligner index "
            "stay, and the rest of %s goes" % work
        )
    cleaner = _cleanup.Cleaner(
        args.output, keep=[args.assembly, args.depth, args.bams] + list(args.reads)
    )
    cleaner.remove(cleanup_targets(work, keep_bams=args.keep_bams), "the binners' working data")


def _bam_paths(work: str) -> List[str]:
    """The BAMs in *work*, sorted, as a list."""
    return sorted(os.path.join(work, f) for f in listdir(work) if f.endswith(".bam"))


def _bams(work: str) -> Raw:
    """The sample BAMs in *work*, shell-quoted, for a template's ``{bams}`` field."""
    bams = _bam_paths(work)
    # Under --dry-run no alignment ran, so show a placeholder in the printed command.
    if not bams and dry_run():
        return quoted_words([os.path.join(work, "<sample>.bam")])
    return quoted_words(bams)


#: Name of the shared contig x sample depth table inside ``work_files``.
DEPTH_TABLE = "contig_depth.txt"


def _depth_table(args, env, work) -> str:
    """Build the contig x sample depth table that metaBAT2 and MaxBin2 both bin from.

    One table for both binners, replacing a separate jgi pass for each.

    MaxBin2's pass used ``--noIntraDepthVariance``. In jgi_summarize_bam_contig_depths 2.18 that
    code path reports wrong depths: on a 60-contig two-sample test it zeroed 59 contigs and gave
    the last a depth of 7867 (real per-sample depths 0.267 and 0.453), and 7874 on an identical
    rerun, which points to uninitialized memory. With a single BAM it returns 0 for everything.

    On the 210,632-contig CAMI2 GI assembly with three samples, compared with the same BAMs read
    without the flag:

      sample      covered contigs   reported 0   invented coverage   worst overstatement
      sample_0            50,272       10,841                   0                  1.0x
      sample_1            65,375       37,453              24,134          410,067,316x
      sample_10           56,369       32,557              25,187        1,523,050,975x

    For two of the three samples, more than half the covered contigs were reported as uncovered,
    about 25,000 contigs with no reads were given coverage, and some depths were overstated by
    hundreds of millions. MaxBin2 still produced plausible bins because it also uses composition.
    MaxBin2 now reads the mean columns of the full table.

    The table is computed in Python by `metawrap2.depth`, which implements the same algorithm (97%
    identity filter, 75 bp trimmed at each contig end, intra-contig variance) over per-base depths
    from ``samtools depth``. Over all 210,632 contigs of the CAMI2 GI assembly it agrees with jgi to
    Pearson 0.999 on the means and 0.995 on the variances (median relative difference about 5%).
    """
    depth = os.path.join(work, DEPTH_TABLE)
    comm("making contig depth file...")
    if dry_run():
        comm("(dry run) would measure depth over the BAMs in %s" % work)
        return depth
    bams = _bam_paths(work)
    _depth.write_depth_table(
        bams,
        depth,
        samples=[os.path.splitext(os.path.basename(b))[0] for b in bams],
        env=env,
        threads=args.threads,
        percent_identity=args.min_identity,
        memory_gb=args.memory,
    )
    return depth


def depth_means(header: List[str]) -> List[int]:
    """Indices of the per-sample mean-depth columns in a jgi depth table header.

    The table is ``contigName contigLen totalAvgDepth <s1> <s1>-var <s2> <s2>-var ...``, so the
    means are the columns from the fourth on whose name does not end ``-var``. Selected by name so
    tables without variance columns also work.
    """
    return [i for i in range(3, len(header)) if not header[i].endswith("-var")]


def maxbin2_abundance_stems(header: List[str], columns: Sequence[int]) -> List[str]:
    """One distinct filename stem per sample column, for MaxBin2's per-sample abundance files.

    Only a ``.bam`` suffix is removed, because jgi names its columns after the BAM file.
    ``os.path.splitext`` took off whatever followed the last dot, so columns differing only
    after a dot (``SRR1.sorted`` and ``SRR1.dedup``) wrote to one file: the second overwrote the
    first, the abundance list named it twice, and MaxBin2 was given one sample's depths for two
    samples with nothing to show that a sample's coverage had been lost.

    A stem repeated even so (a table with two columns under one name) gets a numeric suffix, so
    the files and the list stay one per column.
    """
    stems: List[str] = []
    seen: Dict[str, int] = {}
    for i in columns:
        stem = header[i]
        if stem.lower().endswith(".bam"):
            stem = stem[: -len(".bam")]
        stem = stem.replace(os.sep, "_") or "sample_%d" % i
        if stem in seen:
            seen[stem] += 1
            stem = "%s_%d" % (stem, seen[stem])
        seen.setdefault(stem, 1)
        stems.append(stem)
    return stems


def depth_table_contigs(path: str) -> List[str]:
    """The contigs a jgi depth table covers, after confirming the file is one.

    metaBAT2 bins any TSV without error, reading column 2 as a length and the rest as depths, so
    the header is checked. A table with no per-sample column is also rejected, since metaBAT2 would
    bin on composition alone.
    """
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if tuple(header[:3]) != DEPTH_HEADER:
            raise ValueError(
                "%s is not a contig depth table: its first three columns are "
                "%s, not %s.\nBuild one with `metawrap2 coverage -a <label>=<assembly> ... -o "
                "<dir> <reads>`, or drop --depth and let binning align the reads itself."
                % (path, ", ".join(header[:3]) or "(empty)", ", ".join(DEPTH_HEADER))
            )
        if not depth_means(header):
            raise ValueError(
                "%s has no per-sample depth column, so there is no coverage to bin on. In a jgi "
                "table the samples are columns 4 onwards." % path
            )
        return [line.split("\t", 1)[0] for line in fh if line.strip()]


def _assembly_contigs(path: str) -> List[str]:
    """Contig names in *path*, read from the header lines alone.

    Avoids :func:`iter_fasta`, which loads each sequence into memory.
    """
    from ..io.stream import stream_file

    with stream_file(path, desc="binning: reading contig names") as fh:
        return [contig_id(line[1:].rstrip("\n")) for line in fh if line.startswith(">")]


def bam_reference_names(bam: str, env: Optional[str]) -> List[str]:
    """The reference names in *bam*'s header, in order.

    Raises ValueError naming *bam* when ``samtools view -H`` returns nothing. `capture_in_env`
    returns an empty string when samtools fails (a truncated BAM, samtools missing from the env),
    and an empty name list read as "no contigs match" sent the user after the wrong assembly.
    """
    header = capture_in_env(env, ["samtools", "view", "-H", bam])
    if not header.strip():
        raise ValueError(
            "samtools view -H %s returned no header. The BAM may be truncated or unreadable, or "
            "samtools could not run%s." % (bam, " in %s" % env if env else "")
        )
    names = []
    for line in header.splitlines():
        if line.startswith("@SQ\t"):
            for field in line.split("\t"):
                if field.startswith("SN:"):
                    names.append(field[3:])
    return names


def check_bam_references(bams: Sequence[str], assembly: str, env: Optional[str]) -> int:
    """Confirm supplied BAMs were aligned against *assembly*. Returns the overlap count.

    As with :func:`check_depth_table`: a BAM aligned against a catalogue of several assemblies is
    well formed, but the binners that read BAMs produce no bins without an error when no contigs
    match (as happened with `coverage --keep-bams` and a label). Reads one BAM header before any
    alignment or env probe.
    """
    contigs = {
        contig_id(header)
        for header, _sequence in iter_fasta(assembly, desc="binning: reading the assembly")
    }
    if not contigs:
        raise ValueError("%s has no contigs to compare the BAMs against" % assembly)
    first = min(bams)
    names = bam_reference_names(first, env)
    if not names:
        raise ValueError("%s has no @SQ reference lines; is it a BAM?" % first)
    overlap = contigs.intersection(names)
    if not overlap:
        raise ValueError(
            "%s names none of %s's contigs: its first reference is %r and the assembly's is %r.\n"
            "A BAM aligned against a concatenated catalogue names contigs 'label<sep>contig' and "
            "the assembly names them 'contig'; reheader the BAM, or pass the catalogue as -a."
            % (first, assembly, names[0], min(contigs))
        )
    if len(overlap) < len(contigs):
        comm(
            "%d of %d assembly contig(s) are in %s; the rest have no coverage in it"
            % (len(overlap), len(contigs), os.path.basename(first))
        )
    return len(overlap)


def stage_supplied_bams(bam_dir: str, work: str) -> List[str]:
    """Symlink the BAMs in *bam_dir* into *work*, and return the links.

    Symlinked because they can be tens of gigabytes per sample and are only read. Supplied BAMs are
    never deleted: `--keep-bams` does not apply and `_discard_alignments` is skipped.
    """
    ensure_dir(work)
    staged = []
    for name in sorted(listdir(bam_dir)):
        if not name.endswith(".bam"):
            continue
        source = os.path.abspath(os.path.join(bam_dir, name))
        link = os.path.join(work, name)
        if not os.path.lexists(link):
            os.symlink(source, link)
        staged.append(link)
        index = source + ".bai"
        if os.path.isfile(index) and not os.path.lexists(link + ".bai"):
            os.symlink(index, link + ".bai")
    return staged


def check_depth_table(path: str, assembly: str) -> int:
    """Confirm a precomputed depth table describes *assembly*. Returns the number of samples.

    A table built for a different assembly is well formed (the cohort coverage stage maps every
    sample to one concatenated catalogue), so contig names are compared. No overlap is an error;
    partial overlap is reported:

    * contigs in the assembly but not the table have no coverage, and metaBAT2 and MaxBin2 leave
      them unbinned
    * contigs in the table but not the assembly are ignored, as expected for a cohort-wide table
    """
    contigs = depth_table_contigs(path)
    if not contigs:
        error("%s has a header but no contigs; there is nothing to bin." % path)
    with open(path) as fh:
        samples = len(depth_means(fh.readline().rstrip("\n").split("\t")))
    in_assembly = set(_assembly_contigs(assembly))
    shared = len(in_assembly.intersection(contigs))
    if not shared:
        error(
            "none of the %d contigs in %s are in %s; the table is for a different "
            "assembly.\nContig names must match the first word of the assembly's headers."
            % (len(contigs), path, assembly)
        )
    comm(
        "depth table: %d contig(s) over %d sample(s), %d of the assembly's %d contig(s) covered"
        % (len(contigs), samples, shared, len(in_assembly))
    )
    if shared < len(in_assembly):
        comm(
            "%d assembly contig(s) have no row in the depth table and will be left unbinned"
            % (len(in_assembly) - shared)
        )
    if shared < len(contigs):
        comm(
            "%d row(s) in the depth table name contigs that are not in this assembly; they are "
            "ignored (expected when the table covers a whole cohort's catalogue)"
            % (len(contigs) - shared)
        )
    return samples


def _run_metabat2(args, env, work, assembly_copy, depth):
    announcement("RUNNING METABAT2")
    metabat_len = max(args.min_len, METABAT_MIN_LEN)
    comm("Starting binning with metaBAT2...")
    run(
        fill_command(
            METABAT2,
            assembly=assembly_copy,
            depth=depth,
            out=args.output,
            metabat_len=metabat_len,
            threads=args.threads,
            seed=METABAT2_SEED,
        ),
        env=env,
        tool="metabat2",
    )
    # metaBAT2 also writes non-genome files under the output prefix: the --unbinned leftovers,
    # contigs rejected as too short or too low-depth, and two text summaries. They are moved to
    # metabat2_extra so only bins remain.
    bins_dir = os.path.join(args.output, "metabat2_bins")
    if dry_run():
        return
    # metaBAT2 appends "total_depth=.. sample_depths=.." to contig headers; strip it so contig ids
    # match the assembly and the other binners.
    #
    # FASTA_EXTENSIONS, not BIN_EXTENSION: the files still have metaBAT2's ".fa" names until
    # renumbering below.
    for name in sorted(listdir(bins_dir)):
        if name.endswith(FASTA_EXTENSIONS) and name not in METABAT2_NON_BINS:
            path = os.path.join(bins_dir, name)
            records = list(iter_fasta(path))
            if any(" " in h or "\t" in h for h, _ in records):
                with open(path, "w") as out:
                    out.writelines(
                        ">%s\n%s\n" % (contig_id(header), seq) for header, seq in records
                    )

    extras = os.path.join(args.output, "metabat2_extra")
    for name in sorted(listdir(bins_dir)):
        is_non_bin = name.endswith((".txt", ".tsv")) or name in METABAT2_NON_BINS
        if not is_non_bin:
            continue
        ensure_dir(extras)
        os.replace(os.path.join(bins_dir, name), os.path.join(extras, name))
        comm("moved metaBAT2's %s out of the bin set (it is not a genome) into %s" % (name, extras))

    # Renumber last, after the non-bin files are moved out, so they take no bin numbers.
    renumber_bins(bins_dir)


def renumber_bins(bins_dir: str) -> int:
    """Rename every FASTA in *bins_dir* to bin_001.fasta, bin_002.fasta, ... Returns the count.

    Bins are ordered numerically by the last number in their filename, so ``bin.2.fa`` comes before
    ``bin.10.fa``. Files without a number sort last, by name.

    Files are first moved to temporary names, since an existing ``bin_002.fasta`` could otherwise
    be overwritten.
    """

    def order(name: str) -> Tuple[int, float, str]:
        digits = re.findall(r"\d+", os.path.splitext(name)[0])
        return (0, int(digits[-1]), name) if digits else (1, float("inf"), name)

    names = sorted(
        (n for n in listdir(bins_dir) if n.endswith(FASTA_EXTENSIONS)),
        key=order,
    )
    staged = []
    for i, name in enumerate(names, start=1):
        temporary = os.path.join(bins_dir, ".renumber.%d" % i)
        os.replace(os.path.join(bins_dir, name), temporary)
        staged.append((temporary, bin_filename(i)))
    for temporary, final in staged:
        os.replace(temporary, os.path.join(bins_dir, final))
    return len(staged)


def _run_maxbin2(args, env, work, assembly_copy, depth):
    announcement("RUNNING MAXBIN2")
    # One abundance file per sample (contig name and mean depth), taken from the shared table; see
    # _depth_table.
    comm("splitting the depth table into per-sample abundance files")
    abund_list = os.path.join(work, "mb2_abund_list.txt")
    if dry_run():
        markers = MAXBIN_MARKERS_UNIVERSAL if args.universal else MAXBIN_MARKERS_BACTERIAL
        maxbin_out = os.path.join(work, "maxbin2_out")
        run(
            fill_command(
                MAXBIN2,
                assembly=assembly_copy,
                markers=markers,
                threads=args.threads,
                min_len=args.min_len,
                maxbin_out=maxbin_out,
                abund_list=abund_list,
                max_iteration=getattr(args, "maxbin2_max_iteration", MAXBIN2_MAX_ITERATION),
            ),
            env=env,
            tool="run_MaxBin.pl",
        )
        return
    with open(depth) as fh:
        header = fh.readline().rstrip("\n").split("\t")
    means = depth_means(header)
    with open(abund_list, "w") as listing:
        for i, stem in zip(means, maxbin2_abundance_stems(header, means)):
            per = os.path.join(work, "mb2_%s.txt" % stem)
            with open(depth) as fh, open(per, "w") as out:
                # The first line is the header read above. It used to be recognised by
                # "totalAvgDepth" appearing anywhere in the line, which dropped any contig
                # named with that string in it.
                next(fh, None)
                for line in fh:
                    if not line.strip():
                        continue
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) <= i:
                        error(
                            "%s has a row with %d column(s) where the header has %d: %s\n"
                            "Every row of a depth table needs one value per sample column."
                            % (depth, len(cols), len(header), cols[0] if cols else "")
                        )
                    out.write("%s\t%s\n" % (cols[0], cols[i]))
            listing.write(os.path.abspath(per) + "\n")

    markers = MAXBIN_MARKERS_UNIVERSAL if args.universal else MAXBIN_MARKERS_BACTERIAL
    maxbin_out = os.path.join(work, "maxbin2_out")
    ensure_dir(maxbin_out)
    comm("Starting binning with MaxBin2...")
    out_bins = os.path.join(args.output, "maxbin2_bins")
    try:
        run(
            fill_command(
                MAXBIN2,
                assembly=assembly_copy,
                markers=markers,
                threads=args.threads,
                min_len=args.min_len,
                maxbin_out=maxbin_out,
                abund_list=abund_list,
                max_iteration=getattr(args, "maxbin2_max_iteration", MAXBIN2_MAX_ITERATION),
            ),
            env=env,
            tool="run_MaxBin.pl",
        )
    except ToolError as exc:
        if not maxbin2_found_too_few_markers(maxbin_out, str(exc)):
            raise
        _maxbin2_cannot_bin(out_bins)
        return

    ensure_dir(out_bins)
    if dry_run():
        return
    n = 0
    for f in sorted(os.listdir(maxbin_out)):
        if f.startswith("bin") and f.endswith(".fasta"):
            n += 1
            os.replace(os.path.join(maxbin_out, f), os.path.join(out_bins, bin_filename(n)))
    if n == 0:
        if maxbin2_found_too_few_markers(maxbin_out):
            _maxbin2_cannot_bin(out_bins)
            return
        # Without that message, no bins means MaxBin2 did not finish its work, which stays
        # fatal.
        error(
            "MaxBin2 produced no bins, and its log (%s) does not say the dataset has too few "
            "marker genes. Exiting." % os.path.join(maxbin_out, "bin.log")
        )
    comm("MaxBin2 finished successfully, and found %d bins!" % n)


#: What MaxBin2 prints, and writes to ``<out>.log``, when the median number of marker genes per
#: contig set is 1 or less. It then stops, as it cannot seed its EM step. The assembly has too few
#: marker genes to bin, which is a result about the sample, not a failure of the run.
MAXBIN2_TOO_FEW_MARKERS = "Marker gene search reveals that the dataset cannot be binned"


def maxbin2_found_too_few_markers(maxbin_out: str, output: str = "") -> bool:
    """Whether MaxBin2 stopped because the dataset has too few marker genes to bin.

    Looked for in the text of its failure (*output*) and in the log MaxBin2 writes beside its bins
    (``<maxbin_out>/bin.log``), since which of the two holds the line depends on how it exited.
    """
    if MAXBIN2_TOO_FEW_MARKERS in output:
        return True
    log = os.path.join(maxbin_out, "bin.log")
    try:
        with open(log, errors="replace") as fh:
            return any(MAXBIN2_TOO_FEW_MARKERS in line for line in fh)
    except OSError:
        return False


def _maxbin2_cannot_bin(out_bins: str) -> None:
    """Leave MaxBin2 an empty bin set after it found too few marker genes, and say so."""
    ensure_dir(out_bins)
    for name in listdir(out_bins):
        if name.endswith(FASTA_EXTENSIONS):
            os.remove(os.path.join(out_bins, name))
    warning(
        'MaxBin2 found too few marker genes to bin this assembly ("%s"), so %s is empty. '
        "The other binners still run, and bin_refinement drops an empty set. This is common for "
        "a small or low-diversity assembly." % (MAXBIN2_TOO_FEW_MARKERS, out_bins)
    )


def _run_concoct(args, env, work, assembly_copy):
    announcement("RUNNING CONCOCT")
    depth = os.path.join(work, "concoct_depth.txt")
    bed = os.path.join(work, "assembly_10K.bed")
    comp = os.path.join(work, "assembly_10K.fa")
    if dry_run() or not (os.path.isfile(depth) and os.path.getsize(depth)):
        comm("indexing .bam alignment files...")
        for f in sorted(listdir(work)):
            if f.endswith(".bam"):
                run(
                    fill_command(SAMTOOLS_INDEX, threads=args.threads, bam=os.path.join(work, f)),
                    env=env,
                    tool="samtools index",
                )
        comm("cutting up contigs into 10kb fragments for CONCOCT...")
        run(
            fill_command(CONCOCT_CUTUP, assembly=assembly_copy, bed=bed),
            env=env,
            tool="cut_up_fasta.py",
            log_path=comp,
        )
        comm("estimating contig fragment coverage...")
        run(
            fill_command(CONCOCT_COVERAGE, bed=bed, bams=_bams(work)),
            env=env,
            tool="concoct_coverage_table.py",
            log_path=depth,
        )

    concoct_out = os.path.join(work, "concoct_out")
    ensure_dir(concoct_out)
    comm("Starting binning with CONCOCT...")
    run(
        fill_command(
            CONCOCT,
            min_len=args.min_len,
            threads=args.threads,
            cov=depth,
            comp=comp,
            concoct_out=os.path.join(concoct_out, ""),
            seed=CONCOCT_SEED,
        ).rstrip(),
        env=env,
        tool="concoct",
        # CONCOCT forks ``-t`` workers that each use BLAS, so BLAS threads are limited. See
        # THREAD_LIMITS: unlimited, this took 30 CPU-hours per sample instead of 5.6.
        extra_env=THREAD_LIMITS,
    )
    clustering = os.path.join(concoct_out, "clustering_gt%d.csv" % args.min_len)
    merged = os.path.join(concoct_out, "clustering_gt%d_merged.csv" % args.min_len)
    comm("merging 10kb fragments back into contigs")
    run(
        fill_command(CONCOCT_MERGE, clustering=clustering),
        env=env,
        tool="merge_cutup_clustering.py",
        log_path=merged,
    )
    comm("splitting contigs into bins")
    if not dry_run():
        _split_concoct_bins(merged, assembly_copy, os.path.join(args.output, "concoct_bins"))
    comm("CONCOCT finished successfully!")


def resolve_device(device: str, env: str) -> str:
    """Turn ``--device`` into a concrete ``cpu`` or ``cuda[:N]`` for the binner about to run.

    Only ``auto`` is resolved, by asking torch in the binner's own env, since each learned binner's
    env has its own pytorch. Any failure of the probe resolves to the CPU.
    """
    if device != "auto":
        return device
    probe = "import torch; print('cuda' if torch.cuda.is_available() else 'cpu')"
    try:
        lines = capture_in_env(env, ["python", "-c", probe]).strip().splitlines()
        chosen = lines[-1].strip() if lines else ""
    except (OSError, IndexError, ValueError):
        chosen = ""
    if chosen != "cuda":
        comm("--device auto: no usable GPU in %s, training on the CPU" % env)
        return "cpu"
    comm("--device auto: training on the GPU (torch sees one in %s)" % env)
    return "cuda"


def gpu_pin(device: str) -> Optional[Dict[str, str]]:
    """``extra_env`` pinning a child to the card ``--device cuda:N`` names, else None.

    Only COMEBin takes a device index. SemiBin2 (``--engine gpu``) and VAMB (``--cuda``) take only
    the kind, so torch uses device 0 and a run asked for another card trains on the wrong one.
    ``CUDA_VISIBLE_DEVICES`` makes the requested card the child's device 0 for all three. Bare
    ``cuda`` and ``auto`` are left unpinned.

    A malformed index returns None and is passed to the tool, which reports it.
    """
    if not device.startswith("cuda:"):
        return None
    index = device.split(":", 1)[1].strip()
    if not index.isdigit():
        return None
    # base={} returns only this variable, to merge into the child's environment.
    return _limits.gpu_env(int(index), base={})


def gpu_preflight(args, device: str) -> None:
    """Report the card this step will train on, and stop if it cannot be used.

    Called once per learned binner, after :func:`resolve_device`, because for ``--device auto``
    the device is known only after the binner's env has been probed. The check itself is
    :func:`metawrap2.limits.gpu_preflight`.

    A missing card index stops the run before a step that can take hours. A card in use only
    warns, unless ``--gpu-strict`` or ``[limits] gpu_strict`` is set.

    Skipped under ``--dry-run``, which often runs on a different machine from the real run.
    """
    if dry_run():
        return
    report = _limits.gpu_preflight(device, strict=getattr(args, "strict_gpu", False))
    if not report.message:
        return
    if not report.ok:
        error(report.message)
    (warning if report.contended else comm)(report.message)


def _semibin2_has_must_link_contig(assembly: str) -> bool:
    """Check whether SemiBin2 can generate self-supervised must-link pairs.

    SemiBin2 requires at least one contig >= 4000 bp to generate
    must-link pairs. Assemblies without qualifying contigs cannot
    be trained in self-supervised mode.
    """
    # Quiet: any() stops at the first long contig, usually within the first records.
    return any(len(seq) >= SEMIBIN2_MUST_LINK_LEN for _, seq in iter_fasta(assembly, quiet=True))


def _semibin2_multi_bins(out: str, separator: str = _binsplit.SEPARATOR) -> str:
    """The directory holding multi_easy_bin's bins, gathering a per-sample layout if that is what
    SemiBin2 wrote.

    ``multi_easy_bin`` bins each sample on its own and writes
    ``<out>/samples/<sample>/output_bins``, so looking only in ``<out>/output_bins`` ended every
    ``--binsplit --semibin2`` run at `_adopt_bins`' error after the training had been paid for.

    SemiBin2 writes those bins with the sample prefix taken off each contig name (``k141_1``, not
    ``S1~k141_1``). The prefix is put back here, so the bins name the same contigs as the
    catalogue and as the other binners' bins, two samples' ``k141_1`` stay apart, and
    `_post_split` can split them into ``semibin2_bins_split/<sample>/`` like every other set.

    A flat ``<out>/output_bins`` is used as it stands, so a SemiBin2 version that writes one
    directory needs no change here.
    """
    flat = os.path.join(out, SEMIBIN2_BIN_DIR)
    samples_root = os.path.join(out, SEMIBIN2_SAMPLES_DIR)
    if os.path.isdir(flat) or not os.path.isdir(samples_root):
        return flat
    per_sample = [
        (sample, os.path.join(samples_root, sample, SEMIBIN2_BIN_DIR))
        for sample in sorted(listdir(samples_root))
    ]
    per_sample = [(sample, path) for sample, path in per_sample if os.path.isdir(path)]
    if not per_sample:
        return flat  # _adopt_bins reports the missing directory
    ensure_dir(flat)
    moved = 0
    for sample, path in per_sample:
        prefix = sample + separator
        for name in sorted(listdir(path)):
            if not name.endswith(FASTA_EXTENSIONS):
                continue
            source = os.path.join(path, name)
            with open(os.path.join(flat, "%s_%s" % (sample, name)), "w") as fh:
                for header, seq in iter_fasta(source):
                    contig = contig_id(header)
                    if not contig.startswith(prefix):
                        contig = prefix + contig
                    fh.write(">%s\n%s\n" % (contig, seq))
            os.remove(source)
            moved += 1
    comm(
        "SemiBin2 binned each sample separately: %d bin(s) from %d sample(s)"
        % (moved, len(per_sample))
    )
    return flat


def _run_semibin2(args, env, work, assembly_copy):
    """Bin with SemiBin2, which reads the BAMs itself rather than a depth table.

    Runs in ``metawrap2-learned`` (for pytorch), not the binning env.

    SemiBin2 reads the BAMs directly. ``--depth-metabat2`` would reuse metaBAT2's table, but
    SemiBin2 accepts it only with a pretrained ``--environment`` model, not when training on the
    sample. benchmarks/configurations.toml compares the costs.
    """
    announcement("RUNNING SEMIBIN2")

    # Self-supervised SemiBin2 needs contigs >= 4000 bp for
    # must-link pair generation. An assembly without qualifying
    # contigs cannot be used to train the model.
    #
    # Skip this check during --dry-run because the staged assembly
    # has not been created yet.
    if not dry_run() and not _semibin2_has_must_link_contig(assembly_copy):
        ensure_dir(os.path.join(args.output, "semibin2_bins"))

        warning(
            "Skipping SemiBin2: no contigs >= %d bp in %s. "
            "Self-supervised training cannot generate must-link pairs. "
            "Other binning methods will be preserved." % (SEMIBIN2_MUST_LINK_LEN, assembly_copy)
        )
        return

    device = resolve_device(args.device, env)
    gpu_preflight(args, device)
    out = os.path.join(work, "semibin2_out")
    comm("Starting binning with SemiBin2...")
    separator = getattr(args, "binsplit", "") or ""
    fields = {
        "assembly": assembly_copy,
        "bams": _bams(work),
        "out": out,
        "threads": args.threads,
        "min_len": args.min_len,
        "seed": SEMIBIN2_SEED,
        "tmp": short_tmpdir(os.path.join(work, "tmp-semibin2")),
        # SemiBin2 calls the accelerator "gpu"; --device uses "cuda" as the other binners do.
        "engine": "gpu" if device.startswith("cuda") else "cpu",
    }
    if separator:
        comm("multi-sample mode: SemiBin2 fits one model over every sample's contigs")
        command = fill_command(SEMIBIN2_MULTI, separator=separator, **fields)
    else:
        command = fill_command(SEMIBIN2, **fields)
    if getattr(args, "long_read_type", None):
        # SemiBin2's default features assume short-read coverage. The type comes from
        # metawrap2.longreads, which also sets Flye's flag and minimap2's preset.
        command += " --sequencing-type=%s" % _long.resolve(args.long_read_type).semibin2_type
        comm("SemiBin2 in long-read mode")
    run(command, env=env, tool="SemiBin2", extra_env=gpu_pin(device))

    produced = os.path.join(out, SEMIBIN2_BIN_DIR)
    if separator and not dry_run():
        produced = _semibin2_multi_bins(out, separator)
    _adopt_bins(produced, os.path.join(args.output, "semibin2_bins"), "SemiBin2")


#: Binners that split bins per sample themselves when given a separator (SemiBin2 via
#: multi_easy_bin -s, VAMB via -o). Each of their bins then holds one sample's contigs.
NATIVE_BINSPLIT: Tuple[str, ...] = ("semibin2", "vamb")


def _post_split(args, selected: List[str]) -> None:
    """Lay out each bin set per sample, into <bins>_split/<sample>/ and a flat <binner>_split_bins.

    The originals are kept: the catalogue-wide bins are what a chimerism check should see, and
    consolidation needs per-sample sets matching per-sample assemblies.

    SemiBin2 and VAMB split by sample themselves, so each of their bins comes out as one piece,
    but they go through the same layout. They were skipped, which left their bins in one flat
    directory with no record of which sample each came from.
    """
    if dry_run():
        return
    for binner in selected:
        native = binner in NATIVE_BINSPLIT
        if native:
            comm("%s split its own bins by sample (it was given the separator)" % binner)
        bins_dir = os.path.join(args.output, "%s_bins" % binner)
        if not os.path.isdir(bins_dir):
            continue
        out_dir = os.path.join(args.output, "%s_bins_split" % binner)
        report = _binsplit.split_bin_set(bins_dir, out_dir, args.binsplit)
        # Also a flat directory of `<sample>~bin_xxx.fasta` hard links, for tools that expect a
        # folder of FASTA files, such as the benchmark scorer, which reads top-level `*_bins`
        # directories.
        flat_dir = os.path.join(args.output, "%s_split_bins" % binner)
        linked = _binsplit.flatten_split_bins(out_dir, flat_dir)
        comm(
            "%s: %d catalogue bin(s) -> %d per-sample bin(s) across %d sample(s); %d linked into %s"
            % (
                binner,
                report.bins_in,
                report.pieces_out,
                len(report.labels),
                linked,
                os.path.basename(flat_dir),
            )
        )
        if report.unprefixed_contigs:
            warning(
                "%s: %d contig(s) had no '%s' prefix and were left out of the split. The "
                "assembly is not a catalogue built by `coverage`, so --binsplit has nothing "
                "to split" % (binner, report.unprefixed_contigs, args.binsplit)
            )
        elif not report.worthwhile and not native:
            comm(
                "%s: no bin has contigs from more than one sample; multi-split binning gave "
                "the same bins per-sample binning would" % binner
            )


def _adopt_bins(produced: str, bins_dir: str, tool: str) -> None:
    """Move *tool*'s bins out of its own output tree into *bins_dir* and give them canonical names.

    The learned binners write bins into their own subdirectory, with their own names, beside other
    files. Bins are moved, not copied, so nothing that walks the output counts them twice.

    These tools exit 0 and write nothing when no cluster reaches their minimum bin size. That
    leaves an empty set with a warning, as metaBAT2 finding no bin does, and the other binners'
    sets are kept; a tool that exits non-zero has already stopped the run. Stopping here instead
    failed a whole cohort step on one shallow sample after metaBAT2's bins were written.
    """
    ensure_dir(bins_dir)
    if dry_run():
        return
    if not os.path.isdir(produced):
        warning(
            "%s finished but wrote no %s, so %s is empty. It exits with success and writes "
            "nothing when no cluster reaches its minimum bin size; its log says whether that is "
            "what happened. The other binners' sets are kept." % (tool, produced, bins_dir)
        )
        return
    for name in sorted(listdir(produced)):
        if name.endswith(FASTA_EXTENSIONS):
            os.replace(os.path.join(produced, name), os.path.join(bins_dir, name))
    n = renumber_bins(bins_dir)
    if n == 0:
        warning(
            "%s found no bins (no cluster reached its minimum bin size), so %s is empty. The "
            "other binners' sets are kept." % (tool, bins_dir)
        )
        return
    comm("%s finished successfully, and found %d bins!" % (tool, n))


def _run_vamb(args, env, work, assembly_copy):
    """Bin with VAMB, which reads the BAM directory rather than individual BAMs or a depth table.

    Runs in ``metawrap2-learned`` (for pytorch).

    VAMB refuses an existing ``--outdir``, so it is cleared first, which would otherwise break
    ``--resume`` after an interrupted VAMB. The checkpoint has already marked this stage for a
    rerun, so the directory holds no results.
    """
    announcement("RUNNING VAMB")
    device = resolve_device(args.device, env)
    gpu_preflight(args, device)
    out = os.path.join(work, "vamb_out")
    if not dry_run() and os.path.isdir(out):
        comm("clearing %s; VAMB will not write into an existing directory" % out)
        shutil.rmtree(out)
    comm("Starting binning with VAMB...")
    run(
        fill_command(
            VAMB,
            out=out,
            assembly=assembly_copy,
            bamdir=work,
            min_len=max(args.min_len, VAMB_MIN_CONTIG_LEN),
            threads=args.threads,
            minfasta=VAMB_MIN_FASTA,
            seed=VAMB_SEED,
            separator=getattr(args, "binsplit", "") or "",
            cuda="--cuda" if device.startswith("cuda") else "",
        ),
        env=env,
        tool="vamb",
        # --cuda selects a GPU; the pin selects which one. See gpu_pin.
        extra_env=gpu_pin(device),
    )
    _adopt_bins(os.path.join(out, VAMB_BIN_DIR), os.path.join(args.output, "vamb_bins"), "VAMB")


def _comebin_assembly(args, work: str, assembly_copy: str) -> str:
    """Return the assembly for COMEBin, length-filtered first if ``-l`` asks for more than it is.

    COMEBin's wrapper has no ``--contig_len`` (see COMEBIN_MIN_LEN), so a higher ``-l`` is applied
    by filtering the input, keeping COMEBin consistent with the other binners. When ``-l`` is at or
    below COMEBin's minimum, the shared copy is returned unchanged.
    """
    if args.min_len <= COMEBIN_MIN_LEN:
        return assembly_copy
    filtered = os.path.join(work, "assembly_comebin.fa")
    comm(
        "filtering the assembly to >=%d bp for COMEBin, which has no minimum-length option"
        % args.min_len
    )
    if dry_run():
        return filtered
    kept = 0
    with open(filtered, "w") as out:
        for header, seq in iter_fasta(assembly_copy, desc="binning: filtering for COMEBin"):
            if len(seq) >= args.min_len:
                out.write(">%s\n%s\n" % (header, seq))
                kept += 1
    if kept == 0:
        error(
            "no contig in %s is %d bp or longer, so COMEBin has nothing to bin. Lower -l."
            % (args.assembly, args.min_len)
        )
    return filtered


def _run_comebin(args, env, work, assembly_copy):
    """Bin with COMEBin, which reads the BAM directory and picks between its own candidate bin sets.

    Runs in ``metawrap2-learned`` (for pytorch).

    COMEBin produces Leiden clusterings at several resolutions, scores them on single-copy marker
    genes, and writes the best; only that set is adopted. ``run_comebin.sh`` skips stages whose
    intermediate files exist, so a ``--resume`` of an interrupted COMEBin keeps its output
    directory, which avoids redoing the expensive augmentation stage. A fresh run, or one whose
    options changed, starts from an empty directory (see :func:`clear_binner`).
    """
    announcement("RUNNING COMEBIN")
    device = resolve_device(args.device, env)
    # Check before the output directory is made and the augmentation pass starts. COMEBin can run
    # for hours.
    gpu_preflight(args, device)
    if not device.startswith("cuda"):
        # Reported here rather than at --preset time, because `--device auto` resolves to the CPU
        # only once this binner's env has been probed. SemiBin2 and VAMB get no such note: their
        # CPU runs cost hours, not days (see DEFAULT_LEARNED_DEVICE and the tier table).
        warning(COMEBIN_CPU_NOTE)
    pin = gpu_pin(device)
    out = os.path.join(work, "comebin_out")
    ensure_dir(out)
    seed = getattr(args, "comebin_seed", COMEBIN_SEED)
    # COMEBin accepts an index, but is pinned like the other two and given plain `cuda`, since an
    # index other than 0 is out of range in a one-device view.
    passed_device = "cuda" if pin else device
    comm("Starting binning with COMEBin...")
    run(
        fill_command(
            COMEBIN,
            assembly=_comebin_assembly(args, work, assembly_copy),
            out=out,
            bamdir=work,
            threads=args.threads,
            device=passed_device,
            seed=seed,
        ),
        env=env,
        tool="run_comebin.sh",
        extra_env=pin,
    )
    training = None
    if not dry_run():
        # Before the bins are adopted, so a run that fails there still reports how it trained.
        training = parse_comebin_training(out, seed=seed, device=passed_device)
        training["device_requested"] = device
        comm(describe_comebin_training(training))
        write_comebin_training(args.output, training)
    _adopt_bins(
        os.path.join(out, COMEBIN_BIN_DIR), os.path.join(args.output, "comebin_bins"), "COMEBin"
    )
    return training


#: An epoch line of COMEBin's training log, ``NN training: epoch=113/200, batches=...``.
_COMEBIN_EPOCH = re.compile(r"training: epoch=(\d+)/(\d+)")
#: Lines that open a training session. The log is appended to, so a run resumed after an
#: interrupted training holds more than one session, and only the last describes the embeddings.
_COMEBIN_SESSION_START = ("Start SimCLR training for", "NN training preflight:")
_COMEBIN_FINISHED = ("Training has finished.", "Finish training.")


def _comebin_config(path: str) -> Dict[str, object]:
    """``seed``, ``epochs``, ``earlystop`` and ``device`` from COMEBin's ``config.yml``.

    COMEBin writes it with ``yaml.dump`` of its argparse namespace, so the file carries python
    tags (``!!python/object:argparse.Namespace``) and the device is a ``torch.device`` written as
    ``!!python/object/apply:torch.device`` followed by ``- cuda`` and ``- 0``. A safe YAML loader
    refuses those tags, so the few keys needed are read line by line. Missing keys are left out.
    """
    found: Dict[str, object] = {}
    try:
        with open(path) as fh:
            lines = fh.read().splitlines()
    except OSError:
        return found
    for i, line in enumerate(lines):
        if line[:1] in (" ", "-", "!") or ":" not in line:
            continue
        key, _, value = line.partition(":")
        key, value = key.strip(), value.strip()
        if key == "device":
            if value.startswith("!!python/object/apply:torch.device"):
                parts = []
                for item in lines[i + 1 :]:
                    stripped = item.strip()
                    if not stripped.startswith("- "):
                        break
                    parts.append(stripped[2:].strip().strip("'\""))
                if parts:
                    found["device"] = ":".join(parts)
            elif value and not value.startswith("!!"):
                found["device"] = value.strip("'\"")
        elif key in ("seed", "epochs"):
            if value.isdigit():
                found[key] = int(value)
            elif value in ("null", "~", ""):
                found[key] = None
        elif key == "earlystop":
            found[key] = value.lower() == "true"
    return found


def parse_comebin_training(out: str, seed: Optional[int], device: str) -> Dict[str, object]:
    """What COMEBin's training did, read from the files it leaves under its ``-o`` directory *out*.

    The epoch reached is the number on the last ``training: epoch=N/M`` line of
    ``comebin_res/training.log`` in the last training session, and the schedule is its ``M``
    (``epochs`` in ``config.yml`` otherwise). Training counts as finished when
    ``Training has finished.`` follows. A finished run that stopped before its schedule was ended
    by ``--earlystop``.

    The seed and device are COMEBin's own record of them (``config.yml``, then the preflight line
    of the log) where it wrote one, and the values MetaWrap2 passed (*seed*, *device*) otherwise;
    ``seed_source`` and ``device_source`` say which. ``status`` is one of ``early stop``,
    ``full schedule``, ``unfinished``, ``no epoch lines`` and ``no training log``.
    """
    log = os.path.join(out, COMEBIN_TRAINING_LOG)
    config_path = os.path.join(out, COMEBIN_CONFIG)
    config = _comebin_config(config_path)
    summary: Dict[str, object] = {
        "training_log": log,
        "epoch_reached": None,
        "epoch_schedule": config.get("epochs") or None,
        "epoch_lines": 0,
        "training_finished": False,
        "stopped_early": None,
        "early_stop_enabled": config.get("earlystop"),
        "training_sessions": 0,
    }
    preflight_device = None
    try:
        with open(log, errors="replace") as fh:
            lines = fh.read().splitlines()
        summary["status"] = "no epoch lines"
    except OSError:
        lines = []
        summary["status"] = "no training log"
    epochs: List[Tuple[int, int]] = []
    finished = False
    sessions = 0
    for line in lines:
        if any(marker in line for marker in _COMEBIN_SESSION_START):
            # "Start SimCLR training" and the preflight line open the same session, so only a
            # marker after epoch lines or the finish line starts a new one.
            if epochs or finished or not sessions:
                sessions += 1
                epochs, finished = [], False
            match = re.search(r"\bdevice=([^,\s]+)", line)
            if match:
                preflight_device = match.group(1).rstrip(".")
            match = re.search(r"\bepochs=(\d+)|training for (\d+) epochs", line)
            if match and not summary["epoch_schedule"]:
                summary["epoch_schedule"] = int(match.group(1) or match.group(2))
            continue
        match = _COMEBIN_EPOCH.search(line)
        if match:
            epochs.append((int(match.group(1)), int(match.group(2))))
            continue
        if any(marker in line for marker in _COMEBIN_FINISHED) and epochs:
            finished = True
    summary["training_sessions"] = sessions
    if epochs:
        reached, schedule = epochs[-1]
        summary["epoch_reached"] = reached
        summary["epoch_schedule"] = schedule
        summary["epoch_lines"] = len(epochs)
        summary["training_finished"] = finished
        if finished:
            summary["stopped_early"] = reached < schedule
            summary["status"] = "early stop" if reached < schedule else "full schedule"
        else:
            summary["status"] = "unfinished"
    if "seed" in config:
        summary["seed"], summary["seed_source"] = config["seed"], COMEBIN_CONFIG
    else:
        summary["seed"], summary["seed_source"] = seed, "command line"
    if config.get("device"):
        summary["device"], summary["device_source"] = config["device"], COMEBIN_CONFIG
    elif preflight_device:
        summary["device"], summary["device_source"] = preflight_device, COMEBIN_TRAINING_LOG
    else:
        summary["device"], summary["device_source"] = device, "command line"
    return summary


def describe_comebin_training(summary: Dict[str, object]) -> str:
    """One line for the run log: where COMEBin's training stopped, its seed and its device."""
    reached, schedule = summary.get("epoch_reached"), summary.get("epoch_schedule")
    status = summary.get("status")
    if status == "early stop":
        head = "COMEBin stopped at epoch %s of %s (early stop)" % (reached, schedule)
    elif status == "full schedule":
        head = "COMEBin trained the full schedule, epoch %s of %s" % (reached, schedule)
    elif status == "unfinished":
        head = (
            "COMEBin's training log ends at epoch %s of %s with no 'Training has finished.' line"
            % (reached, schedule)
        )
    elif status == "no training log":
        head = "COMEBin wrote no training log at %s, so the epochs it trained are not known" % (
            summary.get("training_log")
        )
    else:
        head = (
            "COMEBin's training log %s has no epoch lines, so the epochs it trained are not "
            % (summary.get("training_log"))
            + "known"
        )
    seed = summary.get("seed")
    return "%s; seed %s, device %s" % (
        head,
        "not set" if seed is None else seed,
        summary.get("device"),
    )


def write_comebin_training(output: str, summary: Dict[str, object]) -> None:
    """Write *summary* to COMEBIN_TRAINING_RECORD in the module's output directory."""
    try:
        with open(os.path.join(output, COMEBIN_TRAINING_RECORD), "w") as fh:
            json.dump(summary, fh, indent=2, sort_keys=True)
            fh.write("\n")
    except OSError as exc:
        warning("could not write %s: %s" % (COMEBIN_TRAINING_RECORD, exc))


def read_comebin_training(output: str) -> Optional[Dict[str, object]]:
    """The summary an earlier run wrote, for a ``--resume`` that skips COMEBin, or None."""
    try:
        with open(os.path.join(output, COMEBIN_TRAINING_RECORD)) as fh:
            data = json.load(fh)
    except (OSError, ValueError):
        return None
    return data if isinstance(data, dict) else None


# ─── MEMORY ESTIMATE ─────────────────────────────────────────────────────────────────────
#
# Peak memory of a step is the largest single process in it (the kernel reports the high-water
# mark of the biggest child), so the estimate is the largest of the stages below, not their sum.
# The aligner and its sort run at the same time and are added together.
#
# What holds the memory, from the code of the tools this module runs:
#
# * SemiBin2 (2.5.0, cluster.run_embed_infomap) with fewer than five BAMs does not use abundance
#   features. It multiplies its contig graph by a depth-similarity matrix that cal_kl builds
#   dense, contigs x contigs in float32, one per sample, and keeps up to three alive at once
#   (the running sum, the previous sample's and the next). It is quadratic in the number of
#   contigs it bins and does not depend on read depth. With five or more BAMs it skips this.
# * ``samtools sort`` holds records until its buffer (``-m`` times threads) fills. See
#   SORT_MEMORY_CEILING_MB in modules/_common.
# * The depth table keeps two sums per contig per sample (metawrap2.depth), and SemiBin2 computes
#   coverage one contig at a time, so neither grows with read depth.
#
# Fit to the binning step's measured peak at 2.1.8, --preset default (metaBAT2 + SemiBin2), where
# the sort ran at samtools' default of 768 MB per thread:
#
#   dataset                        samples   contigs >= 1 kb   dense matrices   measured peak
#   one deep gut sample                  1           311,234   1 x 360.9 GiB       365.6 GiB
#   faecal series                        3            92,227   3 x  31.7 GiB        97.3 GiB
#   four simulated cohorts           10-20      not recorded   none (combined)    24.1-26.4 GiB
#
# Contig counts are those of the published assemblies the runs reused. `deep`, which adds
# COMEBin, peaked at 369 GiB on the deep sample, so COMEBin does not set the peak there. The
# dense matrix accounts for all but 2.3-4.7 GiB of the two real datasets. The simulated cohorts'
# 24-26 GiB is not explained by any mechanism above and is used as an observed figure only. A
# replica of SemiBin2's loop on 20,000 contigs held 1.0, 2.0, 2.45 and 3.0 matrices at one to four
# samples. Three datasets is a thin basis, so the parts that are only observed give a warning,
# and only the dense matrix and the sort buffer, which follow from the inputs, can stop the step.

#: SemiBin2 uses abundance features, and no dense depth matrix, from this many BAMs.
SEMIBIN2_COMBINED_SAMPLES = 5
#: Most dense matrices SemiBin2's depth loop keeps alive at once, and their element size.
SEMIBIN2_DENSE_COPIES = 3
SEMIBIN2_DENSE_ITEM_BYTES = 4
#: The step's peak beyond the dense matrices on the two real datasets: 2.3 to 4.7 GiB at
#: `default`, and up to 8.1 GiB at `deep` (369 GiB on the deep sample).
SEMIBIN2_OTHER_GIB = 9.0
#: Observed binning-step peak with SemiBin2 in combined mode (five or more samples), not explained.
SEMIBIN2_COMBINED_OBSERVED_GIB = 27.0
#: COMEBin's peak resident memory when it trained on a CPU, on a 10-sample simulated cohort.
COMEBIN_OBSERVED_GIB = 12.0
#: The observed figures above come from assemblies of 0.43 to 1.24 Gbp of contigs >= 1 kb. For a
#: smaller assembly they are scaled down in proportion to this size, to no less than the floor.
OBSERVED_ASSEMBLY_BP = 434_000_000
OBSERVED_FLOOR_GIB = 2.0
#: samtools sort's resident memory over its buffer once it spills: 1.17-1.23 on a 4-million-record
#: synthetic fixture at 96, 128 and 160 MB per thread over eight threads.
SORT_RSS_FACTOR = 1.25
#: Bytes a sorted record holds beyond its FASTQ record. The fixture held about 400 bytes per 150 bp
#: read with an 18-character name and four tags, about 80 bytes over the FASTQ record; real
#: aligner output carries more tags and secondary alignments, so this is set higher.
SORT_RECORD_EXTRA_BYTES = 200
#: Resident memory of the aligner per assembly base, for the mapping that runs beside the sort.
#: Taken from index sizes (bwa 1.7 GB and bwa-mem2 5.3 GB on a 228 Mbp assembly) with an
#: allowance for minimap2's ``-x sr`` index; not measured as resident memory in a MetaWrap2 run.
ALIGNER_BYTES_PER_BP: Dict[str, float] = {"minimap2": 8.0, "bwa": 8.0, "bwa-mem2": 30.0}
ALIGNER_BASE_GIB = 1.0
#: ``-l`` values the refusal message tries, to say which would bring SemiBin2's matrix within the
#: budget.
SUGGESTED_MIN_LENGTHS: Tuple[int, ...] = (1500, 2000, 2500, 3000, 4000, 5000)

_GIB = 1024**3


def semibin2_dense_bytes(contigs: int, samples: int) -> int:
    """Bytes of the dense depth matrices SemiBin2 holds at once, binning *contigs* over *samples*.

    0 from SEMIBIN2_COMBINED_SAMPLES samples on, where SemiBin2 uses abundance features instead.
    """
    if samples <= 0 or samples >= SEMIBIN2_COMBINED_SAMPLES or contigs <= 0:
        return 0
    copies = min(samples, SEMIBIN2_DENSE_COPIES)
    return copies * contigs * contigs * SEMIBIN2_DENSE_ITEM_BYTES


def _observed(gib: float, assembly_bp: int) -> int:
    """An observed figure in bytes, scaled down for an assembly smaller than the observed ones."""
    scale = min(1.0, assembly_bp / float(OBSERVED_ASSEMBLY_BP)) if assembly_bp > 0 else 1.0
    return int(max(OBSERVED_FLOOR_GIB, gib * scale) * _GIB)


class BinningMemory:
    """The binning step's estimated peak memory, by stage.

    *firm* holds the parts that follow from the inputs (SemiBin2's dense matrices, the sort
    buffer); *conservative* adds the parts only observed on the runs in the table above.
    """

    def __init__(self) -> None:
        self.firm: Dict[str, int] = {}
        self.conservative: Dict[str, int] = {}

    @property
    def firm_bytes(self) -> int:
        return max(self.firm.values(), default=0)

    @property
    def conservative_bytes(self) -> int:
        return max(self.conservative.values(), default=0)

    def breakdown(self) -> str:
        return ", ".join(
            "%s %s" % (stage, _limits.human(size))
            for stage, size in sorted(self.conservative.items(), key=lambda item: -item[1])
        )


def estimate_binning_memory(
    *,
    binners: Sequence[str],
    samples: int,
    semibin2_contigs: int,
    assembly_bp: int,
    largest_sample_reads: int = 0,
    read_record_bytes: float = 0.0,
    aligner: Optional[str] = None,
    sort_buffer_bytes: int = 0,
) -> BinningMemory:
    """Estimate the binning step's peak memory from what is known before it starts.

    *semibin2_contigs* is the number of contigs SemiBin2 will bin (those of at least ``-l``; with
    ``--binsplit``, the most any one sample has). *aligner* is None when nothing is aligned
    (``--depth`` or ``--bams``). *sort_buffer_bytes* is ``samtools sort -m`` times its threads.
    See the table above for the data the constants were fitted to.
    """
    memory = BinningMemory()
    if aligner:
        # The buffer fills and spills, so the sort holds the smaller of the buffer and the
        # largest sample's records; with no read count, the whole buffer.
        sort = int(sort_buffer_bytes * SORT_RSS_FACTOR)
        records = largest_sample_reads * (read_record_bytes + SORT_RECORD_EXTRA_BYTES)
        if records:
            sort = int(min(sort, records))
        mapper = int(
            ALIGNER_BASE_GIB * _GIB + assembly_bp * ALIGNER_BYTES_PER_BP.get(aligner, 30.0)
        )
        memory.firm["alignment sort"] = sort
        memory.conservative["alignment and sort"] = sort + mapper
    if "semibin2" in binners:
        dense = semibin2_dense_bytes(semibin2_contigs, samples)
        if dense:
            memory.firm["SemiBin2 depth matrices"] = dense
            memory.conservative["SemiBin2"] = dense + int(SEMIBIN2_OTHER_GIB * _GIB)
        else:
            memory.conservative["SemiBin2"] = _observed(SEMIBIN2_COMBINED_OBSERVED_GIB, assembly_bp)
    if "comebin" in binners:
        memory.conservative["COMEBin"] = _observed(COMEBIN_OBSERVED_GIB, assembly_bp)
    return memory


def _scan_assembly(path: str, min_len: int, separator: str = "") -> Tuple[int, Dict[str, list]]:
    """Total bases of *path* and the lengths of its contigs of at least *min_len*, by sample.

    The sample is the label before *separator* in a ``--binsplit`` catalogue, and ``""``
    otherwise. Sequence lines are measured without being joined.
    """
    from ..io.stream import stream_file

    total = 0
    lengths: Dict[str, list] = {}
    label = ""
    current = -1

    def close() -> None:
        if current >= min_len:
            lengths.setdefault(label, []).append(current)

    with stream_file(path, desc="binning: measuring the assembly") as fh:
        for line in fh:
            if line.startswith(">"):
                close()
                name = line[1:].split(None, 1)[0] if line[1:].strip() else ""
                label = name.split(separator, 1)[0] if separator and separator in name else ""
                current = 0
            elif current >= 0:
                size = len(line.rstrip("\r\n"))
                current += size
                total += size
        close()
    return total, lengths


def _read_sets(args) -> List[tuple]:
    """The read sets binning will align, one per sample, as the aligner groups them."""
    from ._common import collect_read_pairs, collect_reads

    try:
        if args.single_end or args.interleaved:
            return collect_reads(list(args.reads))
        return collect_read_pairs(list(args.reads))
    except ValueError:
        # Reported with its own message when the alignment starts.
        return [(os.path.basename(r), r) for r in args.reads]


def check_memory(args, supplied_bams: Sequence[str]) -> Optional[_limits.MemoryPreflight]:
    """Estimate the binning step's peak memory and compare it with the budget, before it starts.

    Prints the estimate, warns when the conservative figure does not fit, and stops the run when
    the firm figure does not, unless ``--skip-memory-check``. A dry run only reports. Returns the
    preflight, or None when the inputs could not be read (their own checks report that).
    """
    from ._common import SORT_THREADS, sort_memory_per_thread

    binners = [b for b in BINNERS if getattr(args, b, False)]
    separator = getattr(args, "binsplit", "") or ""
    try:
        assembly_bp, lengths = _scan_assembly(args.assembly, args.min_len, separator)
    except (OSError, ValueError, UnicodeDecodeError):
        return None
    per_sample = max((len(v) for v in lengths.values()), default=0)

    aligner: Optional[str] = None
    largest_reads, record_bytes = 0, 0.0
    if supplied_bams:
        samples = len(supplied_bams)
    elif args.depth:
        try:
            samples = check_depth_table_samples(args.depth)
        except (OSError, ValueError):
            samples = 1
    else:
        sets = _read_sets(args)
        samples = len(sets)
        aligner = args.aligner
        for entry in sets:
            counted = [_limits.estimate_fastq_reads(path) for path in entry[1:]]
            reads = sum(count for count, _size in counted)
            if reads > largest_reads:
                largest_reads = reads
                sizes = [size for count, size in counted if count]
                record_bytes = sum(sizes) / len(sizes) if sizes else 0.0
    sort_threads = min(args.threads, SORT_THREADS)
    per_thread_mb = int(sort_memory_per_thread(args.memory, sort_threads).rstrip("M"))
    memory = estimate_binning_memory(
        binners=binners,
        samples=samples,
        semibin2_contigs=per_sample,
        assembly_bp=assembly_bp,
        largest_sample_reads=largest_reads,
        read_record_bytes=record_bytes,
        aligner=aligner,
        sort_buffer_bytes=per_thread_mb * 1024 * 1024 * sort_threads,
    )
    budget = int(args.memory * _GIB)
    report = _limits.memory_preflight(
        "binning",
        memory.firm_bytes,
        memory.conservative_bytes,
        budget,
        machine_bytes=_limits.machine_memory_bytes(),
        available_bytes=_limits.available_memory_bytes(),
        breakdown=memory.breakdown(),
        override=bool(getattr(args, "skip_memory_check", False)) or dry_run(),
        override_flag=(
            "--dry-run"
            if dry_run() and not getattr(args, "skip_memory_check", False)
            else "--skip-memory-check"
        ),
    )
    dense = memory.firm.get("SemiBin2 depth matrices", 0)
    advice = ""
    if dense and dense >= memory.firm_bytes and (report.warn or not report.ok):
        advice = _semibin2_advice(lengths, samples, budget)
    if not report.ok:
        error(report.message + advice)
    (warning if report.warn else comm)(report.message + advice)
    return report


def check_depth_table_samples(path: str) -> int:
    """The number of per-sample mean columns in the depth table *path*."""
    with open(path) as fh:
        return len(depth_means(fh.readline().rstrip("\n").split("\t")))


def _semibin2_advice(lengths: Dict[str, list], samples: int, budget: int) -> str:
    """What would bring SemiBin2's dense matrices within *budget*, as text for the message."""
    per_sample = max((len(v) for v in lengths.values()), default=0)
    fits = None
    for floor in SUGGESTED_MIN_LENGTHS:
        kept = max((sum(1 for n in v if n >= floor) for v in lengths.values()), default=0)
        if semibin2_dense_bytes(kept, samples) <= budget:
            fits = (floor, kept)
            break
    text = (
        "\nSemiBin2 bins %d contig(s) over %d sample(s). Below %d samples it builds a dense "
        "contigs x contigs depth matrix per sample, so its memory grows with the square of the "
        "contig count and not with read depth." % (per_sample, samples, SEMIBIN2_COMBINED_SAMPLES)
    )
    if fits:
        text += " -l %d leaves %d contig(s), which fits." % fits
    text += " Binning without --semibin2 (for example --metabat2 alone) avoids it."
    return text


def copy_assembly(assembly: str, destination: str) -> Tuple[int, int]:
    """Copy *assembly* to *destination*, leaving out records nothing can bin.

    Returns ``(empty, uninformative)``.

    **Empty records** have a header and no sequence. bwa indexes them as ``@SQ`` lines with
    ``LN:0``, and samtools then rejects the alignment at the sort ("Header includes @SQ line ...
    with invalid or no LN: tag"), hours into the run, without naming the record.

    **Uninformative records** contain no A, C, G, T or U (in practice long runs of N). They have no
    k-mer signal and no read aligns to them. metaBAT2, MaxBin2 and CONCOCT accept them; VAMB refuses
    to start.

    CAMI2's gastrointestinal gold-standard assembly has two empty records, both headed
    ``_from__to_-42_total_0``, and 20 all-N records totalling 28.9 Mbp (the largest 6.6 Mbp), which
    are masked reference genomes.
    """
    empty = uninformative = 0
    with open(destination, "w") as out:
        for header, seq in iter_fasta(assembly, desc="binning: copying the assembly"):
            if not seq:
                empty += 1
                continue
            if not is_binnable(seq):
                uninformative += 1
                continue
            out.write(">%s\n%s\n" % (header, seq))
    return empty, uninformative


#: Each binner's own working files under ``work_files/`` (glob patterns). Cleared with its bins
#: before it runs, except on a ``--resume`` of the same stage with the same options, where they let
#: an interrupted binner continue (COMEBin skips the stages whose files exist; CONCOCT reuses its
#: fragment coverage table).
BINNER_WORK: Dict[str, Tuple[str, ...]] = {
    "metabat2": (),
    "maxbin2": ("maxbin2_out", "mb2_abund_list.txt", "mb2_*.txt"),
    "concoct": ("concoct_out", "concoct_depth.txt", "assembly_10K.bed", "assembly_10K.fa"),
    "semibin2": ("semibin2_out",),
    "vamb": ("vamb_out",),
    "comebin": ("comebin_out", "assembly_comebin.fa"),
}


def binner_outputs(output: str, binner: str) -> List[str]:
    """What *binner* delivers under the module's ``-o``: its bins, their split and score files."""
    bins = os.path.join(output, "%s_bins" % binner)
    paths = [
        bins,
        bins + "_split",
        os.path.join(output, "%s_split_bins" % binner),
        bins + ".checkm",
        bins + STATS_SUFFIX,
    ]
    if binner == "metabat2":
        paths.append(os.path.join(output, "metabat2_extra"))
    return paths


def clear_binner(output: str, work: str, binner: str, keep_work: bool = False) -> List[str]:
    """Remove *binner*'s previous bins (and, unless *keep_work*, its work files) before it runs.

    Returns what was removed. Every binner wrote into a directory that could still hold an earlier
    run's bins, and the renumbering then numbered old and new together into one set, so a re-run
    with ``--force`` (which the study driver uses for every redo) delivered a mixture. Only VAMB
    cleared its own tree. Does nothing under ``--dry-run``.
    """
    if dry_run():
        return []
    removed = []
    targets = binner_outputs(output, binner)
    if not keep_work:
        for pattern in BINNER_WORK.get(binner, ()):
            targets += sorted(glob.glob(os.path.join(work, pattern)))
    for path in targets:
        if os.path.isdir(path) and not os.path.islink(path):
            shutil.rmtree(path, ignore_errors=True)
        elif os.path.lexists(path):
            os.remove(path)
        else:
            continue
        removed.append(path)
    if removed:
        comm(
            "cleared %d earlier %s output(s) before running it: %s"
            % (len(removed), binner, ", ".join(os.path.basename(p) for p in removed))
        )
    return removed


def _device_kind(device: Optional[str]) -> Optional[str]:
    """``cuda`` for any ``cuda:N``: the card a step was given does not change what it computes."""
    if device and device.startswith("cuda"):
        return "cuda"
    return device


def stage_parameters(args) -> Dict[str, Dict[str, object]]:
    """The options each checkpointed stage's output depends on, for ``Checkpoint.todo``.

    The coverage options are part of every stage, since a binner reads what the alignment and the
    depth table produced. Threads, memory and the GPU card are left out: they change how fast a
    stage runs, not what it writes.
    """
    coverage = stage_options(
        args,
        "assembly",
        "reads",
        "bams",
        "depth",
        "aligner",
        "min_identity",
        "long_read_type",
        "single_end",
        "interleaved",
    )
    learned = stage_options(args, "min_len", "binsplit", device=_device_kind(args.device))
    return {
        "align_reads": coverage,
        "depth_table": coverage,
        "metabat2": dict(coverage, **stage_options(args, "min_len")),
        "maxbin2": dict(
            coverage, **stage_options(args, "min_len", "universal", "maxbin2_max_iteration")
        ),
        "concoct": dict(coverage, **stage_options(args, "min_len")),
        "semibin2": dict(coverage, **learned),
        "vamb": dict(coverage, **learned),
        "comebin": dict(coverage, **learned, **stage_options(args, "comebin_seed")),
    }


def _count_bins(path: str) -> int:
    return (
        len([f for f in os.listdir(path) if f.endswith(BIN_EXTENSION)])
        if os.path.isdir(path)
        else 0
    )


def _learned_binner_selected(args, preset, named) -> bool:
    """Whether this run will train a model, and so whether ``--device`` matters to it.

    Named binners win over the preset, which is why both are consulted.
    """
    selected = set(named) if named else set(PRESETS.get(preset, ()) if preset else ())
    return bool(selected & set(LEARNED_BINNERS))


def _apply_preset(args) -> None:
    """Turn ``--preset`` into binner flags, or exit with an error if no binner is selected.

    If binners are named explicitly, the preset is ignored.
    """
    named = [b for b in BINNERS if getattr(args, b)]
    given = getattr(args, "preset", None)
    preset = resolve_preset(given)
    if given and given != preset:
        args.preset = preset
    if getattr(args, "device", None) is None:
        use_gpu = preset in GPU_PRESETS and not named
        args.device = "cuda" if use_gpu else DEFAULT_LEARNED_DEVICE
        if args.device == DEFAULT_LEARNED_DEVICE and _learned_binner_selected(args, preset, named):
            # The CPU default is for reproducibility across hosts, and it is kept. What was
            # missing is saying so where it costs something: a user on a GPU host who waits two
            # days for COMEBin has no way to learn from the output that one flag would have
            # changed it. One box measured 0.892 CPU-hours per epoch against 5.69 hours for a
            # whole run on one GPU, about thirty times per epoch.
            gpus = _limits.machine_gpus()
            if gpus:
                comm(
                    "the learned binners will train on the CPU, which is the default for "
                    "reproducibility across hosts; %d GPU%s visible, and --device cuda trains "
                    "them on one (about 30x faster per epoch on the run that was measured)"
                    % (gpus, "" if gpus == 1 else "s")
                )
    if named and preset:
        comm(
            "--preset %s ignored because binners were named "
            "explicitly: %s" % (preset, ", ".join("--" + b for b in named))
        )
        return
    if preset:
        for binner in PRESETS[preset]:
            setattr(args, binner, True)
        comm("--preset %s selects %s" % (preset, " ".join("--" + b for b in PRESETS[preset])))
        if preset in GPU_PRESETS:
            comm("--preset %s trains the learned binners on --device %s" % (preset, args.device))
        return
    if not named:
        error(
            "You must select at least one binning method: --metabat2, --maxbin2, --concoct, "
            "--semibin2, --vamb, --comebin.\n"
            "Or pick a tier with --preset {%s} and let it choose - see `--help`."
            % ",".join(ADVERTISED_PRESETS)
        )


def _imply_single_end(args: argparse.Namespace) -> None:
    """Treat long reads as one file per sample, as if ``--single-end`` had been given.

    A long-read run is always one file per sample, but the read collection still looked for
    ``_1``/``_2`` pairs unless ``--single-end`` was passed, so ``--long-read-type ont reads.fastq``
    stopped with "No paired read files found".
    """
    if args.long_read_type and not (args.single_end or args.interleaved):
        args.single_end = True


def main(argv: List[str]) -> int:
    args = _parse_args(argv)
    _apply_preset(args)
    _imply_single_end(args)

    # --depth replaces the alignment stage, so reads are not needed. A binner that reads BAMs is an
    # error without --bams; reads given with a table are ignored.
    if args.depth:
        needs_bams = [b for b in BAM_BINNERS if getattr(args, b)]
        if needs_bams and not args.bams:
            error(
                "--depth cannot be used with %s: %s read alignments, not a "
                "depth table.\nPass the alignments with --bams <dir> alongside --depth (what "
                "`coverage --split-bams` writes, and what `cohort` does), run those binners "
                "with the reads, or select only --metabat2/--maxbin2 here."
                % (
                    ", ".join("--" + b for b in needs_bams),
                    "they" if len(needs_bams) > 1 else "it",
                )
            )
        if args.reads:
            comm(
                "--depth was given, so the %d read file(s) on the command line are not used "
                "and nothing is aligned" % len(args.reads)
            )
            args.reads = []
    elif args.bams:
        if args.reads:
            comm(
                "--bams was given, so the %d read file(s) on the command line are not used "
                "and nothing is aligned" % len(args.reads)
            )
            args.reads = []
    elif not args.reads:
        error(
            "No read files given. Coverage is measured from the reads; pass them as "
            "positional arguments, or bin from an existing depth table with --depth <table>, "
            "or from existing alignments with --bams <dir>."
        )
    if args.bams and args.depth:
        comm(
            "--bams and --depth together: metaBAT2 and MaxBin2 use the table, CONCOCT and the "
            "learned binners use the BAMs, and nothing is aligned or re-measured"
        )

    settings = load_settings(args.config)
    # Combine the flag and the config key into one attribute for the GPU steps below.
    args.strict_gpu = args.strict_gpu or _limits.gpu_strict(settings.limits)
    resolve_threads(args, settings)
    resolve_memory_gb(args, settings)
    absolutize_paths(args, extra=["depth", "bams"])
    check_disk_space("binning", settings, [args.assembly] + args.reads, args.output)
    validate_inputs(
        "binning",
        [(check_fasta, args.assembly, "assembly (-a)")]
        + [(check_fastq, r, "read file") for r in args.reads],
    )
    if args.depth:
        # Checked before the env is resolved and the run is recorded.
        try:
            check_depth_table(args.depth, args.assembly)
        except (OSError, ValueError) as exc:
            error(str(exc))
    supplied_bams: List[str] = []
    if args.bams:
        if not os.path.isdir(args.bams):
            error("--bams %s is not a directory" % args.bams)
        supplied_bams = [
            os.path.join(args.bams, f) for f in sorted(listdir(args.bams)) if f.endswith(".bam")
        ]
        if not supplied_bams:
            error("--bams %s holds no .bam files" % args.bams)
        comm("%d BAM(s) supplied with --bams; nothing will be aligned" % len(supplied_bams))
    # Before any env is resolved or anything is written: a step that cannot fit is refused here
    # instead of being killed hours in, after the alignment.
    check_memory(args, supplied_bams)
    env = env_for("binning", settings)
    # Resolved now, not when the binner runs after alignment, so a missing env fails early.
    learned_envs = {
        flag: optional_env_for(flag, settings, "--%s" % flag)
        for flag in ("semibin2", "vamb", "comebin")
        if getattr(args, flag)
    }
    # The scorer for --run-checkm: CheckM1 is in the bin_refinement env, CheckM2 in its own.
    checkm1_env = checkm2_env = None
    if args.run_checkm:
        scorer_notes(args)
        checkm2_env = scorer_preflight(args, settings)
        if not args.checkm2:
            checkm1_env = env_for("bin_refinement", settings)
    inputs = [args.assembly] + list(args.reads) + ([args.depth] if args.depth else [])
    rec = start_run("binning", args, env, settings, inputs=inputs)

    ckpt = make_checkpoint(args.output)
    params = stage_parameters(args)
    try:
        announcement(
            "BINNING FROM AN EXISTING DEPTH TABLE"
            if args.depth
            else "ALIGNING READS TO MAKE COVERAGE FILES"
        )
        ensure_dir(args.output)
        work = os.path.join(args.output, "work_files")
        ensure_dir(work)
        assembly_copy = os.path.join(work, "assembly.fa")
        comm("making copy of assembly file %s" % args.assembly)
        if not dry_run():
            empty, uninformative = copy_assembly(args.assembly, assembly_copy)
            if empty:
                comm(
                    "left out %d zero-length record(s) from the assembly; bwa would index them "
                    "as '@SQ ... LN:0', which samtools cannot read" % empty
                )
            if uninformative:
                comm(
                    "left out %d record(s) with no A, C, G, T or U in them; they have no k-mer "
                    "signal and no reads align to them" % uninformative
                )

        try:
            if args.bams:
                # Check the BAMs against the assembly first; see check_bam_references.
                if not dry_run():
                    try:
                        check_bam_references(supplied_bams, assembly_copy, env)
                    except (OSError, ValueError) as exc:
                        error(str(exc))
                staged = stage_supplied_bams(args.bams, work)
                comm(
                    "linked %d supplied BAM(s) into %s; they are read in place and never "
                    "deleted" % (len(staged), work)
                )
                ckpt.done("align_reads")
            if args.depth:
                comm("using the depth table given with --depth; no reads are aligned")
            elif args.bams:
                pass  # the alignments are the supplied ones; the depth table is built from them
            elif ckpt.todo("align_reads", params=params["align_reads"]):
                _align_reads(args, env, work, assembly_copy)
                ckpt.done("align_reads")
            else:
                comm("skipping read alignment (already done; --resume)")
            # Built outside the metaBAT2 and MaxBin2 checkpoints, so a --resume adding MaxBin2
            # after metaBAT2 reuses it.
            depth = args.depth or os.path.join(work, DEPTH_TABLE)
            if (
                not args.depth
                and (args.metabat2 or args.maxbin2)
                and ckpt.todo("depth_table", params=params["depth_table"])
            ):
                # Also used with --bams: the table is measured from the supplied alignments.
                depth = _depth_table(args, env, work)
                ckpt.done("depth_table")

            def starts(binner: str) -> bool:
                """Whether *binner* runs now; if so, its earlier output is cleared first."""
                if not (getattr(args, binner) and ckpt.todo(binner, params=params[binner])):
                    return False
                keep_work = ckpt.resume and not ckpt.changed_parameters(binner)
                clear_binner(args.output, work, binner, keep_work=keep_work)
                return True

            if starts("metabat2"):
                _run_metabat2(args, env, work, assembly_copy, depth)
                ckpt.done("metabat2")
            if starts("maxbin2"):
                _run_maxbin2(args, env, work, assembly_copy, depth)
                ckpt.done("maxbin2")
            if starts("concoct"):
                _run_concoct(args, env, work, assembly_copy)
                ckpt.done("concoct")
            if starts("semibin2"):
                _run_semibin2(args, learned_envs["semibin2"], work, assembly_copy)
                ckpt.done("semibin2")
            if starts("vamb"):
                _run_vamb(args, learned_envs["vamb"], work, assembly_copy)
                ckpt.done("vamb")
            if starts("comebin"):
                training = _run_comebin(args, learned_envs["comebin"], work, assembly_copy)
                if training is not None:
                    rec.extra[COMEBIN_RECORD_KEY] = training
                ckpt.done("comebin")
            elif args.comebin and not dry_run():
                # Skipped on --resume: carry the earlier run's summary into this run's record.
                earlier = read_comebin_training(args.output)
                if earlier is not None:
                    rec.extra[COMEBIN_RECORD_KEY] = earlier
                    comm(describe_comebin_training(earlier))
            if args.binsplit:
                _post_split(args, [b for b in BINNERS if getattr(args, b, False)])
            if args.bams:
                comm("the BAMs given with --bams are not deleted")
            elif not args.keep_bams and not dry_run():
                _discard_alignments(work, ckpt)
            elif args.keep_bams and not dry_run():
                # Index kept BAMs (already sorted), since tools that read them need the index.
                for bam in _bam_paths(work):
                    if not os.path.isfile(bam + ".bai"):
                        run(
                            fill_command(SAMTOOLS_INDEX, threads=args.threads, bam=bam),
                            env=env,
                            tool="samtools index",
                        )
            # After the branch above, so --keep-bams still decides what happens to the
            # alignments; this takes the rest of work_files. Nothing after binning reads it, and
            # --run-checkm below scores the bin sets, which are outside work_files.
            if args.cleanup:
                _cleanup_work_files(args, work)
        except ValueError as e:  # read-collection / validation errors
            error(str(e))

        if args.run_checkm:
            # Bins scored by earlier runs with the same scorer, version and database are reused
            # from the shared score cache, unless --no-score-cache.
            shared_scores = open_score_cache(
                args,
                settings,
                scorer_name(args.checkm2, args.full_tree),
                env=(checkm2_env or checkm1_env) if args.checkm2 else checkm1_env,
            )
            # One scorer call per bin set, taking time in proportion to its bins, so progress is
            # counted in bins. A single set has no ETA to give and shows nothing.
            scored = {d: _count_bins(os.path.join(args.output, d)) for d in BIN_DIRS}
            scored = {d: n for d, n in scored.items() if n}
            scorer_kwargs = {
                "threads": args.threads,
                "mem_gb": args.memory,
                "env": checkm1_env,
                "reduced_tree": not args.full_tree,
                "checkm2": args.checkm2,
                "checkm2_env": checkm2_env,
            }
            with item_progress(
                "binning: %s on bin sets" % ("CheckM2" if args.checkm2 else "CheckM"),
                sum(scored.values()) if len(scored) > 1 else 1,
                unit=" bin",
            ) as scoring:
                for binner_dir, n_bins in scored.items():
                    path = os.path.join(args.output, binner_dir)
                    if shared_scores is None:
                        _checkm.run_checkm(path, **scorer_kwargs)
                    else:
                        # Every bin is scored (no size filter), as without the shared cache.
                        _checkm.run_checkm_cached(
                            path,
                            cache=_checkm.BinScoreCache(shared=shared_scores),
                            prefilter=False,
                            say=comm,
                            **scorer_kwargs,
                        )
                    scoring.done(n_bins)

        announcement("BINNING PIPELINE SUCCESSFULLY FINISHED!!!")
    finally:
        finish_run(rec, args.output)
    return 0


if __name__ == "__main__":
    import sys

    sys.exit(main(sys.argv[1:]))
