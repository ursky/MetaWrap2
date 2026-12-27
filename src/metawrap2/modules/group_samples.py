"""MetaWrap2 group_samples module: which samples of a cohort get co-assembled together.

A co-assembly of every sample recovers the most genomes and needs the most memory; assembling
each sample alone is cheap and loses every organism too shallow in its own sample. This module
chooses the middle: a partition of the cohort whose largest group fits a memory ceiling.

The choice maximises the **union of assemblable k-mers** - distinct k-mers that *some* group pools
to ``T_POOL`` or deeper, counted once cohort-wide - from abundance-tracking FracMinHash sketches of
the reads. No reference database and no assembly is needed; the whole step is one sketching pass
plus a few minutes of search. The measured results below sketched QC'd reads, which is what to
give it where there is a choice.

Measured basis for the defaults, on 50 gut metagenomes (MEGAHIT, metaBAT2, CheckM2 + GUNC, one
dereplication pass per arm at 95% ANI). Dereplicated clean high-quality MAGs against the measured
peak resident memory of the largest group's assembly:

    arm                              groups   peak RSS   clean HQ MAGs
    anneal (this module's default)        5    19.3 GB         89
    MAGNETO's best arm (k=2)              2    28.1 GB         82
    Ward on our sketches (k=2)            2    29.8 GB         82
    MAGNETO at the same k (k=5)           5    17.5 GB         73
    Ward on our sketches (k=10)          10     8.5 GB         67
    random partition (k=5, 3 seeds)       5   8.8-9.6 GB     50, 52, 50
    per-sample assembly                  50     1.8 GB         22

More genomes than the best published arm for 69% of its memory, and +22% at the same group count.
The objective itself correlates r = +0.972 with those dereplicated MAG counts over the six measured
arms, which is why a cheap k-mer quantity is allowed to stand in for an assembly.

**Do not add a summed-rescue objective.** Maximising rescued content summed over groups was tried
and is a dead end twice over: it is monotone in group size, so at k=2 it produced one group holding
1,124 M distinct k-mers against the full co-assembly's 1,148 M - 98% of the memory the feature
exists to avoid - and where its groups did stay small, at k=10, it recovered 42 dereplicated clean
high-quality MAGs against a random partition's 37 and Ward-on-sketches' 67 at the same k. The
union of *rescued* content fixed nothing either: its summed-to-union ratio was 1.00-1.09 on every
arm. See ``metawrap2.grouping`` for both records.

The commands this module runs are in the COMMANDS block below and its tunable numbers in the
CONSTANTS block. The algorithm is in ``metawrap2.grouping``, as pure functions.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .. import grouping as _grouping
from ..cliformat import make_parser
from ..config import MODULE_ENVS, load_settings
from ..constants import TSV_SUFFIX
from ._common import (
    absolutize_paths,
    announcement,
    check_disk_space,
    check_fastq,
    collect_read_pairs,
    collect_reads,
    comm,
    dry_run,
    ensure_dir,
    env_for,
    error,
    fill_command,
    finish_run,
    make_checkpoint,
    memory_arg,
    resolve_memory_gb,
    resolve_threads,
    run,
    start_run,
    threads_arg,
    validate_inputs,
    warning,
)

CONDA_ENV = MODULE_ENVS["group_samples"]

# ─── COMMANDS (edit flags here) ──────────────────────────────────────────────────────────
#: Sketch every sample's reads once. ``manysketch`` and ``pairwise`` come from the branchwater
#: plugin (Irber et al., JOSS 2024, plus sourmash_plugin_branchwater); core sourmash's own sketcher
#: is single-threaded, which is why the plugin is a hard requirement of this module's env.
#: ``abund`` is what makes the sketch usable here: without per-hash abundances there is no pooled
#: coverage to threshold, and the objective cannot be expressed at all. Both mates of a sample go
#: into one signature.
MANYSKETCH = (
    "sourmash scripts manysketch {manifest} -p dna,k={ksize},scaled={scaled},abund "
    "-o {sketches} -c {cores}"
)
#: Every pair of samples, for the seed partition and for `--grouper linkage`. ``-t 0`` keeps pairs
#: that share almost nothing: a missing row would otherwise be indistinguishable from a pair the
#: tool never compared.
PAIRWISE = (
    "sourmash scripts pairwise {sketches} -k {ksize} --scaled {scaled} -t 0 "
    "-c {cores} -o {output}"
)
# ─── CONSTANTS ───────────────────────────────────────────────────────────────────────────
#: Depth below which a sample cannot assemble an organism on its own, in k-mer abundance. Chosen
#: from a prior, not from the objective: a sweep of 108 configurations showed the objective's
#: advantage over a random partition cannot select its own thresholds (the ratios peak where the
#: absolute rescue is a few thousand hashes and the denominator collapses). It is read for the
#: per-group ``rescued_kmers`` column and nothing else; the objective counts what a group pools to
#: T_POOL, whoever could already assemble it.
T_LOW = 5.0
#: Depth at which a pool can assemble an organism. Bin Chicken's own
#: ``--min-sequence-coverage`` floor (Aroney et al., Nat Methods 2025), and inside the range
#: MetaHipMer measured for the co-assembly crossover.
T_POOL = 10.0
#: k-mer size. 21 is the usual choice for cross-sample metagenome comparison; 31 is sourmash's
#: species-level default and is available with --ksize, which also needs a re-sketch.
KSIZE = 21
#: FracMinHash scaling: about one hash kept per SCALED distinct k-mers. At 1 Gbp per sample that
#: leaves ~10^6 hashes each, far above the floor where these distances get noisy.
SCALED = 1000
#: Hashes seen fewer times than this are dropped per sample before the matrix is built. Error
#: k-mers dominate the abundance-1 bin on real reads (median abundance 1, 99th percentile 10 on
#: the gut cohort), and the objective must not count sequencing error as rescuable organisms.
MIN_ABUND = 2
#: Peak assembler memory tracks distinct k-mers, so a memory ceiling converts to a k-mer ceiling.
#: Two measured points on the gut cohort: a 26-sample group holding 693.9 M distinct k-mers peaked
#: at 17.53 GB, and an 11-39 sample arm at 970 M peaked at 29.8 GB - 39.6 and 32.6 M k-mers per GB.
#: The lower of the two is used, so a derived ceiling errs towards fitting.
KMERS_PER_GB = 32_600_000
#: How many move-or-swap proposals the annealer makes. 20,000 is what the measured gut results used
#: and runs in about a minute on 50 samples.
ANNEAL_ITERATIONS = 20000
#: Seed for the annealer's proposals, so a re-run of the same cohort returns the same partition.
RANDOM_SEED = 0
#: How the partition is chosen. `anneal` runs annealing *and* hill climbing and keeps the better of
#: the two (see grouping.search_best for why both); `linkage` is Ward on the sketch distance cut at
#: k; `budget` divides top-down until every group fits the ceiling; `none` consumes a partition the
#: user supplies.
GROUPERS = ("anneal", "linkage", "budget", "none")
DEFAULT_GROUPER = "anneal"
#: Where the sketches, the manifest and the pairwise table are kept, for reuse and inspection.
WORK_DIR = "work_files"
SKETCH_FILE = "sketches.zip"
MANIFEST_FILE = "manysketch.csv"
PAIRWISE_FILE = "pairwise.csv"
#: The three outputs. groups.tsv is the one every other step reads.
GROUPS_TABLE = "groups" + TSV_SUFFIX
STATS_TABLE = "grouping_stats" + TSV_SUFFIX
RECORD_FILE = "grouping.json"
# ───────────────────────────────────────────────────────────────────────────────────────────


def _parse_args(argv: List[str]) -> argparse.Namespace:
    p = make_parser(
        prog="metawrap2 group_samples",
        usage="metawrap2 group_samples [options] -o output_dir reads...",
        description="Choose which samples of a cohort are co-assembled together, from read "
        "sketches, under a memory ceiling.",
    )
    p.add_argument("-o", "--output", required=True, help="output directory")
    threads_arg(p)
    memory_arg(p)
    p.add_argument(
        "--grouper",
        choices=GROUPERS,
        default=DEFAULT_GROUPER,
        help="how the partition is chosen (default %s): anneal maximises the union of "
        "assemblable k-mers with annealing and hill climbing and keeps the better; linkage is "
        "Ward on the sketch distance, deterministic and seconds rather than minutes; budget "
        "divides the cohort top-down until every group fits --max-group-kmers; none reads the "
        "partition from --groups-from" % DEFAULT_GROUPER,
    )
    p.add_argument(
        "--max-group-kmers",
        type=float,
        default=None,
        metavar="N",
        help="memory ceiling, as the distinct k-mers the largest group's assembly may hold "
        "(e.g. 700e6). This is the primary control: peak assembler memory tracks distinct "
        "k-mers, not sample count. Default: derived from -m at %.1f M k-mers per GB, measured"
        % (KMERS_PER_GB / 1_000_000),
    )
    p.add_argument(
        "-k",
        "--groups",
        type=int,
        default=None,
        metavar="K",
        help="how many groups to make. A convenience over --max-group-kmers: it also caps each "
        "group at ceil(n/k) samples, so the result is comparable with a balanced partition at the "
        "same k. Without it the group count follows from the memory ceiling",
    )
    p.add_argument(
        "--groups-from",
        metavar="TSV",
        help="a sample<TAB>group table to use as the partition (with --grouper none) or as the "
        "seed to improve (with --grouper anneal)",
    )
    p.add_argument(
        "--ksize",
        type=int,
        default=KSIZE,
        help="k-mer size to sketch and compare at (default %d)" % KSIZE,
    )
    p.add_argument(
        "--t-low",
        type=float,
        default=T_LOW,
        metavar="DEPTH",
        help="depth below which a sample cannot assemble an organism alone (default %g). Read for "
        "the per-group rescued_kmers column; the objective counts what a group pools to --t-pool"
        % T_LOW,
    )
    p.add_argument(
        "--t-pool",
        type=float,
        default=T_POOL,
        metavar="DEPTH",
        help="depth at which a group's pooled reads can assemble an organism (default %g)" % T_POOL,
    )
    p.add_argument(
        "--seed",
        type=int,
        default=RANDOM_SEED,
        help="seed for the annealer's proposals (default %d); the same cohort and seed give the "
        "same partition" % RANDOM_SEED,
    )
    p.add_argument("--single-end", action="store_true", help="reads are single-end (*.fastq)")
    p.add_argument("--interleaved", action="store_true", help="reads are interleaved paired-end")
    p.add_argument("--config", help="path to metawrap2.toml")
    p.add_argument(
        "reads",
        nargs="*",
        help="every sample's read files (paired *_1.fastq/*_2.fastq, or single/interleaved)",
    )
    return p.parse_args(argv)


# --- the parts that are pure, and therefore testable without sourmash ---------------------


def _kmers(count: float) -> str:
    """A k-mer count for a message: millions on a cohort, the plain number on a small test."""
    if count >= 1e6:
        return "%.0f M" % (count / 1e6)
    return "%d" % round(count)


def read_sets(
    reads: Sequence[str], *, single_end: bool = False, interleaved: bool = False
) -> List[Tuple[str, str, str]]:
    """``(sample, r1, r2)`` for every sample, with an empty r2 for unpaired input.

    A name used twice is an error. Sample names come from file names, so two cohorts of libraries
    sharing accession basenames (``runA/S1_1.fastq`` and ``runB/S1_1.fastq``) both become ``S1``,
    and one group's membership then stands for two read sets in ``groups.tsv``. ``commands.run``
    refuses a repeated sample name in a sheet for the same reason.
    """
    if single_end or interleaved:
        sets = [(name, path, "") for name, path in collect_reads(list(reads))]
    else:
        sets = [(name, r1, r2) for name, r1, r2 in collect_read_pairs(list(reads))]
    seen: Dict[str, str] = {}
    for name, r1, _r2 in sets:
        if name in seen:
            raise ValueError(
                "two read sets are both called %r (%s and %s). Sample names come from the file "
                "names and have to be distinct, because each one is grouped and assembled once; "
                "rename or symlink one of them." % (name, seen[name], r1)
            )
        seen[name] = r1
    return sets


def write_sketch_manifest(sets: Sequence[Tuple[str, str, str]], path: str) -> None:
    """Write manysketch's ``name,read1,read2`` fromfile.

    One row per sample, both mates on it, so manysketch merges the pair into one signature. A
    sample whose mate is missing would otherwise be sketched as if it were paired and silently
    lose half its k-mers, so ``read_sets`` resolves the pairing first.

    Written with ``csv.writer``: a read file under a directory with a comma in its name
    (``/data/run,2/S1_1.fastq``) made four extra fields when the rows were interpolated by hand,
    and manysketch either failed to parse it or sketched ``/data/run`` as the read path.
    """
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(["name", "read1", "read2"])
        writer.writerows(sets)


def kmer_ceiling(
    max_group_kmers: Optional[float], memory_gb: Optional[int]
) -> Tuple[Optional[float], str]:
    """The k-mer ceiling to enforce, and where it came from.

    An explicit ``--max-group-kmers`` wins. Otherwise the memory grant is converted at the
    measured KMERS_PER_GB, because a user knows how much memory they have and not how many
    distinct k-mers their cohort holds.
    """
    if max_group_kmers is not None:
        if max_group_kmers <= 0:
            raise ValueError("--max-group-kmers must be positive (got %g)" % max_group_kmers)
        return float(max_group_kmers), "--max-group-kmers"
    if memory_gb:
        return float(memory_gb) * KMERS_PER_GB, "-m %d GB" % memory_gb
    return None, "unbounded"


def seed_partition(
    matrix: _grouping.SketchMatrix,
    th: _grouping.Thresholds,
    *,
    distance: Optional[np.ndarray],
    k: Optional[int],
    budget_hashes: Optional[float],
    given: Optional[List[List[int]]] = None,
) -> List[List[int]]:
    """The partition the search starts from.

    A supplied partition wins; then a Ward cut at *k* when the caller fixed k; then a top-down
    division under the memory ceiling, which is what lets the group count follow from the budget.
    The search preserves the group count, so this is where k is decided. Which seed is used
    matters less than it looks: on the gut cohort, annealing from MAGNETO's partition, from a
    greedy construction and from a random split all landed within 0.5% of each other (389.5 M to
    391.5 M union), all above MAGNETO's 381.1 M.
    """
    if given:
        return _grouping.canonical(given)
    if k is not None:
        if distance is None:
            raise ValueError("a Ward seed needs the pairwise distance matrix")
        return _grouping.ward_partition(distance, k)
    if budget_hashes is None:
        # No ceiling and no k: one group is the quality ceiling, and the objective's own answer.
        return [list(range(matrix.n_samples))]
    return _grouping.divide(matrix.counts, th, budget_hashes, distance=distance)


def choose_groups(
    matrix: _grouping.SketchMatrix,
    th: _grouping.Thresholds,
    *,
    grouper: str,
    distance: Optional[np.ndarray],
    k: Optional[int],
    budget_kmers: Optional[float],
    given: Optional[List[List[int]]] = None,
    iterations: int = ANNEAL_ITERATIONS,
    rng_seed: int = RANDOM_SEED,
) -> _grouping.Partition:
    """Run one grouper and score what it produced.

    The ceiling arrives in k-mers, which is what a user can reason about, and is converted to
    hashes here because that is what the matrix counts.
    """
    budget_hashes = None if budget_kmers is None else budget_kmers / matrix.scaled
    max_group_samples = math.ceil(matrix.n_samples / k) if k is not None and k > 0 else None

    if grouper == "none":
        if not given:
            raise ValueError(
                "--grouper none needs a partition: pass --groups-from <sample\\tgroup table>, or "
                "a `group = ` key for every sample in a `run`/`cohort` sheet."
            )
        groups = _grouping.canonical(given)
    elif grouper == "linkage":
        if distance is None:
            raise ValueError("--grouper linkage needs the pairwise distance matrix")
        if k is None:
            raise ValueError(
                "--grouper linkage needs -k/--groups: a linkage cut is defined by its group "
                "count, and it has no way to answer a memory ceiling. Use --grouper budget or "
                "anneal for a ceiling."
            )
        groups = _grouping.ward_partition(distance, k)
    elif grouper == "budget":
        if budget_hashes is None:
            raise ValueError(
                "--grouper budget needs a ceiling: pass --max-group-kmers, or -m so one can be "
                "derived from the memory grant."
            )
        groups = _grouping.divide(matrix.counts, th, budget_hashes, distance=distance)
    else:
        seed = seed_partition(
            matrix,
            th,
            distance=distance,
            k=k,
            budget_hashes=budget_hashes,
            given=given,
        )
        return _grouping.search_best(
            matrix.counts,
            seed,
            th,
            budget_hashes=budget_hashes,
            max_group_samples=max_group_samples,
            iterations=iterations,
            rng_seed=rng_seed,
        )

    scored = _grouping.evaluate(matrix.counts, groups, th)
    scored.search = grouper
    return scored


def record(
    args: argparse.Namespace,
    matrix: _grouping.SketchMatrix,
    partition: _grouping.Partition,
    *,
    budget_kmers: Optional[float],
    budget_source: str,
    iterations: int = ANNEAL_ITERATIONS,
) -> Dict[str, object]:
    """The provenance record: the objective, the grouper, every parameter and the chosen k.

    ``anneal_iterations`` is the count the run passed to :func:`choose_groups`, and is left out
    for the groupers that do not anneal. ``benchmark.scoring`` reads this file as a grouping arm's
    provenance, so a parameter that was not used must not appear in it.
    """
    parameters: Dict[str, object] = {
        "ksize": args.ksize,
        "scaled": matrix.scaled,
        "min_abund": MIN_ABUND,
        "t_low": args.t_low,
        "t_pool": args.t_pool,
        "requested_groups": args.groups,
        "max_group_kmers_ceiling": None if budget_kmers is None else int(budget_kmers),
        "ceiling_from": budget_source,
        "seed": args.seed,
    }
    if args.grouper == "anneal":
        parameters["anneal_iterations"] = iterations
    return {
        "grouper": args.grouper,
        "search": partition.search,
        "objective": "union_assemblable_kmers",
        "union_assemblable_kmers": int(partition.union * matrix.scaled),
        "redundancy": round(partition.redundancy, 4),
        "max_group_kmers": int(partition.peak_hashes * matrix.scaled),
        "groups": len(partition.groups),
        "group_sizes": [len(g) for g in _grouping.canonical(partition.groups)],
        "samples": matrix.n_samples,
        "parameters": parameters,
    }


def stage_parameters(
    args: argparse.Namespace,
    samples: Sequence[str],
    *,
    budget_kmers: Optional[float],
    given: Optional[Dict[str, str]] = None,
) -> Dict[str, object]:
    """What the chosen partition depends on, as the grouping stage's checkpoint parameters.

    A ``--resume`` reuses ``groups.tsv`` only when these match the ones its marker recorded.
    Without them the marker said only that the stage had finished once, so a re-run at another
    ``--grouper``, ``-k``, memory ceiling or threshold kept the earlier partition while
    ``grouping.json`` and the run's own record claimed the new settings, and every later step
    assembled the groups the first run chose.

    The ceiling is here as its k-mer figure rather than as ``-m``, because that is the number the
    search enforces and it is the same whichever of the two set it. Threads are left out, as
    resource grants are left out of every resume key. ``--groups-from`` is here as the table it
    holds rather than as its path, so an edited table counts as a change too.

    The keys mirror :func:`record`'s ``parameters``, which is the same question asked of a run that
    has finished; a setting added to one belongs in the other.
    """
    parameters: Dict[str, object] = {
        "grouper": args.grouper,
        "samples": list(samples),
        "ksize": args.ksize,
        "scaled": SCALED,
        "min_abund": MIN_ABUND,
        "t_low": args.t_low,
        "t_pool": args.t_pool,
        "requested_groups": args.groups,
        "max_group_kmers_ceiling": None if budget_kmers is None else int(budget_kmers),
        "seed": args.seed,
        "given": None if given is None else sorted(given.items()),
    }
    if args.grouper == "anneal":
        parameters["anneal_iterations"] = ANNEAL_ITERATIONS
    return parameters


# --- the orchestration --------------------------------------------------------------------


def _load_given(path: Optional[str], samples: Sequence[str]) -> Optional[Dict[str, str]]:
    """Read a ``sample<TAB>group`` table, checking it covers the cohort.

    The labels are returned as well as being turned into index groups by the caller, so the
    partition is written back out under the names the user gave it.
    """
    if not path:
        return None
    try:
        labels = _grouping.read_groups(path)
    except (OSError, ValueError) as exc:
        error(str(exc))
    missing = [sample for sample in samples if sample not in labels]
    if missing:
        error(
            "%s has no group for %d of the %d sample(s) given: %s.\nEvery sample must be in "
            "exactly one group, because every sample is assembled exactly once."
            % (path, len(missing), len(samples), ", ".join(missing[:5]))
        )
    return labels


def main(argv: List[str]) -> int:
    args = _parse_args(argv)
    if not args.reads:
        error("no read files given. Pass every sample's reads, e.g. `*_1.fastq *_2.fastq`.")
    if args.single_end and args.interleaved:
        error("--single-end and --interleaved are mutually exclusive.")
    if args.groups is not None and args.groups < 1:
        error("-k/--groups must be at least 1 (got %d)." % args.groups)

    settings = load_settings(args.config)
    resolve_threads(args, settings)
    resolve_memory_gb(args, settings)
    absolutize_paths(args, extra=["groups_from"])
    # Paired after the paths are absolute, because the pairs go into the sketch manifest that
    # sourmash reads, and a relative path there resolves against sourmash's working directory.
    try:
        sets = read_sets(args.reads, single_end=args.single_end, interleaved=args.interleaved)
    except ValueError as exc:
        error(str(exc))
    if args.groups is not None and args.groups > len(sets):
        error(
            "-k/--groups is %d but there are only %d sample(s). Choose a k of at most %d."
            % (args.groups, len(sets), len(sets))
        )
    samples = [name for name, _r1, _r2 in sets]
    # Read here and not in the grouping stage for two reasons: the stage's checkpoint is
    # fingerprinted with the table it was handed, and a table that does not cover the cohort is
    # worth refusing before an hour of sketching rather than after it.
    given_labels = _load_given(args.groups_from, samples)
    validate_inputs(
        "group_samples",
        [(check_fastq, path, "reads") for path in args.reads],
    )
    check_disk_space("group_samples", settings, list(args.reads), args.output)
    env = env_for("group_samples", settings)
    rec = start_run("group_samples", args, env, settings, inputs=list(args.reads))

    ckpt = make_checkpoint(args.output)
    try:
        try:
            budget_kmers, budget_source = kmer_ceiling(args.max_group_kmers, args.memory)
        except ValueError as exc:
            error(str(exc))
        if args.groups is not None and args.grouper in ("budget", "none"):
            warning(
                "--grouper %s takes its group count from %s, so -k %d is ignored."
                % (
                    args.grouper,
                    "the memory ceiling" if args.grouper == "budget" else "the partition given",
                    args.groups,
                )
            )
        announcement("GROUPING %d SAMPLE(S) FOR CO-ASSEMBLY" % len(sets))
        comm(
            "objective: the union of assemblable k-mers, at t_pool %g; t_low %g is reported per "
            "group and not optimised" % (args.t_pool, args.t_low)
        )
        if budget_kmers is None:
            comm("no memory ceiling: the grouper is free to pool every sample into one group")
        else:
            comm(
                "memory ceiling: %s distinct k-mers in the largest group (from %s)"
                % (_kmers(budget_kmers), budget_source)
            )
        ensure_dir(args.output)
        work = os.path.join(args.output, WORK_DIR)
        ensure_dir(work)

        manifest = os.path.join(work, MANIFEST_FILE)
        sketches = os.path.join(work, SKETCH_FILE)
        pairwise = os.path.join(work, PAIRWISE_FILE)

        if ckpt.todo("sketch"):
            announcement("SKETCHING EVERY SAMPLE'S READS, WITH ABUNDANCES")
            if not dry_run():
                write_sketch_manifest(sets, manifest)
            run(
                fill_command(
                    MANYSKETCH,
                    manifest=manifest,
                    ksize=args.ksize,
                    scaled=SCALED,
                    sketches=sketches,
                    cores=args.threads,
                ),
                env=env,
                tool="sourmash scripts manysketch",
                hint="Failed to sketch the reads. `metawrap2 install-env group_samples` builds "
                "the environment, which needs the branchwater plugin for manysketch.",
            )
            ckpt.done("sketch")
        else:
            comm("skipping the sketches (already built; --resume)")

        if ckpt.todo("pairwise"):
            announcement("COMPARING EVERY PAIR OF SAMPLES")
            run(
                fill_command(
                    PAIRWISE,
                    sketches=sketches,
                    ksize=args.ksize,
                    scaled=SCALED,
                    cores=args.threads,
                    output=pairwise,
                ),
                env=env,
                tool="sourmash scripts pairwise",
                hint="Failed to compare the sketches.",
            )
            ckpt.done("pairwise")
        else:
            comm("skipping the pairwise comparison (already done; --resume)")

        groups_table = os.path.join(args.output, GROUPS_TABLE)
        if dry_run():
            comm(
                "(dry run) would group %d sample(s) with --grouper %s and write %s"
                % (len(sets), args.grouper, groups_table)
            )
            announcement("SAMPLE GROUPING FINISHED SUCCESSFULLY!!!")
            return 0
        parameters = stage_parameters(args, samples, budget_kmers=budget_kmers, given=given_labels)
        if not ckpt.todo("group", params=parameters):
            comm("skipping the grouping (already done; --resume): %s" % groups_table)
            announcement("SAMPLE GROUPING FINISHED SUCCESSFULLY!!!")
            return 0
        if ckpt.changed_parameters("group"):
            comm(
                "the settings that decide the partition changed since %s was written, so the "
                "groups are chosen again" % groups_table
            )

        announcement("CHOOSING THE GROUPS")
        try:
            matrix = _grouping.load_sketches(
                sketches,
                ksize=args.ksize,
                min_abund=MIN_ABUND,
                # The search holds one dense hash x sample matrix, so the memory grant caps the
                # cohort it can take. The ceiling above is the assembler's; this one is ours.
                max_bytes=int(args.memory) * 1024**3 if args.memory else None,
            )
        except (OSError, _grouping.SketchError) as exc:
            error(
                "%s\nThe sketches in %s are the output of the sketching stage; see the log above. "
                "A --resume reuses them, so if --ksize changed since they were built, re-run with "
                "--force to sketch again." % (exc, sketches)
            )
        if sorted(matrix.samples) != sorted(samples):
            # Compared by name, not by count: a --resume given a different cohort of the same size
            # reuses the sketches, and the partition would then be written under the names of the
            # cohort that was sketched.
            error(
                "sketched %d sample(s) (%s) but %d read set(s) were given (%s), so a sample has "
                "no sketch and would be left out of every group. Check %s; --force sketches again."
                % (
                    matrix.n_samples,
                    ", ".join(sorted(matrix.samples)[:5]),
                    len(sets),
                    ", ".join(sorted(samples)[:5]),
                    manifest,
                )
            )
        if not matrix.n_hashes:
            error(
                "every hash was dropped by the abundance filter (min_abund %d), so there is no "
                "coverage to group on. These reads are either tiny or extremely shallow; "
                "assemble them per sample." % MIN_ABUND
            )
        comm(
            "%d sample(s), %d distinct hashes at k=%d, scaled %d; the search holds them as a "
            "%.1f GB matrix"
            % (
                matrix.n_samples,
                matrix.n_hashes,
                matrix.ksize,
                matrix.scaled,
                matrix.counts.nbytes / 1024**3,
            )
        )

        th = _grouping.Thresholds(t_low=args.t_low, t_pool=args.t_pool)
        try:
            distance = _grouping.distance_matrix(_grouping.read_pairwise(pairwise), matrix.samples)
        except ValueError as exc:
            error("%s: %s" % (pairwise, exc))
        given = _grouping.groups_from_labels(given_labels, matrix.samples) if given_labels else None
        try:
            partition = choose_groups(
                matrix,
                th,
                grouper=args.grouper,
                distance=distance,
                k=args.groups,
                budget_kmers=budget_kmers,
                given=given,
                rng_seed=args.seed,
            )
        except ValueError as exc:
            error(str(exc))

        sizes = [len(g) for g in _grouping.canonical(partition.groups)]
        comm(
            "%d group(s) of %s sample(s), chosen by %s"
            % (len(sizes), "/".join(str(size) for size in sizes), partition.search)
        )
        comm(
            "union assemblable: %s k-mers; redundancy %.2f; largest group %s k-mers"
            % (
                _kmers(partition.union * matrix.scaled),
                partition.redundancy,
                _kmers(partition.peak_hashes * matrix.scaled),
            )
        )
        if budget_kmers is not None and partition.peak_hashes * matrix.scaled > budget_kmers:
            # A partition over its own ceiling is worse than none: it is then compared against
            # runs that honoured theirs. Two ways it can still happen, with different fixes.
            over = "the largest group holds %s distinct k-mers, above the %s ceiling. " % (
                _kmers(partition.peak_hashes * matrix.scaled),
                _kmers(budget_kmers),
            )
            if min(sizes) == 1 and max(sizes) == 1:
                warning(
                    over + "It holds one sample, which cannot be split further, so no grouping "
                    "meets this ceiling. Raise --max-group-kmers (or -m): that sample's own "
                    "assembly needs about this much memory whatever the grouping."
                )
            else:
                warning(
                    over + "Nothing could be moved out of it at %d group(s). Raise "
                    "--max-group-kmers (or -m), or ask for more groups with -k." % len(sizes)
                )
        if args.groups is not None and args.grouper not in ("budget", "none"):
            # -k's help offers a ceil(n/k) cap per group, which the searches apply to the moves
            # they make and not to the seed they start from, so a lopsided seed can keep a group
            # over it. Say so rather than letting the comparability claim stand unchecked.
            cap = math.ceil(matrix.n_samples / args.groups)
            if max(sizes) > cap:
                warning(
                    "the largest group holds %d sample(s), above the %d (ceil(%d/%d)) that -k %d "
                    "offers. The search starts from a clustering cut, which can already be over "
                    "the cap, and moving samples out of it would lower the objective. Treat the "
                    "partition as unbalanced when comparing it with a balanced one at the same k."
                    % (max(sizes), cap, matrix.n_samples, args.groups, args.groups)
                )

        _grouping.write_groups(groups_table, partition.groups, matrix.samples, given_labels)
        _grouping.write_stats(
            os.path.join(args.output, STATS_TABLE),
            _grouping.stats_rows(
                matrix,
                partition.groups,
                th,
                budget_hashes=None if budget_kmers is None else budget_kmers / matrix.scaled,
                given=given_labels,
            ),
        )
        with open(os.path.join(args.output, RECORD_FILE), "w") as fh:
            json.dump(
                record(
                    args,
                    matrix,
                    partition,
                    budget_kmers=budget_kmers,
                    budget_source=budget_source,
                ),
                fh,
                indent=2,
            )
            fh.write("\n")
        ckpt.done("group")
        comm("which sample goes with which is in %s" % groups_table)
        announcement("SAMPLE GROUPING FINISHED SUCCESSFULLY!!!")
    finally:
        finish_run(rec, args.output)
    return 0


if __name__ == "__main__":
    import sys

    sys.exit(main(sys.argv[1:]))
