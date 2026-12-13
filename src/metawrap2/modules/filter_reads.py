"""MetaWrap2 filter_reads: thin a paired read set with the k-mer depth filter, for an assembler.

The filter drops read pairs whose k-mers the samples given already cover, so an assembly of the
result holds fewer distinct k-mers and fits in less memory. `assembly --filter-reads` runs the same
filter on the pair it is about to assemble; this module runs it on its own, so the filtered reads
can be assembled by hand, measured, or kept and re-used.

One run writes one pair. The decision is group-wide: a pair is dropped because the samples given
already cover its k-mers, which cannot be decided a sample at a time, so several `-1`/`-2` pairs
go in as one co-assembly group and come out as one filtered pair. To thin each sample on its own,
run the module once per sample.

The output is assembler input. Do not align it for `coverage`, `binning` or `quant_bins`: thinning
flattens the differential-coverage signal the binners separate genomes by, so those steps read the
raw per-sample reads.

The filter, its options and its environment are in :mod:`metawrap2.readfilter`.

Author: Gherman Uritskiy.
"""

from __future__ import annotations

import argparse
import os
from typing import List, Tuple

from .. import readfilter as _readfilter
from ..cliformat import make_parser
from ..config import load_settings
from ._common import (
    announcement,
    check_disk_space,
    check_fastq,
    comm,
    dry_run,
    ensure_dir,
    error,
    expect_produced,
    finish_run,
    make_checkpoint,
    memory_arg,
    output_existed,
    resolve_memory_gb,
    resolve_threads,
    start_run,
    threads_arg,
    validate_inputs,
    warning,
)


def _parse_args(argv: List[str]) -> argparse.Namespace:
    p = make_parser(
        prog="metawrap2 filter_reads",
        usage="metawrap2 filter_reads [options] -o output_dir -1 s1_1.fastq -2 s1_2.fastq "
        "[-1 s2_1.fastq -2 s2_2.fastq ...]",
        description="Thin paired reads whose k-mers the samples given already cover, with mw2norm "
        "(.gz accepted). Writes one filtered pair for the whole set, as assembler input.",
    )
    p.add_argument(
        "-1",
        dest="reads_1",
        action="append",
        default=[],
        metavar="FASTQ",
        help="forward reads of one sample; repeat with the matching -2 for every sample that "
        "shares an assembly",
    )
    p.add_argument(
        "-2",
        dest="reads_2",
        action="append",
        default=[],
        metavar="FASTQ",
        help="reverse reads of the sample named by the matching -1",
    )
    # Declared only to be refused by name. Without it argparse reports an unrecognised argument,
    # which does not say why long reads cannot be filtered; `assembly` takes -L, so a user who
    # has one of those command lines in hand reaches for it here.
    p.add_argument("-L", "--long-reads", nargs="+", metavar="FILE", help=argparse.SUPPRESS)
    p.add_argument("-o", "--output", required=True, help="output directory")
    threads_arg(p)
    memory_arg(p)
    _readfilter.add_filter_args(p)
    p.add_argument("--config", help="path to metawrap2.toml")
    return p.parse_args(argv)


def read_pairs(args) -> List[Tuple[str, str]]:
    """The sample pairs to filter, as (R1, R2), after refusing input the filter cannot read.

    mw2norm counts k-mers over a pair and writes a pair back, so every input has to be a pair:
    long reads have none, and a lone mate names no pair at all. Both are decidable from argv, and
    `assembly` used to build the filter command with an unset mate instead of saying so.
    """
    if args.long_reads:
        error(
            "filter_reads takes paired short reads (-1/-2) and cannot filter long reads: it "
            "thins a pair towards a target coverage and writes a pair back. Assemble long reads "
            "with `metawrap2 assembly -L` instead, which does not filter them"
        )
    forward = list(args.reads_1 or [])
    reverse = list(args.reads_2 or [])
    if not forward and not reverse:
        error("nothing to filter: pass one -1 and -2 pair per sample")
    if len(forward) != len(reverse):
        error(
            "-1 was given %d time(s) and -2 %d time(s); each -1 needs the matching -2, because "
            "the filter keeps or drops a pair as a pair" % (len(forward), len(reverse))
        )
    return list(zip(forward, reverse))


def _absolutize(args) -> None:
    """Make every read path absolute.

    ``_common.absolutize_paths`` rewrites ``reads_1``/``reads_2`` only where they are single
    paths, and here each is a list of one path per sample.
    """
    for name in ("reads_1", "reads_2"):
        paths = getattr(args, name, None) or []
        setattr(args, name, [os.path.abspath(os.path.expanduser(path)) for path in paths])
    if args.output:
        args.output = os.path.abspath(os.path.expanduser(args.output))


def _report(stats_path: str, pairs: int) -> None:
    """Say how much of the input came out, per sample where the report carries it."""
    kept = _readfilter.kept_share(stats_path)
    if kept is None:
        # The reads are written before the report, so a missing report does not lose a finished
        # filter. The run says nothing about how much came out.
        return
    comm("kept %s of the read pairs" % kept)
    if pairs > 1:
        for line in _readfilter.per_sample_lines(stats_path):
            comm(line)


def main(argv: List[str]) -> int:
    args = _parse_args(argv)
    settings = load_settings(args.config)
    _absolutize(args)
    pairs = read_pairs(args)
    resolve_threads(args, settings)
    resolve_memory_gb(args, settings)

    reads = args.reads_1 + args.reads_2
    validate_inputs(
        "filter_reads",
        [(check_fastq, path, "forward reads (-1)") for path in args.reads_1]
        + [(check_fastq, path, "reverse reads (-2)") for path in args.reads_2],
    )
    check_disk_space("filter_reads", settings, reads, args.output)

    env = _readfilter.env_for_filter() if settings.use_conda_envs else None
    rec = start_run("filter_reads", args, env, settings, inputs=reads)
    ckpt = make_checkpoint(args.output)
    try:
        announcement("FILTERING READS")
        if output_existed():
            warning("%s already exists." % args.output)
        ensure_dir(args.output)
        comm(
            "%d sample(s) in, one filtered pair out. Assemble it; align the raw reads for "
            "coverage and binning" % len(pairs)
        )

        out_1 = os.path.join(args.output, _readfilter.OUT_1)
        out_2 = os.path.join(args.output, _readfilter.OUT_2)
        stats = os.path.join(args.output, _readfilter.STATS)
        if ckpt.todo("filter", params=_readfilter.stage_parameters(pairs, args)):
            _readfilter.filter_pairs(
                pairs,
                args.output,
                k=args.filter_k,
                target=args.filter_target,
                per_sample_cap=args.filter_per_sample_cap,
                threads=args.threads,
                memory=_readfilter.memory_gb(args),
                env=env,
                asked_by="filter_reads",
            )
            expect_produced(out_1, "filtered forward reads")
            expect_produced(out_2, "filtered reverse reads")
            ckpt.done("filter")
        else:
            comm("skipping the read filter (already done; --resume)")

        if not dry_run():
            _report(stats, len(pairs))
        comm("-> %s" % out_1)
        comm("-> %s" % out_2)
        comm("-> %s" % stats)
        announcement("READ FILTERING FINISHED")
    finally:
        finish_run(rec, args.output)
    return 0


if __name__ == "__main__":
    import sys

    sys.exit(main(sys.argv[1:]))
