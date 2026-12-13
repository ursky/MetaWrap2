"""The k-mer depth read filter, `mw2norm`: its command, its options and its environment.

The filter drops read pairs whose k-mers the group already covers, so a co-assembly holds fewer
distinct k-mers and fits in less memory. 26_read_filtering of the benchmark set measures it: on six
cohorts it removed 59% to 80% of read pairs, cut peak assembly memory by 54% to 81% and assembly
wall clock by 29% to 54%, and recovered as many clean MAGs as assembling every read. Those cohorts
were 1 to 20 samples and one 18-sample group lost 16.7 of 118 clean MAGs, which is why `assembly`
leaves the filter off unless asked.

Two callers share this module: the `filter_reads` module, which filters a read set on its own, and
`assembly --filter-reads`, which filters the pair it is about to assemble. The command, the
defaults and the environment lookup are here so that both run the same filter. While the filter
was reachable only through `assembly`, all three of the defects that kept it from ever running were
in that one caller.

The filter is group-aware: a pair is dropped because the group already covers its k-mers, which
cannot be decided a sample at a time, so every sample of a co-assembly group goes into one
invocation with one `--in` per pair.

The filtered reads are an assembler's input and nothing else's. `coverage` and the binners align
the raw per-sample reads, because thinning flattens the differential-coverage signal the binners
separate genomes by.
"""

from __future__ import annotations

import json
import os
import shutil
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .cliformat import bounded_float, bounded_int
from .cmdtemplate import fill_command, quoted_words
from .command import run, runner
from .config import OPTIONAL_ENVS, conda_env_exists
from .logging import comm, error

__all__ = [
    "DEFAULT_K",
    "DEFAULT_MEMORY_GB",
    "DEFAULT_PER_SAMPLE_CAP",
    "DEFAULT_TARGET",
    "FILTER_ENV",
    "FLAG",
    "MW2NORM",
    "OFF_FLAG",
    "OUT_1",
    "OUT_2",
    "STATS",
    "TOOL",
    "add_filter_args",
    "assembly_step_flags",
    "env_for_filter",
    "filter_pairs",
    "kept_share",
    "memory_gb",
    "per_sample_lines",
    "read_stats",
    "require_tool",
    "stage_parameters",
]

# ─── COMMAND (edit flags here) ───────────────────────────────────────────────────────────────
#: ``--in`` is repeated once per sample pair, so it is filled from :func:`quoted_words` rather
#: than as a single field: `fill_command` quotes an ordinary value into one shell word, and
#: mw2norm matched ``"--in r1,r2"`` against none of its flags and exited 2 before reading a byte.
#:
#: ``--compress`` is left at mw2norm's default of 1. The output is a temporary file an assembler
#: reads once.
MW2NORM = (
    "mw2norm {inputs} --out-1 {o1} --out-2 {o2} --k {k} --target {target}"
    " --per-sample-cap {cap} --threads {threads} --memory-gb {mem} --stats {stats}"
)
#: The executable, and the name the run record and any failure report it under.
TOOL = "mw2norm"
# ─── CONSTANTS ───────────────────────────────────────────────────────────────────────────────
#: The operating point the benchmark recommends: k=20 towards 20x, with one sample capped at twice
#: the group's median kept pairs.
DEFAULT_TARGET = 20.0
DEFAULT_K = 20
DEFAULT_PER_SAMPLE_CAP = 2.0
#: Sketch size used only when the caller has no memory budget to pass on. mw2norm's own default.
DEFAULT_MEMORY_GB = 16.0
#: mw2norm is on no conda channel, so it lives in its own env, built by `install-env norm` from the
#: source vendored at `src/metawrap2/mw2norm/`. Callers reach it the way they reach every other
#: tool rather than requiring it on PATH.
FILTER_ENV = OPTIONAL_ENVS["mw2norm"]
#: What the filter writes, under whichever directory the caller gives it.
OUT_1 = "filtered_1.fastq.gz"
OUT_2 = "filtered_2.fastq.gz"
STATS = "filter_stats.json"
#: `assembly`'s flag, and the flag that turns it off again where a driver switched it on.
FLAG = "--filter-reads"
OFF_FLAG = "--no-filter-reads"
# ─────────────────────────────────────────────────────────────────────────────────────────────


def add_filter_args(parser) -> None:
    """Add the filter's own parameters, spelled the same way wherever the filter is reachable.

    `assembly --filter-reads` and the `filter_reads` module take the same four options with the
    same names, defaults and help text, so a command line moves between them unchanged and the
    measured operating point is written down once.
    """
    parser.add_argument(
        "--filter-target",
        type=bounded_float(0.1),
        default=DEFAULT_TARGET,
        metavar="X",
        help="coverage the filter thins towards",
    )
    parser.add_argument(
        "--filter-k",
        type=bounded_int(4, 32),
        default=DEFAULT_K,
        metavar="N",
        help="k-mer length the filter counts on",
    )
    parser.add_argument(
        "--filter-per-sample-cap",
        type=bounded_float(0.0),
        default=DEFAULT_PER_SAMPLE_CAP,
        metavar="X",
        help="cap one sample at this multiple of the group's median kept pairs; 0 disables",
    )
    parser.add_argument(
        "--filter-memory",
        type=bounded_float(0.1),
        default=None,
        metavar="GB",
        help="sketch size for the filter in GB (default: this run's memory budget)",
    )


def memory_gb(args) -> float:
    """Sketch size for this run, in GB.

    ``--filter-memory`` wins, then the run's memory budget, which is resolved before any step
    starts. The last fallback is for a caller that resolved no budget, and is mw2norm's own default
    rather than a guess of ours.
    """
    budget = getattr(args, "filter_memory", None) or getattr(args, "memory", None)
    return float(budget) if budget else DEFAULT_MEMORY_GB


def env_for_filter(fallback: Optional[str] = None) -> Optional[str]:
    """The env mw2norm runs in: its own where `install-env norm` built it, else *fallback*.

    *fallback* is the calling module's env, where the binary may be on PATH instead.
    """
    return FILTER_ENV if conda_env_exists(FILTER_ENV) else fallback


def require_tool(asked_by: str = FLAG, hint: str = "") -> None:
    """Fail now, naming the command that installs mw2norm, when neither the env nor PATH has it.

    The filter runs before the assembler, so a missing binary would otherwise surface as a
    command-not-found that reads like a broken module. *hint* is appended for a caller that can
    carry on without the filter.
    """
    if runner.dry_run:
        return
    if conda_env_exists(FILTER_ENV) or shutil.which(TOOL) is not None:
        return
    error(
        "%s needs mw2norm, which is not installed. Run `metawrap2 install-env norm` to build it, "
        "then re-run.%s" % (asked_by, (" " + hint) if hint else "")
    )


def filter_pairs(
    pairs: Sequence[Tuple[str, str]],
    out_dir: str,
    *,
    k: int = DEFAULT_K,
    target: float = DEFAULT_TARGET,
    per_sample_cap: float = DEFAULT_PER_SAMPLE_CAP,
    threads: Optional[int] = None,
    memory: float = DEFAULT_MEMORY_GB,
    env: Optional[str] = None,
    asked_by: str = FLAG,
    hint: str = "",
) -> Tuple[str, str]:
    """Thin *pairs* into one filtered pair under *out_dir*, and return its two paths.

    One invocation covers every pair given, because the filter decides over the whole group.
    """
    require_tool(asked_by, hint)
    if not runner.dry_run:
        os.makedirs(out_dir, exist_ok=True)
    out_1 = os.path.join(out_dir, OUT_1)
    out_2 = os.path.join(out_dir, OUT_2)
    stats = os.path.join(out_dir, STATS)
    comm(
        "thinning reads whose k-mers the %d sample(s) already cover, at k=%d towards %gx"
        % (len(pairs), k, target)
    )
    inputs: List[str] = []
    for r1, r2 in pairs:
        inputs += ["--in", "%s,%s" % (r1, r2)]
    run(
        fill_command(
            MW2NORM,
            inputs=quoted_words(inputs),
            o1=out_1,
            o2=out_2,
            k=k,
            target=target,
            cap=per_sample_cap,
            threads=threads or 1,
            mem=memory,
            stats=stats,
        ),
        env=env,
        tool=TOOL,
    )
    return out_1, out_2


def read_stats(stats_path: str) -> Optional[Dict[str, Any]]:
    """mw2norm's JSON report as a dict, or None where it cannot be read.

    A missing or malformed report is not a failure of the filter: the reads are written before the
    report is, so a caller goes on and says nothing about how much came out.
    """
    try:
        with open(stats_path) as handle:
            report = json.load(handle)
    except (OSError, ValueError):
        return None
    return report if isinstance(report, dict) else None


def kept_share(stats_path: str) -> Optional[str]:
    """``pairs_kept / pairs_in`` as a percentage string, or None if the report states neither."""
    report = read_stats(stats_path)
    if report is None:
        return None
    try:
        total, kept = float(report["pairs_in"]), float(report["pairs_kept"])
    except (KeyError, TypeError, ValueError):
        return None
    if total <= 0:
        return None
    return "%.1f%%" % (100.0 * kept / total)


def per_sample_lines(stats_path: str) -> List[str]:
    """One line per sample in the report: how many pairs it put in and how many were kept.

    Empty where the report does not carry the per-sample block. Each sample is scaled on its own
    (the ``scale`` field), so the group share alone does not say what happened to a given sample.
    """
    report = read_stats(stats_path)
    rows = (report or {}).get("per_sample")
    if not isinstance(rows, list):
        return []
    lines: List[str] = []
    for row in rows:
        if not isinstance(row, dict):
            continue
        try:
            total, kept = float(row["pairs_in"]), float(row["pairs_kept"])
        except (KeyError, TypeError, ValueError):
            continue
        share = "%.1f%%" % (100.0 * kept / total) if total > 0 else "no pairs"
        lines.append("%s: kept %d of %d pairs (%s)" % (row.get("sample", "?"), kept, total, share))
    return lines


def stage_parameters(pairs: Sequence[Tuple[str, str]], args) -> Dict[str, Any]:
    """What a filtered pair depends on, as a checkpoint stage's parameters.

    A ``--resume`` that reused a pair filtered at another k or target would hand the assembler
    reads that the run's own record does not describe. Threads and the sketch size are left out,
    as resource grants are left out of every resume key.
    """
    return {
        "pairs": [list(pair) for pair in pairs],
        "k": args.filter_k,
        "target": args.filter_target,
        "per_sample_cap": args.filter_per_sample_cap,
    }


def assembly_step_flags(paired: bool) -> List[str]:
    """What an end-to-end driver adds to its `assembly` step for the filter to run.

    `run` and `cohort` assemble reads they then bin, which is the case the filter was measured on,
    so they ask for it; `assembly` on its own leaves it off. A sheet turns it off again with
    :data:`OFF_FLAG` under ``[modules] assembly``, which the driver appends after these flags, and
    the later flag wins.

    *paired* is false for a single-end or interleaved assembly. The filter has nothing to do there:
    it counts k-mers over a pair and writes a pair back, and `assembly` refuses the flag without
    both mates.
    """
    return [FLAG] if paired else []
