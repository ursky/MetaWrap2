"""Per-contig, per-sample coverage depth and intra-contig depth variance.

Replaces ``jgi_summarize_bam_contig_depths``, which MetaWrap2 previously called. Every binner
depends on the depth table, and keeping it in tested project code makes intermediate values
checkable. (A MaxBin2 defect, binning on wrong depths, was in how the jgi table was converted, and
was hard to diagnose through the external binary.)

The algorithm matches jgi's so numbers stay comparable with earlier measurements:

* Reads are filtered by mapping quality (``min_map_qual``) and alignment identity
  (``percent_identity``); unmapped, secondary, QC-failed and duplicate records are excluded. The
  identity floor is 90% where jgi's default is 97%; see :data:`PERCENT_IDENTITY` for the
  measurement, including 26% fewer clean bins at 97% on strain-rich data. Identity is NM over the
  read's query length, soft clips included, where jgi divides by the aligned length (see
  :func:`metawrap2.sam.identity_expression`), so ``percent_identity=97`` gives a table close to
  jgi's but not the same one.
* ``edge_bases`` (75) are trimmed from each contig end before averaging, because coverage drops
  where reads cannot overhang the edge, which biases short contigs most. A contig of
  ``<= 2 * edge_bases`` is measured whole.
* Variance is the variance of per-base depth inside the trimmed window, not across samples.
  metaBAT2 uses it as a second signal and rejects a table whose variance column is constant.

  With several samples the variance column carries little signal. metaBAT2 was given four depth
  tables with the same means and contigs and a variance column that was real, zeroed, shuffled
  between contigs, or randomly resampled, and the bins were scored with AMBER. At three samples
  all four were within 1.5% F1 (the shuffled one scored highest). At one sample real variance
  was worth about 10% (F1 0.457 against 0.416 zeroed). Cross-sample covariance carries the same
  information, so a cheaper estimator for cohorts mainly has to get the means right (where fairy
  falls short, see modules/coverage.py). One dataset, metaBAT2 only; MaxBin2 and CONCOCT do not
  read the variance column.

Per-base depths come from ``samtools depth``, which piles up in C and writes one row per position.
Only two running sums per contig per sample are kept, so memory does not grow with per-base data.

The pileup was assumed to dominate the cost and does not. On a 20 Mbp, 19 million row fixture,
``samtools view -u -e <identity> | samtools depth`` writes the rows in 0.97 s (19.5M rows/s) while
reading them with pandas and folding them with numpy takes 4.87 s (3.9M rows/s): four fifths of the
stage is the consumer, and the pileup spends the run blocked on a full pipe. That is why the stage
looks like a hang, and why ``ps`` shows low CPU.

So the rows are consumed by `mw2depth`, a small Rust program vendored at ``mw2depth/`` that keeps
the same two sums and hands them back as binary f64, which makes `samtools depth` the limit. It
decides nothing about coverage: the identity expression and the flag and mapping-quality filters
stay in the samtools processes upstream of it, so there is still one definition of coverage and it
is htslib's. Where the binary is not built, the pandas reader below does the same arithmetic and
the table is identical; :func:`fast_consumer` says which path a run takes.
"""

from __future__ import annotations

import csv
import os
import shutil
import subprocess
import tempfile
import threading
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from typing import IO, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from .command import runner
from .config import OPTIONAL_ENVS, env_prefix
from .modules._common import comm, warning
from .sam import EXCLUDED_FROM_DEPTH, identity_expression

#: Bases trimmed from each end of a contig before averaging. jgi's ``--maxEdgeBases`` default, about
#: one read length: the region where coverage drops because alignments cannot start before the
#: contig does.
EDGE_BASES = 75
#: Minimum alignment identity, in percent, for a read to count toward a contig's depth.
#:
#: 90 instead of jgi's 97. (The identity denominator also differs from jgi's; see
#: :func:`metawrap2.sam.identity_expression`.)
#: 97 was inherited without evaluation. On CAMI2 GI it discards half the mapped bases against the
#: true reference genomes (the gold assembly), where divergence is sequencing error plus strain
#: variation.
#:
#: One set of minimap2 alignments, six depth tables from it, metaBAT2 on each, AMBER and GUNC on the
#: results:
#:
#:     floor   mean depth   bins   AMBER F1   purity   HQ   clean HQ
#:     none        15.71      90     0.6607   0.8374     48      45
#:     90          15.70      88     0.6624   0.8375     48      47
#:     95          13.46      86     0.6574   0.8264     43      40
#:     97           8.35      74     0.6371   0.8175     37      35
#:     99           1.48      21     0.2452   0.7904      -       -
#:     100            -        7     0.0525   0.9998      -       -
#:
#: "clean HQ" counts bins that are >=70/<=10 and non-chimeric by GUNC. Compared with 90, the 97
#: floor gives 14 fewer bins and lower completeness, purity and clean HQ count (35 against 47, a 34%
#: gain at 90). A looser floor could let a relative's reads merge two strains and lower purity, but
#: AMBER purity and GUNC both show no such loss on this data.
#:
#: A floor is kept (90 instead of 0) because a read 20% divergent from a contig likely comes from
#: another organism; 0 and 90 are within 0.002 AMBER F1. Measured on one dataset with one binner,
#: so it is a module constant and an argument.
#:
#: Pass ``--percent-identity 97`` to reproduce MetaWrap1 or jgi depth tables: 97 is jgi's own
#: default and what metaBAT2's published validation used. A constant naming that value used to sit
#: below, and nothing read it.
PERCENT_IDENTITY = 90.0
#: Minimum MAPQ. 0, as jgi's ``--minMapQual`` default: multi-mapping reads are kept, since a repeat
#: shared between two genomes is coverage of both. Raise it to drop repeats instead.
MIN_MAP_QUAL = 0
#: SAM flags excluded from the pileup: unmapped, secondary, QC fail, PCR/optical duplicate.
#: Defined in :mod:`metawrap2.sam`, which the blobplot's coverage column reads as well, so the two
#: definitions of which records count move together.
EXCLUDED_FLAGS = EXCLUDED_FROM_DEPTH
#: Rows parsed per chunk; keeps a chunk to a few hundred MB at ten samples.
CHUNK_ROWS = 4_000_000

#: How many samtools threads one BAM's pileup gets on the pandas path, and so how many BAMs are
#: measured at once.
#:
#: `samtools depth` does not scale with threads: a user measured ~2 minutes per BAM on a large
#: machine at ~25% utilisation, over hours for 50 BAMs in sequence. Each BAM fills its own column
#: of the running sums, so several BAMs are measured at once. Four threads per pileup because
#: `samtools view` (identity filter, decompression) does use threads, and the pandas C parser and
#: numpy accumulation release the GIL.
DEPTH_THREADS_PER_BAM = 4

#: The same, with `mw2depth` consuming the rows, where two BAMs fit in the cores one used to take.
#:
#: A BAM's pipeline is three processes and the consumer is no longer one whole core: on the 19
#: million row fixture `view` takes 0.46 CPU-seconds, `depth` about 0.6, and `mw2depth` 0.2, so
#: about 1.3 cores are busy per BAM against 2.2 on the pandas path. Two rather than one so a
#: worker can still thread the BGZF decode, which is the larger half of the producer; `samtools
#: depth` itself is one thread whatever it is given (-@ 3 on both measured 0.99 s against 0.77 s
#: with none on a 30 MB BAM, where there is little to decode). What is left of the budget goes
#: into more BAMs at once, which is the scaling that was measured.
FAST_THREADS_PER_BAM = 2

#: Maximum pileups at once, whatever the thread budget allows. Bounds the number of processes and,
#: on the pandas path, the memory they hold.
MAX_DEPTH_WORKERS = 16

#: Peak resident memory one pandas worker needs, measured at CHUNK_ROWS on the fixture above
#: (1.03 GB of RSS for a single BAM). Sixteen workers is 16 GB, which is why a caller's ``-m``
#: bounds how many run at once. `mw2depth` holds two f64 per contig and no rows, a few MB for a
#: 200,000-contig catalogue, so the fast path is not bounded by this.
PANDAS_WORKER_MB = 1024

#: Share of a caller's ``-m`` the pandas workers' chunks may take together. Half, because nothing
#: else of this stage is large: the aligner and its sort have finished by the time depth is
#: measured, and ``-m`` is otherwise only read by that sort (see _common.sort_memory_per_thread).
DEPTH_MEMORY_SHARE = 0.5

#: The vendored Rust consumer: its source, the name it is built under, and the first bytes of its
#: output. See mw2depth/src/main.rs.
MW2DEPTH = "mw2depth"
MW2DEPTH_SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), MW2DEPTH)
SUMS_MAGIC = b"MW2DEPTH"

#: Points the stage at a `mw2depth` built somewhere else. Set it empty to measure the pandas path
#: against the fast one on the same BAMs, which is how the two are compared.
MW2DEPTH_ENV_VAR = "METAWRAP2_MW2DEPTH"

#: Where `install-env` compiles it: the env that already carries a Rust toolchain, because
#: `mw2norm` is on no conda channel either. The binary is then run by its path from inside this
#: stage rather than through ``mamba run -n``, which a pipeline of file descriptors has no room
#: for; it links nothing but libc, so it runs the same outside the env it was built in.
MW2DEPTH_ENV = OPTIONAL_ENVS["mw2norm"]

#: The first three columns, then two per sample. Defined once; three places used to spell it out
#: and one had it wrong.
LEADING_COLUMNS = ("contigName", "contigLen", "totalAvgDepth")


def _samtools(env: Optional[str]) -> List[str]:
    """``samtools`` as it must be invoked - inside *env* when conda envs are in use."""
    if not env:
        return ["samtools"]
    # The runner's own env prefix, so an env made with --prefix outside the active conda root is
    # entered with -p, as every other tool call enters it.
    return runner.env_prefix(env) + ["samtools"]


@lru_cache(maxsize=4)
def fast_consumer(env: Optional[str] = None) -> Optional[str]:
    """Path to a built `mw2depth`, or None when the rows have to go through pandas.

    Four places, in the order of how deliberate each one is: the environment variable, the env
    `install-env norm` compiles the vendored Rust tools into (`mw2norm` lives there too, and that
    env exists because it ships a Rust toolchain), PATH, and a release build left in the crate
    directory by a checkout.

    *env* is the calling module's conda env, and only says whether this run uses conda envs at all.
    Asking conda where its environments are costs about two seconds of subprocesses on this
    machine, which is nothing against a stage that takes minutes, but there is no reason to spend
    it for a run that was told not to use envs.

    Cached for the same reason, and because the answer cannot change inside a run. Tests replace
    this function rather than clearing the cache, so a host that happens to have a build does not
    change what they cover.
    """
    override = os.environ.get(MW2DEPTH_ENV_VAR)
    if override is not None:
        # Set and empty asks for the pandas path, which is how the two are compared. Set to
        # something that cannot be run is a mistake worth reporting, rather than quietly running
        # the slow path for hours.
        if not override:
            return None
        if not os.access(override, os.X_OK):
            raise RuntimeError(
                "%s=%s is not an executable file, so the depth stage cannot use it."
                % (MW2DEPTH_ENV_VAR, override)
            )
        return override
    prefix = env_prefix(MW2DEPTH_ENV) if env else None
    candidates = [
        os.path.join(prefix, "bin", MW2DEPTH) if prefix else None,
        shutil.which(MW2DEPTH),
        os.path.join(MW2DEPTH_SRC, "target", "release", MW2DEPTH),
    ]
    for candidate in candidates:
        if candidate and os.access(candidate, os.X_OK):
            return candidate
    return None


def contig_lengths(bam: str, env: Optional[str] = None) -> Dict[str, int]:
    """Contig names and lengths from *bam*'s header, in header order.

    Taken from the BAM instead of the assembly FASTA, so the table always matches the reference the
    reads were aligned to.
    """
    out = subprocess.run(
        _samtools(env) + ["view", "-H", bam],
        capture_output=True,
        text=True,
        check=True,
    )
    lengths: Dict[str, int] = {}
    for line in out.stdout.splitlines():
        if not line.startswith("@SQ"):
            continue
        name = length = None
        for field in line.split("\t")[1:]:
            if field.startswith("SN:"):
                name = field[3:]
            elif field.startswith("LN:"):
                length = int(field[3:])
        if name is not None and length is not None:
            lengths[name] = length
    if not lengths:
        raise ValueError("%s has no @SQ lines in its header, so it names no contigs." % bam)
    return lengths


#: The identity floor as a ``samtools view`` expression. It lives in :mod:`metawrap2.sam` with the
#: flag sets, because it is the other half of which records count toward a depth.
_identity_expression = identity_expression


def write_depth_table(
    bams: Sequence[str],
    out_path: str,
    *,
    samples: Optional[Sequence[str]] = None,
    edge_bases: int = EDGE_BASES,
    percent_identity: float = PERCENT_IDENTITY,
    min_map_qual: int = MIN_MAP_QUAL,
    min_contig_len: int = 1,
    env: Optional[str] = None,
    threads: int = 1,
    memory_gb: Optional[int] = None,
) -> str:
    """Write a contig x sample depth table for *bams* to *out_path*. Returns *out_path*.

    *samples* names the columns and defaults to each BAM's filename without extension. Column order
    follows *bams*.

    *threads* is the whole stage's budget, already capped by ``[limits]`` where a module resolved
    it, and is divided between the BAMs measured at once. *memory_gb* is the caller's ``-m``, and
    bounds how many BAMs the pandas path measures at once, each of which holds about
    PANDAS_WORKER_MB; with `mw2depth` consuming the rows nothing per worker is large enough to
    bound.
    """
    if not bams:
        raise ValueError("no BAMs given; there is nothing to measure depth from.")
    names = list(samples) if samples else [_sample_name(b) for b in bams]
    if len(names) != len(bams):
        raise ValueError(
            "%d sample name(s) for %d BAM(s); they have to correspond one to one."
            % (len(names), len(bams))
        )

    lengths = contig_lengths(bams[0], env=env)
    order = [c for c, n in lengths.items() if n >= min_contig_len]
    index = {contig: i for i, contig in enumerate(order)}

    # Two running sums per contig per sample, from which mean and variance are computed at the end.
    total = np.zeros((len(order), len(bams)), dtype=np.float64)
    total_sq = np.zeros((len(order), len(bams)), dtype=np.float64)
    # The divisor is the trimmed contig length from the header, as in jgi, not the number of
    # positions emitted. ``samtools depth -a`` emits nothing for a reference with no reads, so
    # counting positions made the divisor vary by sample: a contig with no reads in the first BAM
    # got a divisor of 1 in the others, and a 4 Mbp contig reported a depth of 1.6 million.
    widths = trimmed_widths(np.array([lengths[c] for c in order], dtype=np.int64), edge_bases)

    consumer = fast_consumer(env)
    workers = depth_workers(len(bams), threads, memory_gb=memory_gb, fast=consumer is not None)
    per_bam = max(1, threads // workers) if workers > 1 else threads

    def measure(job: Tuple[int, str]) -> None:
        column, bam = job
        comm("measuring per-base depth in %s" % os.path.basename(bam))
        _accumulate_bam(
            bam,
            column,
            lengths,
            index,
            edge_bases,
            percent_identity,
            min_map_qual,
            per_bam,
            env,
            total,
            total_sq,
        )

    jobs = list(enumerate(bams))
    comm(
        "folding the pileup with %s"
        % ("mw2depth (%s)" % consumer if consumer else "pandas (mw2depth is not built)")
    )
    if workers == 1:
        for job in jobs:
            measure(job)
    else:
        comm(
            "measuring %d BAM(s), %d at a time, %d samtools thread(s) "
            "per BAM" % (len(bams), workers, per_bam)
        )
        # Each BAM writes only its own column of `total`/`total_sq`, so no lock is needed. The
        # first exception raised by result() stops the stage before a partial table is written.
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for future in [pool.submit(measure, job) for job in jobs]:
                future.result()

    warn_if_no_depth(total, names, percent_identity)
    _write(out_path, order, lengths, names, total, total_sq, widths)
    return out_path


def warn_if_no_depth(total: np.ndarray, names: Sequence[str], percent_identity: float) -> None:
    """Say so when a BAM contributed no depth at all, naming the identity filter as a cause.

    An all-zero column is a table every binner will read as "this sample has no reads", and both
    ways of getting one are quiet. The identity filter is a ``samtools view`` expression over the
    ``NM`` aux tag, and a BAM whose aligner did not write NM has no tag for the expression to
    compare, so nothing is claimed here about whether htslib errors or drops the read: either way
    the stage says which samples came out empty rather than writing a table of zeros and exiting 0.
    The other way is a BAM aligned against a different assembly, whose contig names do not appear
    in the header the table is built from.
    """
    empty = [name for name, column in zip(names, total.sum(axis=0)) if not column]
    if not empty:
        return
    warning(
        "no read survived the pileup for %d of %d sample(s) (%s), so their depth is zero "
        "everywhere. Either nothing aligned, or the reads were aligned against a different "
        "assembly, or the BAM carries no NM tag for the %g%% identity filter to read "
        "(--percent-identity 0 turns the filter off)."
        % (len(empty), len(names), ", ".join(empty[:5]), percent_identity)
    )


def depth_workers(
    bam_count: int,
    threads: int,
    *,
    memory_gb: Optional[int] = None,
    fast: bool = False,
) -> int:
    """How many pileups to run at once, given *threads* and *memory_gb* for the whole stage.

    At most the number of BAMs and MAX_DEPTH_WORKERS, and each worker gets a share of *threads*:
    DEPTH_THREADS_PER_BAM on the pandas path, FAST_THREADS_PER_BAM where `mw2depth` consumes the
    rows, which is how the same budget measures more BAMs at once. One worker for a single BAM or a
    thread budget too small to divide.

    *memory_gb* bounds the pandas path, where each worker holds a chunk of rows: sixteen workers at
    PANDAS_WORKER_MB is 16 GB, more than a run given ``-m 8`` may use. It does not bound the fast
    path, which holds no rows.
    """
    per_bam = FAST_THREADS_PER_BAM if fast else DEPTH_THREADS_PER_BAM
    if bam_count <= 1 or threads <= per_bam:
        return 1
    workers = max(1, min(bam_count, MAX_DEPTH_WORKERS, threads // per_bam))
    if not fast and memory_gb:
        affordable = int(memory_gb * 1024 * DEPTH_MEMORY_SHARE) // PANDAS_WORKER_MB
        workers = max(1, min(workers, affordable))
    return workers


def trimmed_widths(contig_len: np.ndarray, edge_bases: int) -> np.ndarray:
    """How many bases of each contig are averaged over, after trimming both ends.

    A contig of ``<= 2 * edge_bases`` is measured whole so it is not lost to the binner.
    """
    trimmable = contig_len > 2 * edge_bases
    return np.where(trimmable, contig_len - 2 * edge_bases, contig_len).astype(np.float64)


def _accumulate_bam(
    bam: str,
    column: int,
    lengths: Dict[str, int],
    index: Dict[str, int],
    edge_bases: int,
    percent_identity: float,
    min_map_qual: int,
    threads: int,
    env: Optional[str],
    total: np.ndarray,
    total_sq: np.ndarray,
) -> None:
    """Pile up one BAM and fold it into *column* of the running sums.

    One BAM per call because the identity filter is a ``samtools view`` expression, and view reads
    one file. Rows then need not line up across samples, and errors name the failing BAM.

    The rows go to `mw2depth` where it is built and to pandas where it is not, and the two produce
    the same column: both add the same f64 values in the same order, so the table is byte-identical
    either way (tests/test_depth_consumer.py measures it on BAMs).

    ``samtools depth`` is no longer asked for ``-a``, which filled in the zero-depth positions of
    references that carry reads. It was there so the divisor could be counted from the rows, and
    the divisor is now the trimmed length from the BAM header (see trimmed_widths), so a row of
    depth 0 adds 0 to both sums and the position is counted whether or not it arrives. The rows it
    removes are the uncovered positions of covered contigs: 0.007% of the stream on a fixture at
    12x, more where coverage is patchy, and never a changed value in the table. A reference with no
    reads at all emits nothing either way, which is what made the counted divisor wrong.
    """
    consumer = fast_consumer(env)
    identity = _identity_expression(percent_identity)
    extra_threads = ["-@", str(max(0, threads - 1))] if threads > 1 else []
    stages = [
        ("samtools view", _samtools(env) + ["view", "-u"] + extra_threads + identity + [bam]),
        (
            "samtools depth",
            _samtools(env)
            + ["depth", "-Q", str(min_map_qual), "-G", str(EXCLUDED_FLAGS)]
            + extra_threads
            + ["-"],
        ),
    ]
    scratch = tempfile.mkdtemp(prefix="mw2depth-") if consumer else None
    try:
        if consumer and scratch:
            contigs = os.path.join(scratch, "contigs.tsv")
            _write_contigs(contigs, lengths, index)
            stages.append(
                (
                    MW2DEPTH,
                    [consumer, "--contigs", contigs, "--edge-bases", str(edge_bases)],
                )
            )
        procs = _start_chain(stages)
        last = procs[-1][1]
        assert last.stdout is not None
        # Drain every stderr in threads started before stdout is read. One warning per read can
        # fill the 64 KiB pipe buffer, which blocks samtools and then the read below (a deadlock).
        errors: Dict[str, str] = {}
        drains = [
            threading.Thread(target=_drain, args=(proc.stderr, errors, name), daemon=True)
            for name, proc in procs
        ]
        for thread in drains:
            thread.start()
        blob: Optional[bytes] = None
        try:
            if consumer:
                blob = last.stdout.read()
            else:
                frames = pd.read_csv(
                    last.stdout,
                    sep="\t",
                    header=None,
                    names=["contig", "pos", "depth"],
                    chunksize=CHUNK_ROWS,
                    dtype={"contig": str, "pos": np.int64, "depth": np.float64},
                    engine="c",
                    # A contig may be called NA, nan, null or None, or start with a quote. With
                    # pandas' defaults those became NaN (and lost their depth) or opened a quoted
                    # field, so the table differed from the mw2depth one.
                    keep_default_na=False,
                    na_filter=False,
                    quoting=csv.QUOTE_NONE,
                )
                for chunk in frames:
                    _accumulate(chunk, column, lengths, index, edge_bases, total, total_sq)
        finally:
            last.stdout.close()
            codes = [(name, proc.wait()) for name, proc in procs]
            for thread in drains:
                thread.join()
        # Exit statuses first: a consumer that refused the stream has a message about why, and a
        # short read is its consequence rather than the thing to report.
        _raise_for_chain(bam, codes, errors)
        if blob is not None:
            _fold_sums(blob, column, total, total_sq, bam)
    finally:
        if scratch:
            shutil.rmtree(scratch, ignore_errors=True)


#: Exit codes of a stage that died because the stage after it stopped reading, as a signal and as
#: a shell would report it. Such a stage is a casualty and not the cause.
BROKEN_PIPE_CODES = (-13, 141)


def _start_chain(
    stages: Sequence[Tuple[str, List[str]]],
) -> List[Tuple[str, subprocess.Popen]]:
    """Start *stages* as a pipeline, returning each stage's name and process in order.

    Every stage's stderr is a pipe for the caller to drain, and the last stage's stdout is a pipe
    for the caller to read. A stage's stdout is closed in this process once the next stage holds
    it, so an upstream stage gets EPIPE when a downstream one exits instead of writing into a pipe
    nobody will read. A stage that cannot start takes the ones already running down with it, rather
    than leaving a samtools process writing into a pipe with no reader.
    """
    procs: List[Tuple[str, subprocess.Popen]] = []
    upstream: Optional[IO[bytes]] = None
    try:
        for name, argv in stages:
            proc = subprocess.Popen(
                argv,
                stdin=upstream,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            if upstream is not None:
                upstream.close()
            upstream = proc.stdout
            procs.append((name, proc))
    except OSError:
        for _name, proc in procs:
            if proc.stdout is not None:
                proc.stdout.close()
            proc.kill()
            if proc.stderr is not None:
                proc.stderr.close()
            proc.wait()
        raise
    return procs


def _raise_for_chain(bam: str, codes: Sequence[Tuple[str, int]], errors: Dict[str, str]) -> None:
    """Raise naming the stage that failed, with every failing stage's output.

    The furthest downstream failure that is not a broken pipe is the one named, because a stage
    that exits takes the ones feeding it with it: a consumer that refused the stream would
    otherwise be reported as "samtools view failed", which names a tool that did nothing wrong.
    Every failing stage's stderr goes into the message, so the choice does not hide evidence.
    """
    failures = [(name, code) for name, code in codes if code != 0]
    if not failures:
        return
    candidates = [f for f in failures if f[1] not in BROKEN_PIPE_CODES] or failures
    name, code = candidates[-1]
    details = "\n".join(
        "%s: %s" % (failed, errors.get(failed, "").strip())
        for failed, _code in failures
        if errors.get(failed, "").strip()
    )
    raise RuntimeError("%s failed on %s (exit %d).\n%s" % (name, bam, code, details))


def _write_contigs(path: str, lengths: Dict[str, int], index: Dict[str, int]) -> None:
    """Write the contigs `mw2depth` measures, in the row order its sums are read back in.

    Only the measured contigs are listed, so `mw2depth` drops a row for anything else exactly as
    the pandas path drops a contig with no index entry.
    """
    with open(path, "w") as out:
        out.writelines(
            "%s\t%d\n" % (contig, lengths[contig])
            for contig, _row in sorted(index.items(), key=lambda item: item[1])
        )


def _fold_sums(blob: bytes, column: int, total: np.ndarray, total_sq: np.ndarray, bam: str) -> None:
    """Fold `mw2depth`'s two sums per contig into *column*.

    The sums arrive as little-endian f64 rather than as text, so the numbers the table is computed
    from are the ones that were accumulated, with no formatting or re-parsing between.
    """
    rows = total.shape[0]
    header = len(SUMS_MAGIC) + 8
    expected = header + 16 * rows
    count = int.from_bytes(blob[len(SUMS_MAGIC) : header], "little") if len(blob) >= header else -1
    if not blob.startswith(SUMS_MAGIC) or len(blob) != expected or count != rows:
        raise RuntimeError(
            "mw2depth did not return one pair of sums per contig for %s: %d bytes for %d "
            "contig(s), expected %d. Its output was cut short, or it is not mw2depth."
            % (bam, len(blob), rows, expected)
        )
    pairs = np.frombuffer(blob, dtype="<f8", count=2 * rows, offset=header).reshape(rows, 2)
    total[:, column] += pairs[:, 0]
    total_sq[:, column] += pairs[:, 1]


def _drain(pipe, into: Dict[str, str], name: str) -> None:
    """Read *pipe* to EOF into ``into[name]``, so the writer never blocks on a full buffer."""
    if pipe is None:
        return
    try:
        into[name] = pipe.read().decode(errors="replace")
    except (OSError, ValueError):
        into[name] = ""
    finally:
        pipe.close()


def _accumulate(
    chunk: pd.DataFrame,
    column: int,
    lengths: Dict[str, int],
    index: Dict[str, int],
    edge_bases: int,
    total: np.ndarray,
    total_sq: np.ndarray,
) -> None:
    """Fold one chunk of ``samtools depth`` rows into *column* of the running sums.

    A chunk can span contigs, so the trim window is applied using each row's contig length.
    """
    rows = chunk["contig"].map(index)
    keep = rows.notna()
    if not keep.any():
        return
    chunk = chunk[keep.to_numpy()]
    rows = rows[keep].to_numpy(dtype=np.int64)

    contig_len = chunk["contig"].map(lengths).to_numpy(dtype=np.int64)
    pos = chunk["pos"].to_numpy(dtype=np.int64)
    # Trim both ends, except on contigs too short to trim, which are measured whole.
    trimmable = contig_len > 2 * edge_bases
    low = np.where(trimmable, edge_bases, 0)
    high = np.where(trimmable, contig_len - edge_bases, contig_len)
    inside = (pos > low) & (pos <= high)
    if not inside.any():
        return
    rows = rows[inside]
    depths = chunk["depth"].to_numpy(dtype=np.float64)[inside]

    np.add.at(total[:, column], rows, depths)
    np.add.at(total_sq[:, column], rows, depths * depths)


def _write(
    out_path: str,
    order: Sequence[str],
    lengths: Dict[str, int],
    names: Sequence[str],
    total: np.ndarray,
    total_sq: np.ndarray,
    widths: np.ndarray,
) -> None:
    """Write the table with six significant figures, as jgi's tool did."""
    positions = np.maximum(widths, 1.0)[:, None]
    mean = total / positions
    # E[x^2] - E[x]^2, floored at zero because rounding gives small negatives for constant depth.
    variance = np.maximum(total_sq / positions - mean * mean, 0.0)
    totals = mean.sum(axis=1)

    header = list(LEADING_COLUMNS)
    for name in names:
        header += [name, "%s-var" % name]
    with open(out_path, "w") as out:
        out.write("\t".join(header) + "\n")
        for i, contig in enumerate(order):
            cells = [contig, str(lengths[contig]), "%g" % totals[i]]
            for j in range(len(names)):
                cells += ["%g" % mean[i, j], "%g" % variance[i, j]]
            out.write("\t".join(cells) + "\n")


def _sample_name(bam: str) -> str:
    return os.path.splitext(os.path.basename(bam))[0]


def read_depth_table(path: str) -> Tuple[List[str], pd.DataFrame]:
    """Read a depth table, returning its sample names and the frame. For tests and for scoring."""
    frame = pd.read_csv(
        path, sep="\t", keep_default_na=False, na_filter=False, quoting=csv.QUOTE_NONE
    )
    samples = [c for c in frame.columns[3:] if not c.endswith("-var")]
    return samples, frame
