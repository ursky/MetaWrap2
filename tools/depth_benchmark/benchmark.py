"""Time the depth stage before and after the `mw2depth` consumer, and check the tables match.

The stage is O(assembly bases x BAMs) and was four fifths consumer, so the thing to measure is
rows a second with each consumer, at several BAM counts and thread budgets. Every run's table is
hashed and compared with a serial run of the old path over the same BAMs, because a faster stage
that moves a depth value is a regression and not a speedup.

The "before" implementation is in this file rather than imported, since it no longer exists in the
package: it is the path as of 2.1.11, which asked `samtools depth` for `-a` and read the rows with
pandas. `_accumulate`, `_write` and `trimmed_widths` are untouched by the change and are imported,
so this is the old arithmetic and not a re-implementation of it.

Usage:

    python tools/depth_benchmark/benchmark.py --samtools /path/to/samtools \\
        --out tools/depth_benchmark/results.csv --work /tmp/depth_bench bam [bam ...]

Writes one CSV row per timed run. The BAMs have to be coordinate-sorted and share a header, as the
ones the coverage module builds against one catalogue do.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import os
import platform
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from metawrap2 import depth

#: BAM counts and thread budgets timed. Two sweeps that cross at the largest point, so the table
#: carries both scalings without timing the whole grid.
BAM_COUNTS = (1, 3, 9, 18)
THREAD_COUNTS = (1, 2, 4, 8, 12)

FIELDS = [
    "consumer",
    "bams",
    "threads",
    "workers",
    "seconds",
    "rows",
    "rows_per_second",
    "md5",
    "same_table_as_before",
]


def rows_in_stream(samtools: str, bam: str, all_positions: bool) -> int:
    """How many rows the producer writes for one BAM, with and without ``-a``."""
    view = subprocess.Popen(
        [samtools, "view", "-u", "-e", "[NM] <= (qlen * 0.1)", bam], stdout=subprocess.PIPE
    )
    argv = [samtools, "depth", "-Q", "0", "-G", str(depth.EXCLUDED_FLAGS), "-"]
    if all_positions:
        argv.insert(2, "-a")
    pileup = subprocess.Popen(argv, stdin=view.stdout, stdout=subprocess.PIPE)
    assert view.stdout is not None and pileup.stdout is not None
    view.stdout.close()
    rows = 0
    for _line in pileup.stdout:
        rows += 1
    pileup.stdout.close()
    pileup.wait()
    view.wait()
    return rows


def before(samtools: str, bams: Sequence[str], out_path: str, threads: int) -> int:
    """The depth stage as it was: ``samtools depth -a`` into pandas chunks. Returns the workers."""
    lengths = depth.contig_lengths(bams[0])
    order = list(lengths)
    index = {contig: row for row, contig in enumerate(order)}
    total = np.zeros((len(order), len(bams)))
    total_sq = np.zeros((len(order), len(bams)))
    widths = depth.trimmed_widths(np.array([lengths[c] for c in order], dtype=np.int64), 75)
    workers = depth.depth_workers(len(bams), threads)
    per_bam = max(1, threads // workers) if workers > 1 else threads

    def measure(job: Tuple[int, str]) -> None:
        column, bam = job
        extra = ["-@", str(max(0, per_bam - 1))] if per_bam > 1 else []
        view = subprocess.Popen(
            [samtools, "view", "-u"] + extra + ["-e", "[NM] <= (qlen * 0.1)", bam],
            stdout=subprocess.PIPE,
        )
        pileup = subprocess.Popen(
            [samtools, "depth", "-a", "-Q", "0", "-G", str(depth.EXCLUDED_FLAGS)] + extra + ["-"],
            stdin=view.stdout,
            stdout=subprocess.PIPE,
        )
        assert view.stdout is not None and pileup.stdout is not None
        view.stdout.close()
        frames = pd.read_csv(
            pileup.stdout,
            sep="\t",
            header=None,
            names=["contig", "pos", "depth"],
            chunksize=depth.CHUNK_ROWS,
            dtype={"contig": str, "pos": np.int64, "depth": np.float64},
            engine="c",
        )
        for chunk in frames:
            depth._accumulate(chunk, column, lengths, index, 75, total, total_sq)
        pileup.stdout.close()
        if pileup.wait() or view.wait():
            raise RuntimeError("the old path failed on %s" % bam)

    jobs = list(enumerate(bams))
    if workers == 1:
        for job in jobs:
            measure(job)
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for future in [pool.submit(measure, job) for job in jobs]:
                future.result()
    names = [os.path.splitext(os.path.basename(b))[0] for b in bams]
    depth._write(out_path, order, lengths, names, total, total_sq, widths)
    return workers


def after(bams: Sequence[str], out_path: str, threads: int, consumer: Optional[str]) -> int:
    """The stage as it is now, with the consumer chosen by *consumer*."""
    os.environ[depth.MW2DEPTH_ENV_VAR] = consumer or ""
    depth.fast_consumer.cache_clear()
    workers = depth.depth_workers(len(bams), threads, fast=depth.fast_consumer(None) is not None)
    depth.write_depth_table(
        bams,
        out_path,
        samples=[os.path.splitext(os.path.basename(b))[0] for b in bams],
        threads=threads,
    )
    return workers


def floors(samtools: str, bam: str, consumer: str, work: str) -> List[Dict[str, object]]:
    """Time the parts of one BAM's pipeline, to say what the stage is now bound by.

    Three points: `samtools view` on its own (BGZF decode and the identity filter), the whole
    producer with its rows discarded, and the consumer on its own reading the same rows back from
    a file. The stage cannot be faster than the producer, so the producer's share of the pipeline
    is the answer to whether anything of ours is still in the way.
    """
    rows_path = os.path.join(work, "rows.tsv")
    identity = ["-e", "[NM] <= (qlen * 0.1)"]
    contigs = os.path.join(work, "contigs.tsv")
    lengths = depth.contig_lengths(bam)
    with open(contigs, "w") as handle:
        handle.writelines("%s\t%d\n" % item for item in lengths.items())

    def timed(label: str, run) -> Dict[str, object]:
        start = time.time()
        rows = run()
        elapsed = time.time() - start
        return {
            "consumer": label,
            "bams": 1,
            "threads": 1,
            "workers": 1,
            "seconds": round(elapsed, 2),
            "rows": rows,
            "rows_per_second": int(rows / elapsed),
            "md5": "",
            "same_table_as_before": "",
        }

    def view_only() -> int:
        with open(os.devnull, "wb") as sink:
            subprocess.run([samtools, "view", "-u"] + identity + [bam], stdout=sink, check=True)
        return rows_count

    def produce(destination) -> None:
        view = subprocess.Popen([samtools, "view", "-u"] + identity + [bam], stdout=subprocess.PIPE)
        pileup = subprocess.Popen(
            [samtools, "depth", "-Q", "0", "-G", str(depth.EXCLUDED_FLAGS), "-"],
            stdin=view.stdout,
            stdout=destination,
        )
        assert view.stdout is not None
        view.stdout.close()
        assert pileup.wait() == 0 and view.wait() == 0

    def producer_only() -> int:
        # Rows discarded rather than written, so this is the producer and not the disk under it.
        with open(os.devnull, "wb") as sink:
            produce(sink)
        return rows_count

    def consumer_only() -> int:
        with open(rows_path, "rb") as rows_file, open(os.devnull, "wb") as sink:
            subprocess.run(
                [consumer, "--contigs", contigs, "--edge-bases", "75"],
                stdin=rows_file,
                stdout=sink,
                check=True,
            )
        return rows_count

    rows_count = rows_in_stream(samtools, bam, False)
    measured = [
        timed("samtools_view_only", view_only),
        timed("samtools_producer_only", producer_only),
    ]
    # The consumer is timed from a file so the producer is not in the measurement; writing it is
    # not timed.
    with open(rows_path, "wb") as rows_file:
        produce(rows_file)
    measured.append(timed("mw2depth_only", consumer_only))
    os.remove(rows_path)
    os.remove(contigs)
    return measured


def md5(path: str) -> str:
    with open(path, "rb") as handle:
        return hashlib.md5(handle.read()).hexdigest()


def main(argv: List[str]) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samtools", default="samtools", help="samtools to time")
    ap.add_argument("--mw2depth", default=None, help="the consumer (default: the built crate)")
    ap.add_argument("--out", required=True, help="where to write the CSV")
    ap.add_argument("--work", required=True, help="directory for the tables written while timing")
    ap.add_argument(
        "--only",
        choices=("both", "grid", "floor"),
        default="both",
        help="time the consumers over BAM counts and thread budgets (grid), the parts of one "
        "BAM's pipeline (floor), or both (default)",
    )
    ap.add_argument("--append", action="store_true", help="add to --out instead of replacing it")
    ap.add_argument("bams", nargs="+")
    args = ap.parse_args(argv)

    consumer = args.mw2depth or os.path.join(
        depth.MW2DEPTH_SRC, "target", "release", depth.MW2DEPTH
    )
    if not os.access(consumer, os.X_OK):
        sys.exit(
            "%s is not built; run cargo build --release --offline in %s"
            % (consumer, depth.MW2DEPTH_SRC)
        )
    os.makedirs(args.work, exist_ok=True)
    # The producer is on PATH for the stage's own samtools calls, which take no path.
    os.environ["PATH"] = (
        os.path.dirname(os.path.abspath(args.samtools)) + os.pathsep + os.environ["PATH"]
    )

    results: List[Dict[str, object]] = []
    if args.only in ("both", "floor"):
        results += floors(args.samtools, args.bams[0], consumer, args.work)
        for row in results:
            print(
                "%-24s %8.2f s %10d rows/s"
                % (row["consumer"], row["seconds"], row["rows_per_second"])
            )
    counts = [n for n in BAM_COUNTS if n <= len(args.bams)] if args.only != "floor" else []
    runs: List[Tuple[str, int, int]] = []
    for n in counts:
        runs.append(("before", n, 1))
    runs += [("before", n, max(THREAD_COUNTS)) for n in counts if n != 1]
    runs += [("after", n, max(THREAD_COUNTS)) for n in counts]
    if counts:
        runs += [("before", max(counts), t) for t in THREAD_COUNTS]
        runs += [("after", max(counts), t) for t in THREAD_COUNTS]
    seen = set()
    ordered = [run for run in runs if not (run in seen or seen.add(run))]

    rows_per_bam = (
        {
            "before": rows_in_stream(args.samtools, args.bams[0], True),
            "after": rows_in_stream(args.samtools, args.bams[0], False),
        }
        if ordered
        else {}
    )
    reference: Dict[int, str] = {}
    for consumer_name, count, threads in ordered:
        bams = list(args.bams[:count])
        table = os.path.join(args.work, "%s_%d_%d.txt" % (consumer_name, count, threads))
        start = time.time()
        if consumer_name == "before":
            workers = before(args.samtools, bams, table, threads)
        else:
            workers = after(bams, table, threads, consumer)
        elapsed = time.time() - start
        digest = md5(table)
        reference.setdefault(count, digest)
        rows = rows_per_bam[consumer_name] * count
        results.append(
            {
                "consumer": consumer_name,
                "bams": count,
                "threads": threads,
                "workers": workers,
                "seconds": round(elapsed, 2),
                "rows": rows,
                "rows_per_second": int(rows / elapsed),
                "md5": digest,
                "same_table_as_before": digest == reference[count],
            }
        )
        print(
            "%-7s %2d BAM(s) t=%-3d %2d worker(s) %8.2f s %10d rows/s %s"
            % (
                consumer_name,
                count,
                threads,
                workers,
                elapsed,
                rows / elapsed,
                "same table" if digest == reference[count] else "TABLE DIFFERS",
            )
        )
        os.remove(table)

    with open(args.out, "a" if args.append else "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        if not args.append:
            version = subprocess.run(
                [args.samtools, "--version"], capture_output=True, text=True, check=False
            ).stdout.splitlines()[0]
            handle.write(
                "# machine: %s %s, %s cores; samtools: %s\n"
                % (platform.system(), platform.machine(), os.cpu_count(), version)
            )
            handle.write(
                "# before: samtools depth -a into pandas chunks, the path as of 2.1.11.\n"
                "# after: samtools depth into mw2depth, this change.\n"
                "# samtools_view_only, samtools_producer_only and mw2depth_only are the parts of\n"
                "# one BAM's pipeline, for what the stage is bound by.\n"
                "# same_table_as_before compares the md5 of the whole table with a serial run of\n"
                "# the old path over the same BAMs.\n"
            )
            writer.writeheader()
        writer.writerows(results)
    # The floor rows have no table, so only the timed tables are checked.
    differ = [r for r in results if r["md5"] and not r["same_table_as_before"]]
    print("\nwrote %s" % args.out)
    if differ:
        print("%d run(s) wrote a different table" % len(differ))
        return 1
    print("every run wrote the same table as the old path")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
