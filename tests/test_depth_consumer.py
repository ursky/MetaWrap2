"""The depth table is the same whether `mw2depth` or pandas folds the pileup.

The stage was four fifths consumer: `samtools view | samtools depth` writes 19.5M rows a second
and the pandas reader took them at 3.9M, so the vendored Rust consumer at ``src/metawrap2/mw2depth``
replaces that reader. The table feeds every binner's differential-coverage signal, so the thing
worth testing is not that the new path is faster but that it computes the same numbers: these tests
run the same BAMs through both consumers and compare the written tables byte for byte.

They drive the real pipeline with a fake `samtools` so no aligner, BAM or htslib is needed. The
fake's `view` stage passes the BAM path through to its `depth` stage, which is how each sample's
rows differ, as they would from real alignments.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys

import numpy as np
import pytest

from metawrap2 import depth

#: The fake catalogue: one contig long enough to trim, one too short to trim, and one no sample
#: covers. EDGE is small so a 100 bp contig still has an interior.
CONTIGS = [("c_long", 100), ("c_short", 12), ("c_empty", 100)]
EDGE = 5

FAKE_SAMTOOLS = '''\
"""A samtools that needs no BAM: `view -H` writes the header, `view` passes the BAM path on to
`depth`, and `depth` writes rows keyed on that path so each sample differs."""
import sys

CONTIGS = %r
args = sys.argv[1:]
if args[0] == "view" and "-H" in args:
    for name, length in CONTIGS:
        print("@SQ\\tSN:%%s\\tLN:%%d" %% (name, length))
elif args[0] == "view":
    # The last argument is the BAM. Writing it on stdout is how the depth stage below, which is
    # given "-", knows which sample it is piling up.
    sys.stdout.write(args[-1] + "\\n")
elif args[0] == "depth":
    bam = sys.stdin.read().strip()
    seed = sum(bam.encode()) %% 5
    rows = []
    for name, length in CONTIGS:
        if name == "c_empty":
            # A reference with no reads emits nothing, with -a or without it.
            continue
        for pos in range(1, length + 1):
            rows.append("%%s\\t%%d\\t%%d" %% (name, pos, (seed + pos) %% 7))
    # A contig the table does not measure: below --min-contig-len, or a BAM aligned elsewhere.
    rows.append("c_unmeasured\\t1\\t9")
    sys.stdout.write("\\n".join(rows) + "\\n")
else:
    sys.exit("fake samtools: no %%s subcommand" %% args[0])
''' % (CONTIGS,)


@pytest.fixture(scope="session")
def mw2depth() -> str:
    """The consumer, compiled from the vendored crate as `install-env` compiles it.

    A missing Rust toolchain skips, because a contributor without one still gets a green suite from
    the pandas path. A toolchain that cannot build the crate fails: `mw2norm` shipped three
    releases unbuildable behind a green suite (releases/2.1.11.md), and the way that stays true is
    for nothing here to treat a failed build as an absence.
    """
    if shutil.which("cargo") is None:
        pytest.skip("no cargo on PATH, so the vendored consumer cannot be built here")
    built = os.path.join(depth.MW2DEPTH_SRC, "target", "release", depth.MW2DEPTH)
    done = subprocess.run(
        ["cargo", "build", "--release", "--offline"],
        cwd=depth.MW2DEPTH_SRC,
        capture_output=True,
        text=True,
        check=False,
    )
    assert done.returncode == 0, "the vendored crate has to build offline:\n%s%s" % (
        done.stdout,
        done.stderr,
    )
    assert os.access(built, os.X_OK), "%s was not produced" % built
    return built


@pytest.fixture
def fake_samtools(tmp_path, monkeypatch):
    """Point the stage at the fake samtools and return nothing it has to know about."""
    script = tmp_path / "fake_samtools.py"
    script.write_text(FAKE_SAMTOOLS)
    monkeypatch.setattr(depth, "_samtools", lambda env: [sys.executable, str(script)])


def _table(path, bams, consumer, monkeypatch, **kwargs) -> str:
    monkeypatch.setattr(depth, "fast_consumer", lambda env=None: consumer)
    depth.write_depth_table(
        bams,
        str(path),
        samples=[os.path.basename(b) for b in bams],
        edge_bases=EDGE,
        **kwargs,
    )
    return path.read_text()


def test_the_two_consumers_write_the_same_table_for_one_bam(
    mw2depth, fake_samtools, tmp_path, monkeypatch
):
    fast = _table(tmp_path / "fast.txt", ["s1.bam"], mw2depth, monkeypatch)
    slow = _table(tmp_path / "slow.txt", ["s1.bam"], None, monkeypatch)
    assert fast == slow
    # And the table is about the contigs, not empty: a pair of consumers that both measure nothing
    # would also agree.
    assert "c_long" in fast and float(fast.splitlines()[1].split("\t")[3]) > 0


def test_the_two_consumers_write_the_same_table_for_several_bams(
    mw2depth, fake_samtools, tmp_path, monkeypatch
):
    bams = ["s1.bam", "s2.bam", "s3.bam", "s4.bam"]
    fast = _table(tmp_path / "fast.txt", bams, mw2depth, monkeypatch, threads=16)
    slow = _table(tmp_path / "slow.txt", bams, None, monkeypatch, threads=16)
    assert fast == slow
    header = fast.splitlines()[0].split("\t")
    assert header[3::2] == bams, "every sample has its own mean column, in the order given"


def test_the_parallel_path_and_the_serial_path_agree_on_several_bams(
    mw2depth, fake_samtools, tmp_path, monkeypatch
):
    """Several BAMs at once must give the table one at a time gives.

    Each worker writes only its own column, and with the consumer in another process there is no
    shared state left to get wrong, which is exactly the claim that needs a test.
    """
    bams = ["s1.bam", "s2.bam", "s3.bam", "s4.bam", "s5.bam"]
    monkeypatch.setattr(depth, "fast_consumer", lambda env=None: mw2depth)
    assert depth.depth_workers(len(bams), 16, fast=True) > 1
    assert depth.depth_workers(len(bams), 1, fast=True) == 1
    parallel = _table(tmp_path / "parallel.txt", bams, mw2depth, monkeypatch, threads=16)
    serial = _table(tmp_path / "serial.txt", bams, mw2depth, monkeypatch, threads=1)
    assert parallel == serial


def test_a_contig_below_the_minimum_length_is_dropped_by_both_consumers(
    mw2depth, fake_samtools, tmp_path, monkeypatch
):
    """A contig the table does not measure must not reach a row of it.

    The pandas path drops a row whose contig has no index entry; `mw2depth` is given only the
    contigs that have one, so it drops the same rows.
    """
    fast = _table(tmp_path / "fast.txt", ["s1.bam"], mw2depth, monkeypatch, min_contig_len=50)
    slow = _table(tmp_path / "slow.txt", ["s1.bam"], None, monkeypatch, min_contig_len=50)
    assert fast == slow
    assert "c_short" not in fast and "c_unmeasured" not in fast
    assert "c_long" in fast


def test_a_minimum_length_that_excludes_every_contig_writes_the_same_empty_table(
    mw2depth, fake_samtools, tmp_path, monkeypatch
):
    """Both consumers write a table with no rows, rather than one of them failing.

    Not reachable from the command line, where the minimum is 1, but it is the API's edge and the
    two paths have to agree at it or the fast one is not a drop-in.
    """
    fast = _table(tmp_path / "fast.txt", ["s1.bam"], mw2depth, monkeypatch, min_contig_len=10**9)
    slow = _table(tmp_path / "slow.txt", ["s1.bam"], None, monkeypatch, min_contig_len=10**9)
    assert fast == slow
    assert len(fast.splitlines()) == 1, "a header and no rows"


def test_a_row_of_depth_zero_changes_no_value(mw2depth, tmp_path, monkeypatch):
    """Which is why `samtools depth` is no longer asked for -a.

    The divisor is the trimmed length from the header, so a position with no reads is counted
    whether or not a row arrives for it. Both consumers see the same stream with and without those
    rows.
    """
    for consumer in (mw2depth, None):
        tables = []
        for rows, name in (("all", "with_zeros"), ("nonzero", "without_zeros")):
            script = tmp_path / ("samtools_%s.py" % rows)
            script.write_text(
                "import sys\n"
                "args = sys.argv[1:]\n"
                "if args[0] == 'view' and '-H' in args:\n"
                "    print('@SQ\\tSN:c1\\tLN:20')\n"
                "elif args[0] == 'depth':\n"
                "    for pos in range(1, 21):\n"
                "        d = pos %% 3\n"
                "        if d or %r == 'all':\n"
                "            sys.stdout.write('c1\\t%%d\\t%%d\\n' %% (pos, d))\n" % rows
            )
            monkeypatch.setattr(depth, "_samtools", lambda env, s=script: [sys.executable, str(s)])
            monkeypatch.setattr(depth, "fast_consumer", lambda env=None, c=consumer: c)
            out = tmp_path / ("%s_%s.txt" % (name, consumer is not None))
            depth.write_depth_table(["s1.bam"], str(out), edge_bases=EDGE)
            tables.append(out.read_text())
        assert tables[0] == tables[1]


def test_the_pileup_is_not_asked_for_every_position(fake_samtools, tmp_path, monkeypatch):
    """-a only fills in the zero-depth positions, which now change nothing."""
    seen = []
    real = subprocess.Popen

    def record(argv, **kwargs):
        seen.append(argv)
        return real(argv, **kwargs)

    monkeypatch.setattr(depth, "fast_consumer", lambda env=None: None)
    monkeypatch.setattr(subprocess, "Popen", record)
    depth.write_depth_table(["s1.bam"], str(tmp_path / "d.txt"), edge_bases=EDGE)
    depth_argv = [argv for argv in seen if "depth" in argv]
    assert depth_argv, "the pileup has to run"
    assert "-a" not in depth_argv[0]


def test_a_consumer_that_refuses_the_stream_is_the_stage_the_error_names(
    fake_samtools, tmp_path, monkeypatch
):
    """Not samtools, which only lost the pipe it was writing into.

    A stage that exits takes down the ones feeding it, so the upstream exit statuses say nothing
    about the cause and naming them sends a reader to the wrong tool.
    """
    refuses = tmp_path / "refuses"
    refuses.write_text(
        "#!%s\nimport sys\nsys.stderr.write('mw2depth: not a samtools depth row\\n')\n"
        "sys.exit(2)\n" % sys.executable
    )
    refuses.chmod(0o755)
    monkeypatch.setattr(depth, "fast_consumer", lambda env=None: str(refuses))
    with pytest.raises(RuntimeError) as problem:
        depth.write_depth_table(["s1.bam"], str(tmp_path / "d.txt"), edge_bases=EDGE)
    assert "mw2depth failed on s1.bam" in str(problem.value)
    assert "samtools view failed" not in str(problem.value)


def test_a_truncated_answer_from_the_consumer_is_refused(tmp_path):
    """Half a blob of sums must not be folded into a table as if it were the whole thing."""
    total, total_sq = np.zeros((3, 1)), np.zeros((3, 1))
    blob = depth.SUMS_MAGIC + (2).to_bytes(8, "little") + b"\0" * 32
    with pytest.raises(RuntimeError) as problem:
        depth._fold_sums(blob, 0, total, total_sq, "s1.bam")
    assert "one pair of sums per contig" in str(problem.value)
    with pytest.raises(RuntimeError):
        depth._fold_sums(b"not mw2depth output", 0, total, total_sq, "s1.bam")


def test_a_chatty_samtools_does_not_deadlock_the_fast_path(mw2depth, tmp_path, monkeypatch):
    """Every stage's stderr is drained in its own thread, including the consumer's.

    The pandas path had this covered for two stages. A third stage is a third pipe that fills at
    64 KiB and blocks the writer, and the row stream is being read at the time.
    """
    script = tmp_path / "noisy_samtools.py"
    script.write_text(
        "import sys\n"
        "args = sys.argv[1:]\n"
        "if args[0] == 'view' and '-H' in args:\n"
        "    print('@SQ\\tSN:c1\\tLN:100')\n"
        "    sys.exit(0)\n"
        "sys.stderr.write(('[%s] a warning about a read\\n' % args[0]) * 4000)\n"
        "if args[0] == 'depth':\n"
        "    for pos in range(1, 101):\n"
        "        sys.stdout.write('c1\\t%d\\t3\\n' % pos)\n"
    )
    monkeypatch.setattr(depth, "_samtools", lambda env: [sys.executable, str(script)])
    monkeypatch.setattr(depth, "fast_consumer", lambda env=None: mw2depth)
    total, total_sq = np.zeros((1, 1)), np.zeros((1, 1))
    depth._accumulate_bam("s.bam", 0, {"c1": 100}, {"c1": 0}, 0, 90.0, 0, 1, None, total, total_sq)
    assert total[0, 0] == 300.0


def test_more_bams_run_at_once_once_the_consumer_is_not_a_whole_core(tmp_path):
    """The fast path's share per BAM is smaller, so the same budget measures more at a time."""
    assert depth.depth_workers(8, 16, fast=True) == 8
    assert depth.depth_workers(8, 16, fast=False) == 4
    # Still bounded by the number of BAMs, by MAX_DEPTH_WORKERS and by a budget too small to split.
    assert depth.depth_workers(50, 128, fast=True) == depth.MAX_DEPTH_WORKERS
    assert depth.depth_workers(1, 128, fast=True) == 1
    assert depth.depth_workers(36, 2, fast=True) == 1


def test_the_memory_budget_bounds_how_many_pandas_workers_run():
    """Each pandas worker holds about a gigabyte of rows, so -m has to bound them.

    Sixteen workers was 16 GB whatever the run was given. `mw2depth` holds two sums per contig, so
    the fast path is not bounded by this.
    """
    assert depth.depth_workers(16, 64, memory_gb=4) == 2
    assert depth.depth_workers(16, 64, memory_gb=1) == 1
    assert depth.depth_workers(16, 64, memory_gb=256) == depth.MAX_DEPTH_WORKERS
    assert depth.depth_workers(16, 64, memory_gb=4, fast=True) == depth.MAX_DEPTH_WORKERS
    # No budget leaves the thread count as the only bound, as it was before.
    assert depth.depth_workers(16, 64) == depth.MAX_DEPTH_WORKERS


def test_the_consumer_is_not_looked_for_in_a_conda_env_a_run_does_not_use(monkeypatch):
    """Asking conda where its envs are costs seconds of subprocesses, for a run that has none."""
    asked = []
    monkeypatch.setattr(depth, "env_prefix", lambda env: asked.append(env))
    monkeypatch.delenv(depth.MW2DEPTH_ENV_VAR, raising=False)
    depth.fast_consumer.cache_clear()
    try:
        depth.fast_consumer(None)
        assert asked == []
        depth.fast_consumer("metawrap2-bins")
        assert asked == [depth.MW2DEPTH_ENV]
    finally:
        depth.fast_consumer.cache_clear()


def test_an_unusable_override_is_reported_rather_than_run_slowly(monkeypatch, tmp_path):
    monkeypatch.setenv(depth.MW2DEPTH_ENV_VAR, str(tmp_path / "not_built"))
    depth.fast_consumer.cache_clear()
    try:
        with pytest.raises(RuntimeError) as problem:
            depth.fast_consumer(None)
        assert depth.MW2DEPTH_ENV_VAR in str(problem.value)
        monkeypatch.setenv(depth.MW2DEPTH_ENV_VAR, "")
        depth.fast_consumer.cache_clear()
        assert depth.fast_consumer(None) is None
    finally:
        depth.fast_consumer.cache_clear()


def test_the_pandas_path_keeps_contigs_named_like_missing_values(tmp_path, monkeypatch):
    """A contig called NA, nan, null or None keeps its depth on the pandas path.

    pandas read those names as NaN by default, so the contig dropped out of the index and was
    written with depth 0 in every sample, while mw2depth measured it.
    """
    names = [("NA", 100), ("nan", 100), ("null", 100), ("None", 100)]
    script = tmp_path / "fake_samtools_na.py"
    script.write_text(FAKE_SAMTOOLS.replace(repr(CONTIGS), repr(names)))
    monkeypatch.setattr(depth, "_samtools", lambda env: [sys.executable, str(script)])
    table = _table(tmp_path / "slow.txt", ["s1.bam"], None, monkeypatch)
    rows = {line.split("\t")[0]: line.split("\t") for line in table.splitlines()[1:]}
    assert sorted(rows) == ["NA", "None", "nan", "null"]
    for name, cells in rows.items():
        assert float(cells[3]) > 0, name
    _samples, frame = depth.read_depth_table(str(tmp_path / "slow.txt"))
    assert sorted(frame.iloc[:, 0]) == ["NA", "None", "nan", "null"]
