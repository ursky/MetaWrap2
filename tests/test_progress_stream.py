"""Progress reporting (metawrap2.progress) and the byte-counted line source (io.stream).

Covers the byte fraction at the end of plain, gzip and bzip2 files, one bar at a time, the
plain-line mode used for log files, and that the readers built on stream_file give the same output
as reading through smart_open.
"""

from __future__ import annotations

import bz2
import gzip
import io
import os
import pty
import random
import subprocess
import sys
import time
from typing import ClassVar

import pytest

from metawrap2 import progress, validate
from metawrap2.io import reads, seqio, stream
from metawrap2.io.seqio import iter_fasta, smart_open
from metawrap2.io.stream import stream_file
from metawrap2.scripts import sam_to_fastq, shorten_contig_names, skip_human_reads

# --- helpers ------------------------------------------------------------------------------------


class Recorder(progress._LineReporter):
    """A line reporter that keeps every instance, so a test can read its count and total."""

    made: ClassVar[list] = []

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        Recorder.made.append(self)


@pytest.fixture
def lines_mode(monkeypatch):
    """Progress on in plain-line mode, no size threshold, reporters recorded."""
    Recorder.made = []
    monkeypatch.setattr(progress, "mode", lambda: "lines")
    monkeypatch.setattr(progress, "MIN_STREAM_BYTES", 0)
    monkeypatch.setattr(progress, "_LineReporter", Recorder)
    yield Recorder.made
    for reporter in Recorder.made:
        _released(reporter)
    assert progress._active is None


def _fasta_text(records: int = 3000, seed: int = 1) -> str:
    rng = random.Random(seed)
    out = []
    for i in range(records):
        out.append(">contig_%d len=%d some description\n" % (i, i))
        seq = "".join(rng.choice("ACGTN") for _ in range(rng.randint(0, 400)))
        for start in range(0, len(seq), 60):
            out.append(seq[start : start + 60] + "\n")
    return "".join(out)


def _fastq_text(pairs: int = 2000, seed: int = 2) -> str:
    rng = random.Random(seed)
    out = []
    for i in range(pairs):
        for mate in (1, 2):
            seq = "".join(rng.choice("ACGT") for _ in range(100))
            out.append("@read%d/%d\n%s\n+\n%s\n" % (i, mate, seq, "I" * 100))
    return "".join(out)


def _write(path, text: str, compression: str) -> str:
    data = text.encode()
    if compression == "gzip":
        # Two members, as a concatenated download would have.
        half = len(data) // 2
        data = gzip.compress(data[:half]) + gzip.compress(data[half:])
    elif compression == "bzip2":
        data = bz2.compress(data)
    path.write_bytes(data)
    return str(path)


def _released(reporter, timeout: float = 5.0) -> bool:
    """Wait for a followed file's poll thread to end its bar."""
    deadline = time.monotonic() + timeout
    while not reporter.released and time.monotonic() < deadline:
        time.sleep(0.01)
    return reporter.released


def _reference_fasta(path: str):
    """iter_fasta as it read before stream_file, over smart_open."""
    header = None
    parts: list = []
    with smart_open(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(parts)
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header is not None:
        yield header, "".join(parts)


# --- byte counting ------------------------------------------------------------------------------


@pytest.mark.parametrize("compression", ["none", "gzip", "bzip2"])
def test_progress_reaches_the_file_size_exactly(tmp_path, lines_mode, compression):
    path = _write(tmp_path / "reads.fq", _fastq_text(), compression)
    with stream_file(path) as fh:
        lines = list(fh)
    assert "".join(lines) == _fastq_text()
    (reporter,) = lines_mode
    assert _released(reporter)
    size = os.path.getsize(path)
    assert reporter.total == size
    assert reporter.n == size
    assert progress._active is None


def test_progress_counts_the_compressed_bytes(tmp_path, lines_mode):
    """The total is the size on disk; no uncompressed size is estimated."""
    path = _write(tmp_path / "a.fa.gz", _fasta_text(), "gzip")
    list(iter_fasta(path))
    assert lines_mode[0].total == os.path.getsize(path) < len(_fasta_text())


def test_small_file_shows_nothing(tmp_path, monkeypatch, lines_mode):
    monkeypatch.setattr(progress, "MIN_STREAM_BYTES", 10**9)
    path = _write(tmp_path / "a.fa", _fasta_text(50), "none")
    list(iter_fasta(path))
    assert lines_mode == []


def test_regular_file_reads_through_the_plain_text_layer(tmp_path, lines_mode):
    """Nothing sits between the text layer and the file, so the line loop is open()'s."""
    path = _write(tmp_path / "a.fa", _fasta_text(200), "none")
    with stream_file(path) as fh:
        assert type(fh) is io.TextIOWrapper
        assert type(fh.buffer) is io.BufferedReader
        assert type(fh.buffer.raw) is io.FileIO
        list(fh)
    assert _released(lines_mode[0])


def test_pipe_updates_come_per_block_not_per_line(tmp_path, monkeypatch, lines_mode):
    source = tmp_path / "a.fa"
    source.write_text("".join(">c%d\n%s\n" % (i, "A" * 100) for i in range(40000)))
    fifo = tmp_path / "pipe"
    os.mkfifo(fifo)
    calls = []
    real = Recorder.update

    def counting(self, n=1):
        calls.append(n)
        real(self, n)

    monkeypatch.setattr(Recorder, "update", counting)
    writer = subprocess.Popen(["sh", "-c", 'cat "$1" > "$2"', "sh", str(source), str(fifo)])
    with stream_file(str(fifo)) as fh:
        n_lines = sum(1 for _ in fh)
    writer.wait()
    size = os.path.getsize(source)
    assert n_lines == 80000
    assert sum(calls) == size
    assert len(calls) <= size // stream.READ_BLOCK + 1


def test_closing_early_releases_the_bar(tmp_path, lines_mode):
    # About 2 MB compressed, more than one READ_BLOCK, so the first line does not read the whole
    # file and the poll thread cannot finish the bar before the check below.
    path = _write(tmp_path / "reads.fq.gz", _fastq_text(30000), "gzip")
    assert os.path.getsize(path) > 2 * stream.READ_BLOCK
    with stream_file(path) as fh:
        next(fh)
        assert progress._active is lines_mode[0]
    assert _released(lines_mode[0])
    assert progress._active is None


def test_next_file_takes_the_bar_at_once(tmp_path, lines_mode):
    """A file read to the end gives way to the next one without waiting for its poll."""
    first = _write(tmp_path / "1.fa", _fasta_text(100), "none")
    second = _write(tmp_path / "2.fa", _fasta_text(100, seed=3), "none")
    with stream_file(first) as fh:
        list(fh)
    with stream_file(second) as fh:
        list(fh)
    assert [r.desc for r in lines_mode] == ["reading 1.fa", "reading 2.fa"]
    assert lines_mode[0].n == os.path.getsize(first)


def test_missing_file_raises_at_the_call(tmp_path, lines_mode):
    with pytest.raises(FileNotFoundError):
        stream_file(str(tmp_path / "missing.fa"))
    assert progress._active is None and lines_mode == []


# --- readers keep their output ------------------------------------------------------------------


@pytest.mark.parametrize("compression", ["none", "gzip", "bzip2"])
@pytest.mark.parametrize("progress_on", [False, True])
def test_iter_fasta_output_unchanged(tmp_path, monkeypatch, compression, progress_on):
    if progress_on:
        monkeypatch.setattr(progress, "mode", lambda: "lines")
        monkeypatch.setattr(progress, "MIN_STREAM_BYTES", 0)
    text = _fasta_text() + ">empty\n>crlf here\r\nACGT\r\n\n>last no newline\nAC"
    path = _write(tmp_path / "a.fa", text, compression)
    assert list(iter_fasta(path)) == list(_reference_fasta(path))


@pytest.mark.parametrize("progress_on", [False, True])
def test_scripts_output_unchanged(tmp_path, monkeypatch, progress_on):
    if progress_on:
        monkeypatch.setattr(progress, "mode", lambda: "lines")
        monkeypatch.setattr(progress, "MIN_STREAM_BYTES", 0)
    fastq = _write(tmp_path / "r.fastq.gz", _fastq_text(500), "gzip")
    ids = tmp_path / "ids.txt"
    ids.write_text("".join("read%d\n" % i for i in range(0, 500, 3)))
    kept = io.StringIO()
    skip_human_reads.filter_reads(str(ids), fastq, kept)
    expected = []
    with smart_open(fastq, "rt") as fh:
        lines = fh.readlines()
    for i in range(0, len(lines), 4):
        if int(lines[i][5:].split("/")[0]) % 3:
            expected.extend(lines[i : i + 4])
    assert kept.getvalue() == "".join(expected)

    names = tmp_path / "n.fa"
    names.write_text(">a_b_c_d_e_f_g_h_long_name\nACGT\n>x_y\nGG\n")
    assert list(shorten_contig_names.shorten_lines(str(names))) == [
        ">a_b_c_d",
        "ACGT",
        ">x_y",
        "GG",
    ]

    sam = tmp_path / "a.sam"
    sam.write_text("@HD\tVN:1.6\nr1\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n")
    out = io.StringIO()
    sam_to_fastq.sam_to_fastq(str(sam), out)
    assert out.getvalue() == "@r1/1\nACGT\n+\nIIII\n"


@pytest.mark.parametrize("progress_on", [False, True])
def test_deinterleave_output_unchanged(tmp_path, monkeypatch, progress_on):
    if progress_on:
        monkeypatch.setattr(progress, "mode", lambda: "lines")
        monkeypatch.setattr(progress, "MIN_STREAM_BYTES", 0)
    path = _write(tmp_path / "il.fastq.bz2", _fastq_text(300), "bzip2")
    r1, r2 = tmp_path / "1.fq", tmp_path / "2.fq"
    assert reads.deinterleave(path, str(r1), str(r2)) == 300
    blocks = _fastq_text(300).splitlines(keepends=True)
    records = ["".join(blocks[i : i + 4]) for i in range(0, len(blocks), 4)]
    assert r1.read_text() == "".join(records[0::2])
    assert r2.read_text() == "".join(records[1::2])
    assert reads.looks_interleaved(path)


def test_stdin_matches_sys_stdin(tmp_path):
    """``-`` gives the lines sys.stdin would, compressed input included, with progress on."""
    text = "a\r\nb\rc\n" + _fastq_text(50)
    raw = tmp_path / "in.txt"
    raw.write_bytes(text.encode())
    gz = tmp_path / "in.gz"
    gz.write_bytes(gzip.compress(text.encode()))
    code = (
        "import sys; from metawrap2.io.stream import stream_file;"
        "sys.stdout.write(repr(list(stream_file('-'))))"
    )
    env = dict(os.environ, METAWRAP2_PROGRESS="1")
    env["PYTHONPATH"] = os.path.join(os.path.dirname(__file__), "..", "src")
    with open(raw, newline="\n") as fh:
        reference = fh.read()
    for source in (raw, gz):
        with open(source, "rb") as fh:
            result = subprocess.run(
                [sys.executable, "-c", code],
                stdin=fh,
                capture_output=True,
                text=True,
                env=env,
                check=False,
            )
        assert result.returncode == 0, result.stderr
        assert "".join(eval(result.stdout)) == reference
        assert "\r" not in result.stderr


def test_text_only_stdin_is_read_and_left_open(monkeypatch):
    fake = io.StringIO("r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n")
    monkeypatch.setattr(sys, "stdin", fake)
    out = io.StringIO()
    sam_to_fastq.sam_to_fastq("-", out, unmapped_only=True)
    assert out.getvalue() == "@r1\nACGT\n+\nIIII\n"
    assert not fake.closed


def test_named_pipe_is_read_without_losing_its_first_bytes(tmp_path, lines_mode):
    fifo = tmp_path / "pipe"
    os.mkfifo(fifo)
    payload = gzip.compress(_fastq_text(100).encode())
    writer = subprocess.Popen(
        ["sh", "-c", 'cat "$1" > "$2"', "sh", "-", str(fifo)], stdin=subprocess.PIPE
    )
    assert writer.stdin is not None
    writer.stdin.write(payload)
    writer.stdin.close()
    with stream_file(str(fifo), total_hint=len(payload)) as fh:
        lines = list(fh)
    writer.wait()
    assert "".join(lines) == _fastq_text(100)
    (reporter,) = lines_mode
    assert reporter.total == len(payload) and reporter.n == len(payload)


def test_scan_lines_counts_what_pigz_has_read(tmp_path, monkeypatch, lines_mode):
    """pigz reads the file as stdin, sharing its offset, so progress reaches the size."""
    path = tmp_path / "reads.fastq.gz"
    path.write_text(_fastq_text(2000))
    fake = tmp_path / "pigz"
    fake.write_text("#!/bin/sh\nexec cat\n")
    fake.chmod(0o755)
    monkeypatch.setattr(validate.shutil, "which", lambda _name: str(fake))
    monkeypatch.setattr(validate, "detect_compression", lambda _p: "gzip")
    first, count, ends = validate._scan_lines(str(path))
    assert (first, count, ends) == ("@read0/1", 16000, True)
    (reporter,) = lines_mode
    assert reporter.n == reporter.total == os.path.getsize(path)


# --- one bar at a time --------------------------------------------------------------------------


def test_nested_bars_and_counters_are_silent(tmp_path, lines_mode):
    path = _write(tmp_path / "a.fa", _fasta_text(20), "none")
    seen = []
    for genome in progress.bar(["g1", "g2", "g3"], desc="genomes", unit=" genome"):
        seen.append(len(list(iter_fasta(path))))
        assert list(progress.bar([1, 2], desc="inner")) == [1, 2]
        with progress.counter("inner counter", total=10) as inner:
            assert inner is progress._NULL
            inner.update(5)
            inner.set_total(20)
        assert genome
    assert seen == [20, 20, 20]
    (outer,) = lines_mode
    assert outer.desc == "genomes" and outer.n == 3 and outer.total == 3
    # Released at the end, so the next bar draws.
    list(progress.bar([1, 2], desc="next"))
    assert [r.desc for r in lines_mode] == ["genomes", "next"]


def test_a_bar_left_early_is_released(lines_mode):
    for _item in progress.bar(range(10), desc="first"):
        break
    assert progress._active is None
    with pytest.raises(RuntimeError), progress.counter("failing"):
        raise RuntimeError("boom")
    assert progress._active is None


def test_off_returns_the_items_and_a_null_counter(monkeypatch):
    monkeypatch.setenv("METAWRAP2_PROGRESS", "0")
    assert list(progress.bar(iter([1, 2, 3]), desc="x")) == [1, 2, 3]
    with progress.counter("x", total=3) as count:
        assert count is progress._NULL
        count.update()


# --- output mode --------------------------------------------------------------------------------


def test_mode_follows_stderr(tmp_path, monkeypatch):
    monkeypatch.delenv("METAWRAP2_PROGRESS", raising=False)
    with open(tmp_path / "log", "w") as log:
        monkeypatch.setattr(sys, "stderr", log)
        assert progress.mode() == "lines"
    read_end, write_end = os.pipe()
    with os.fdopen(write_end, "w") as pipe:
        monkeypatch.setattr(sys, "stderr", pipe)
        assert progress.mode() == "off"
        monkeypatch.setenv("METAWRAP2_PROGRESS", "1")
        assert progress.mode() == "lines"
    os.close(read_end)
    leader, follower = pty.openpty()
    with os.fdopen(follower, "w") as terminal:
        monkeypatch.setattr(sys, "stderr", terminal)
        assert progress.mode() == ("bar" if progress._tqdm is not None else "lines")
        monkeypatch.setenv("METAWRAP2_PROGRESS", "0")
        assert progress.mode() == "off"
    os.close(leader)


class FakeClock:
    def __init__(self) -> None:
        self.now = 100.0

    def monotonic(self) -> float:
        return self.now


@pytest.mark.parametrize("total", [1000, None])
def test_plain_lines_are_bounded_and_have_no_carriage_returns(tmp_path, monkeypatch, total):
    clock = FakeClock()
    monkeypatch.setattr(progress, "time", clock)
    monkeypatch.delenv("METAWRAP2_PROGRESS", raising=False)
    log_path = tmp_path / "run.log"
    with open(log_path, "w") as log:
        monkeypatch.setattr(sys, "stderr", log)
        for _ in progress.bar(iter(range(1000)), desc="binning: depth table", total=total):
            clock.now += 0.5  # 500 s of work
    text = log_path.read_text()
    assert "\r" not in text
    lines = text.splitlines()
    elapsed = 500
    if total:
        # The first line after the delay, at most one per 5% step or per 60 s, and the final one.
        assert 20 <= len(lines) <= 1 + 100 // progress.LINE_STEP_PERCENT + elapsed // 60 + 1
        assert lines[0].startswith("binning: depth table 0% (4 of 1,000)")
        assert "ETA" in lines[1]
        assert "% (500 of 1,000), ETA 4 min" in "\n".join(lines)
    else:
        assert 2 <= len(lines) <= 1 + elapsed // 60 + 1
        assert lines[0] == "binning: depth table 4, 2.0 items/s"
    assert lines[-1] == "binning: depth table done, 1,000 in 8 min"


def test_plain_line_for_bytes(monkeypatch):
    clock = FakeClock()
    reporter = progress._LineReporter(
        "binning: depth table", 2.9e9, "B", True, clock=clock.monotonic
    )
    reporter.n = 1.2e9
    clock.now += 600
    assert reporter.line(clock.now) == "binning: depth table 41% (1.2 of 2.9 GB), ETA 14 min"


def test_quick_work_prints_nothing(tmp_path, monkeypatch):
    monkeypatch.delenv("METAWRAP2_PROGRESS", raising=False)
    log_path = tmp_path / "run.log"
    with open(log_path, "w") as log:
        monkeypatch.setattr(sys, "stderr", log)
        assert sum(progress.bar(range(100000), desc="fast")) == sum(range(100000))
    assert log_path.read_text() == ""


def test_write_goes_to_stderr(capsys):
    progress.write("hello\n")
    assert capsys.readouterr().err == "hello\n"


# --- overhead -----------------------------------------------------------------------------------


def test_counted_stream_overhead_is_small(tmp_path, monkeypatch):
    """Reading with progress on costs little more than reading quietly.

    The bound is loose so the test is stable on a loaded machine; the measured overhead on a
    1-2 GB file is given in the release notes.
    """
    path = _write(tmp_path / "reads.fq", _fastq_text(20000), "none")
    monkeypatch.setattr(progress, "mode", lambda: "lines")
    monkeypatch.setattr(progress, "MIN_STREAM_BYTES", 0)

    def best(quiet: bool) -> float:
        times = []
        for _ in range(3):
            start = time.perf_counter()
            with stream_file(path, quiet=quiet) as fh:
                for _line in fh:
                    pass
            times.append(time.perf_counter() - start)
        return min(times)

    assert best(False) <= 1.5 * best(True) + 0.05


def test_seqio_exports_stream_file():
    assert seqio.stream_file is stream_file
