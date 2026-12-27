"""Progress reporting for MetaWrap2's own long-running work.

External tools print their own progress. This module covers the work MetaWrap2 does itself:
streaming large FASTA/FASTQ/SAM files, filtering reads, and per-item loops over genomes, bins or
samples.

Entry points:

* :func:`bar` wraps an iterable and counts its items;
* :func:`counter` is a context manager for work that is not a simple iteration (a loop over an
  external tool, a stage of a module). It returns an object with ``update(n=1)`` and
  ``set_total(total)``. :func:`start` is the same without the ``with`` block;
* :func:`follow` polls a position from a background thread, for work whose loop should carry no
  progress code at all. :func:`metawrap2.io.stream.stream_file` uses it to follow the offset of a
  file being read.

Rules shared by all of them:

* **One bar at a time per process.** The first bar or counter to start becomes the active one.
  Any bar or counter started while it runs is silent: :func:`bar` yields the bare items and
  :func:`counter` returns a no-op. A loop over genomes therefore shows one bar, and the FASTA reads
  inside it show nothing. Workers started by :mod:`multiprocessing` never draw.
* **Delay.** Nothing is shown until the work has run for :data:`DELAY_SECONDS`, so quick steps
  print nothing. File streams also stay quiet below :data:`MIN_STREAM_BYTES`. A loop over a
  single item shows nothing either, which leaves the bar to the work inside that item.
* **Stable ETA.** The rate is the overall average since the start (tqdm ``smoothing=0``), so the
  ETA does not jump with a slow or fast chunk.

Output mode, decided when a bar starts:

* stderr is a terminal: a tqdm bar redrawn in place (plain lines if tqdm is not installed);
* stderr is a regular file (Slurm ``--error`` file, ``nohup``, ``2> log``): one plain line every
  5% of the work or every 60 s, whichever comes first, plus a final line, for example
  ``binning: depth table 42% (1.2 of 2.9 GB), ETA 14 min``. No carriage returns, so the log stays
  readable with ``less`` or ``grep``;
* anything else (a pipe, ``/dev/null``, a CI runner): off.

Pipes are off by default because a pipe usually feeds another program, such as a CI log
collector or the MetaWrap2 runner that streams a tool's stderr to the screen, and that program
decides what to show. ``METAWRAP2_PROGRESS=1`` turns progress on for any stderr (plain lines
unless it is a terminal), and ``METAWRAP2_PROGRESS=0`` turns it off everywhere. The test suite
sets ``METAWRAP2_PROGRESS=0`` in ``tests/conftest.py``, because pytest captures stderr into a
temporary regular file.

Bars go to stderr, because several modules redirect a command's stdout into a data file. Other
output to the terminal while a bar is drawn goes through :func:`write`; the console log handler
and the runner's echo of tool output do this (see :func:`drawing`).
"""

from __future__ import annotations

import math
import multiprocessing
import os
import re
import sys
import threading
import time
from contextlib import contextmanager
from typing import Any, Callable, Iterable, Iterator, Optional, Tuple, TypeVar

try:
    from tqdm.auto import tqdm as _tqdm
except ImportError:  # pragma: no cover - optional dependency
    _tqdm = None

__all__ = [
    "DELAY_SECONDS",
    "LINE_INTERVAL_SECONDS",
    "LINE_STEP_PERCENT",
    "MIN_STREAM_BYTES",
    "bar",
    "busy",
    "counter",
    "drawing",
    "enabled",
    "follow",
    "is_progress_line",
    "mode",
    "start",
    "write",
]

T = TypeVar("T")

#: Environment variable that forces progress on (``1``) or off (``0``).
ENV_VAR = "METAWRAP2_PROGRESS"

#: Seconds of work before anything is shown.
DELAY_SECONDS = 2.0

#: Files smaller than this are streamed without progress (bytes on disk, compressed size for a
#: compressed file).
MIN_STREAM_BYTES = 50_000_000

#: In plain-line mode, a line is written at every multiple of this percentage...
LINE_STEP_PERCENT = 5

#: ...or after this many seconds without one, whichever comes first.
LINE_INTERVAL_SECONDS = 60.0

#: How often a :func:`follow` counter reads its position.
POLL_SECONDS = 0.2

_TRUE = ("1", "true", "yes", "on")

#: Guards the active reporter. Reentrant, because a followed counter's poll can release it while
#: the lock is held (see :func:`follow`).
_lock = threading.RLock()
_active: Optional[_Reporter] = None
_watch: Optional[_Watch] = None


def _isatty(stream: Any) -> bool:
    try:
        return bool(stream.isatty())
    except (AttributeError, ValueError, OSError):
        return False


def _is_regular_file(stream: Any) -> bool:
    try:
        import stat

        return stat.S_ISREG(os.fstat(stream.fileno()).st_mode)
    except (AttributeError, ValueError, OSError):
        return False


def _in_worker_process() -> bool:
    return multiprocessing.parent_process() is not None


def mode() -> str:
    """How progress would be shown now: ``"bar"``, ``"lines"`` or ``"off"``.

    A caller starting a MetaWrap2 script as a child process can pass
    ``METAWRAP2_PROGRESS=1`` when this is not ``"off"``, so the child reports in plain lines
    through the pipe.
    """
    if _in_worker_process():
        return "off"
    stream = sys.stderr
    tty = _isatty(stream)
    override = os.environ.get(ENV_VAR)
    if override is not None and override.strip() != "":
        if override.strip().lower() not in _TRUE:
            return "off"
        return "bar" if tty and _tqdm is not None else "lines"
    if tty:
        return "bar" if _tqdm is not None else "lines"
    if _is_regular_file(stream):
        return "lines"
    return "off"


def enabled() -> bool:
    """True if progress would be shown now (see :func:`mode`)."""
    return mode() != "off"


# --- formatting for plain-line mode ------------------------------------------------------------

_PREFIXES = ("", "k", "M", "G", "T", "P")

#: Unit symbols that take an SI prefix directly (``GB``, ``Mbp``) instead of a plural.
_SYMBOLS = ("B", "bp")


def _magnitude(reference: float) -> int:
    index = 0
    value = abs(reference)
    while value >= 1000 and index < len(_PREFIXES) - 1:
        value /= 1000
        index += 1
    return index


def _scaled(value: float, index: int) -> str:
    if index == 0:
        return "%d" % value
    return "%.1f" % (value / 1000**index)


def _unit_word(unit: str, amount: float) -> str:
    """``" genome"`` -> ``"genomes"`` for an amount other than one; ``"it"`` -> ``""``."""
    word = unit.strip()
    if word == "it":
        return ""
    if word.isalpha() and len(word) > 1 and not word.endswith("s") and amount != 1:
        return word + "s"
    return word


def _amount(value: float, unit: str, unit_scale: bool, total: Optional[float] = None) -> str:
    """``"1.2 of 2.9 GB"``, ``"5 of 12 genomes"``, or ``"1,234 reads"`` without a total."""
    reference = total if total else value
    if unit_scale:
        index = _magnitude(reference)
        prefix = _PREFIXES[index]
        word = unit.strip()
        if word in _SYMBOLS:
            suffix = " %s%s" % (prefix, word)
        else:
            word = _unit_word(unit, reference)
            suffix = "%s%s" % (prefix, " " + word if word else "")
        if total:
            return "%s of %s%s" % (_scaled(value, index), _scaled(total, index), suffix)
        return "%s%s" % (_scaled(value, index), suffix)
    word = _unit_word(unit, reference)
    tail = " " + word if word else ""
    if total:
        return "%s of %s%s" % (format(int(value), ","), format(int(total), ","), tail)
    return "%s%s" % (format(int(value), ","), tail)


def _rate(per_second: float, unit: str) -> str:
    """``"45.3 MB/s"``, ``"12.0k pairs/s"``, ``"0.4 genomes/s"``."""
    word = unit.strip()
    index = _magnitude(per_second)
    value = per_second / 1000**index
    if word in _SYMBOLS:
        return "%.1f %s%s/s" % (value, _PREFIXES[index], word)
    word = "items" if word == "it" else _unit_word(unit, 2)
    return "%.1f%s %s/s" % (value, _PREFIXES[index], word)


def _duration(seconds: float) -> str:
    seconds = max(0.0, seconds)
    if seconds < 90:
        return "%d s" % round(seconds)
    minutes = round(seconds / 60)
    if minutes < 90:
        return "%d min" % minutes
    return "%d h %02d min" % (minutes // 60, minutes % 60)


# --- reporters ---------------------------------------------------------------------------------


class _Reporter:
    """Interface of the active bar: ``update``, ``set_total``, ``close``, ``write``."""

    released = False

    def update(self, n: float = 1) -> None:  # pragma: no cover - interface
        raise NotImplementedError

    def set_total(self, total: Optional[float]) -> None:  # pragma: no cover - interface
        raise NotImplementedError

    def close(self, complete: bool) -> None:  # pragma: no cover - interface
        raise NotImplementedError

    def write(self, message: str) -> None:
        sys.stderr.write(message.rstrip("\n") + "\n")


class _NullCounter:
    """What :func:`counter` and :func:`start` return when progress is off or another bar is
    active."""

    active = False

    def update(self, n: float = 1) -> None:
        pass

    def set_total(self, total: Optional[float]) -> None:
        pass

    def close(self, complete: bool = True) -> None:
        pass


class _Counter:
    """The active counter returned by :func:`start` and :func:`counter`."""

    active = True

    def __init__(self, reporter: _Reporter) -> None:
        self._reporter: Optional[_Reporter] = reporter

    def update(self, n: float = 1) -> None:
        reporter = self._reporter
        if reporter is not None and not reporter.released:
            reporter.update(n)

    def set_total(self, total: Optional[float]) -> None:
        reporter = self._reporter
        if reporter is not None and not reporter.released:
            reporter.set_total(total)

    def close(self, complete: bool = True) -> None:
        reporter, self._reporter = self._reporter, None
        if reporter is not None:
            _release(reporter, complete)


_NULL = _NullCounter()


class _TTYReporter(_Reporter):
    """A tqdm bar redrawn in place, for a terminal."""

    def __init__(
        self, desc: str, total: Optional[float], unit: str, unit_scale: bool, leave: bool
    ) -> None:
        assert _tqdm is not None
        self._bar = _tqdm(
            total=total,
            desc=desc,
            unit=unit,
            unit_scale=unit_scale,
            leave=leave,
            file=sys.stderr,
            dynamic_ncols=True,
            smoothing=0,
            delay=DELAY_SECONDS,
        )

    def update(self, n: float = 1) -> None:
        self._bar.update(n)

    def set_total(self, total: Optional[float]) -> None:
        self._bar.total = total
        # Redraw only a bar already on screen; before the delay it stays hidden.
        if self._bar.last_print_t >= self._bar.start_t + DELAY_SECONDS:
            self._bar.refresh()

    def close(self, complete: bool) -> None:
        self._bar.close()

    def write(self, message: str) -> None:
        assert _tqdm is not None
        _tqdm.write(message.rstrip("\n"), file=sys.stderr)


class _LineReporter(_Reporter):
    """Plain progress lines for a log file: at every 5% step or 60 s, and once at the end."""

    def __init__(
        self,
        desc: str,
        total: Optional[float],
        unit: str,
        unit_scale: bool,
        clock: Optional[Callable[[], float]] = None,
    ) -> None:
        self.desc = desc
        self.unit = unit
        self.unit_scale = unit_scale
        self.total: Optional[float] = total or None
        self.n: float = 0
        self.lines = 0
        self._clock = clock or time.monotonic
        self._start = self._clock()
        self._next_time = self._start + DELAY_SECONDS
        # No step-based line before the delay has passed.
        self._next_n = math.inf

    def update(self, n: float = 1) -> None:
        self.n += n
        now = self._clock()
        if now < self._next_time and self.n < self._next_n:
            return
        self._emit(now)

    def set_total(self, total: Optional[float]) -> None:
        self.total = total or None
        if self.lines:
            self._next_n = self._step_after(self.n)

    def _step_after(self, n: float) -> float:
        if not self.total:
            return math.inf
        step = self.total * LINE_STEP_PERCENT / 100.0
        return (math.floor(n / step) + 1) * step

    def line(self, now: float) -> str:
        elapsed = now - self._start
        if self.total:
            fraction = min(1.0, self.n / self.total)
            text = "%s %d%% (%s)" % (
                self.desc,
                int(fraction * 100),
                _amount(self.n, self.unit, self.unit_scale, self.total),
            )
            if self.n > 0 and fraction < 1:
                text += ", ETA %s" % _duration(elapsed / self.n * (self.total - self.n))
            return text
        text = "%s %s" % (self.desc, _amount(self.n, self.unit, self.unit_scale))
        if elapsed > 0:
            text += ", %s" % _rate(self.n / elapsed, self.unit)
        return text

    def _emit(self, now: float) -> None:
        # The final line comes from close(), so a finished count does not print twice.
        if not (self.total and self.n >= self.total):
            sys.stderr.write(self.line(now) + "\n")
            sys.stderr.flush()
            self.lines += 1
        self._next_time = now + LINE_INTERVAL_SECONDS
        self._next_n = self._step_after(self.n)

    def close(self, complete: bool) -> None:
        if not (complete and self.lines):
            return
        now = self._clock()
        done = _amount(self.n, self.unit, self.unit_scale)
        sys.stderr.write("%s done, %s in %s\n" % (self.desc, done, _duration(now - self._start)))
        sys.stderr.flush()


class _Watch:
    """The polling state of a :func:`follow` counter."""

    def __init__(
        self,
        reporter: _Reporter,
        position: Callable[[], Tuple[int, bool]],
        total: Optional[float],
        on_done: Optional[Callable[[], None]],
    ) -> None:
        self.reporter = reporter
        self.position = position
        self.total = total
        self.on_done = on_done
        self.last = 0
        self.done = False

    def tick(self) -> None:
        """Read the position once and finish if the source is done. Call with the lock held."""
        if self.done:
            return
        try:
            where, finished = self.position()
        except (OSError, ValueError):
            where, finished = self.last, True
        if where > self.last:
            self.reporter.update(where - self.last)
            self.last = where
        reached = bool(self.total) and where >= (self.total or 0)
        if finished or reached:
            self.done = True
            try:
                _release(self.reporter, reached or not self.total)
            finally:
                if self.on_done is not None:
                    self.on_done()


def _poll(watch: _Watch) -> None:
    pause = threading.Event()
    while True:
        with _lock:
            watch.tick()
            if watch.done:
                return
        pause.wait(POLL_SECONDS)


def _claim(
    desc: str, total: Optional[float], unit: str, unit_scale: bool, leave: bool
) -> Optional[_Reporter]:
    """Start the process's active reporter, or None if progress is off or one is active."""
    global _active
    with _lock:
        if _watch is not None:
            # A followed file that has been read to the end gives way at once, not at its next
            # poll, so the next file in a loop gets the bar.
            _watch.tick()
        if _active is not None:
            return None
        how = mode()
        if how == "off":
            return None
        reporter: _Reporter
        if how == "bar":
            reporter = _TTYReporter(desc, total, unit, unit_scale, leave)
        else:
            reporter = _LineReporter(desc, total, unit, unit_scale)
        _active = reporter
        return reporter


def _release(reporter: _Reporter, complete: bool) -> None:
    global _active, _watch
    with _lock:
        if reporter.released:
            return
        reporter.released = True
        try:
            reporter.close(complete)
        finally:
            if _active is reporter:
                _active = None
            if _watch is not None and _watch.reporter is reporter:
                _watch = None


# --- public API --------------------------------------------------------------------------------


def bar(
    iterable: Iterable[T],
    *,
    desc: str,
    unit: str = "it",
    total: Optional[int] = None,
    leave: bool = False,
) -> Iterable[T]:
    """Yield the items of *iterable*, counting them on a progress bar.

    ``total`` defaults to ``len(iterable)`` when it has one; without a total the bar shows a
    running count and rate. The bar starts when iteration starts. It is silent if progress is off
    or another bar is active, and it stays hidden for the first :data:`DELAY_SECONDS`.

    A loop over one item (or none) shows nothing: a count of one has no ETA, and leaving the bar
    free lets the work inside the item (a file read, an assembler's stages) show its own.
    """
    if total is None and hasattr(iterable, "__len__"):
        try:
            total = len(iterable)  # type: ignore[arg-type]
        except TypeError:
            total = None
    if total is not None and total <= 1:
        return iterable
    return _bar(iterable, desc, unit, total, leave)


def _bar(
    iterable: Iterable[T], desc: str, unit: str, total: Optional[int], leave: bool
) -> Iterator[T]:
    reporter = _claim(desc, total, unit, False, leave)
    if reporter is None:
        yield from iterable
        return
    complete = False
    update = reporter.update
    try:
        for item in iterable:
            yield item
            update(1)
        complete = True
    finally:
        _release(reporter, complete)


@contextmanager
def counter(
    desc: str,
    *,
    total: Optional[float] = None,
    unit: str = "it",
    unit_scale: bool = False,
    quiet: bool = False,
) -> Iterator[Any]:
    """A progress counter for work that is not a plain iteration.

    The object returned has ``update(n=1)``, which adds *n* to the count, and
    ``set_total(total)``, for a total learned after the start. It is a no-op when progress is
    off, *quiet* is true, or another bar or counter is active. ``unit_scale=True`` shows large
    counts with k/M/G prefixes (use it with ``unit="B"`` for bytes).
    """
    handle = start(desc, total=total, unit=unit, unit_scale=unit_scale, quiet=quiet)
    complete = False
    try:
        yield handle
        complete = True
    finally:
        handle.close(complete)


def start(
    desc: str,
    *,
    total: Optional[float] = None,
    unit: str = "it",
    unit_scale: bool = False,
    quiet: bool = False,
) -> Any:
    """:func:`counter` without the ``with`` block, for a counter that outlives one function.

    The object returned also has ``close(complete=True)``, which must be called when the work
    ends (``complete=False`` if it stopped early, which suppresses the final line). Its
    ``active`` attribute is False for the no-op counter. A counter of one step (``total=1``) is the
    no-op counter, as for :func:`bar`.
    """
    single = total is not None and total <= 1 and not unit_scale
    reporter = None if quiet or single else _claim(desc, total, unit, unit_scale, False)
    if reporter is None:
        return _NULL
    return _Counter(reporter)


def follow(
    desc: str,
    position: Callable[[], Tuple[int, bool]],
    *,
    total: Optional[float] = None,
    unit: str = "B",
    unit_scale: bool = True,
    on_done: Optional[Callable[[], None]] = None,
) -> bool:
    """Show progress of work that can be measured from outside, such as a file being read.

    A background thread calls ``position()`` every :data:`POLL_SECONDS`. It returns
    ``(amount_done, finished)``. The bar ends when *finished* is true or the amount reaches
    *total*; *on_done* is then called once. Returns False (and calls *on_done* at once) if progress
    is off or another bar is active.

    The caller's loop runs at full speed, since nothing is added to it.
    """
    global _watch
    with _lock:
        reporter = _claim(desc, total, unit, unit_scale, False)
        if reporter is None:
            if on_done is not None:
                on_done()
            return False
        watch = _Watch(reporter, position, total, on_done)
        _watch = watch
    threading.Thread(target=_poll, args=(watch,), name="metawrap2-progress", daemon=True).start()
    return True


def busy() -> bool:
    """True if a bar or counter is active in this process, so a new one would be silent."""
    return _active is not None


def drawing() -> bool:
    """True if the active bar is redrawn in place on a terminal.

    Other output to the terminal should then go through :func:`write`, or it leaves pieces of the
    bar on screen.
    """
    return isinstance(_active, _TTYReporter)


def write(message: str, stream: Any = None) -> None:
    """Print *message* to *stream* (default stderr) without tearing an active progress bar."""
    reporter = _active
    target = sys.stderr if stream is None else stream
    if isinstance(reporter, _TTYReporter):
        assert _tqdm is not None
        _tqdm.write(message.rstrip("\n"), file=target)
        return
    if reporter is not None and stream is None:
        reporter.write(message)
        return
    target.write(message.rstrip("\n") + "\n")


_DURATION_PATTERN = r"(?:\d+ s|\d+ min|\d+ h \d\d min)"

#: The lines :class:`_LineReporter` writes: ``<desc> 42% (1.2 of 2.9 GB), ETA 14 min``,
#: ``<desc> 1,234 reads, 12.0k reads/s`` and ``<desc> done, 2.9 GB in 30 min``.
_LINE_RE = re.compile(
    r"^\S.* (?:"
    r"\d{1,3}% \([\d,.]+ of [\d,.]+[^()]*\)(?:, ETA " + _DURATION_PATTERN + ")?"
    r"|[\d,.]+[^,]*, [\d.]+(?: [kMGTP]?(?:B|bp)|[kMGTP]? [A-Za-z]+)/s"
    r"|done, [\d,.]+[^,]* in " + _DURATION_PATTERN + ")$"
)


def is_progress_line(line: str) -> bool:
    """True if *line* is a plain progress line in the format this module writes.

    The runner passes these through from a MetaWrap2 child script unchanged, where it would
    otherwise collapse repeated lines (see :mod:`metawrap2.logfilter`).
    """
    return bool(_LINE_RE.match(line.rstrip("\n")))
