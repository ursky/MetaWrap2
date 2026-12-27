"""Reading a text file with progress counted on the file's bytes on disk.

:func:`stream_file` is the line source under :func:`metawrap2.io.seqio.iter_fasta`, the FASTQ
readers in :mod:`metawrap2.io.reads` and the standalone scripts. It opens plain, gzip and bzip2
input by content, like :func:`metawrap2.io.seqio.smart_open`, and returns a text file object
that gives the same lines.

Progress is the offset of the file on disk, under the decompressor. For a ``.gz`` file that is
the compressed offset, so 100% is reached exactly at the end of the file and the ETA needs no
guess at the uncompressed size. For a regular file a background thread reads the offset five
times a second (:func:`metawrap2.progress.follow`) and the text layer sits directly on the file,
so the per-line loop costs what it costs over ``open``.

A non-seekable source (``-`` for standard input, a named pipe, process substitution) has no
offset to read. A raw reader under the buffer counts the bytes it passes on instead, in steps of
:data:`READ_BLOCK`, and the count is shown with a rate, or as a percentage of ``total_hint``.
"""

from __future__ import annotations

import bz2
import gzip
import io
import os
import stat
import sys
import weakref
from contextlib import contextmanager
from typing import IO, Any, Callable, Iterator, Optional, Tuple, Union, cast

from .. import progress
from ..constants import BZIP2_MAGIC, GZIP_MAGIC

__all__ = ["READ_BLOCK", "open_measured", "stream_file"]

#: Bytes the text layer reads at a time (TextIOWrapper's default is 8 KB; 1 MB reads a 1.5 GB
#: FASTQ 10-20% faster), and the step in which a pipe's byte count is reported.
READ_BLOCK = 1024 * 1024

Source = Union[str, "os.PathLike[str]"]


class _CountingRaw(io.RawIOBase):
    """A raw reader over *inner* that counts the bytes it passes on.

    *update* gets the count in steps of at least :data:`READ_BLOCK` (the rest at the end).
    *done* is called once, with True at the end of the input or False if the reader is closed
    before it.
    """

    def __init__(
        self,
        inner: Any,
        owns: bool,
        update: Optional[Callable[[int], None]] = None,
        done: Optional[Callable[[bool], None]] = None,
    ) -> None:
        super().__init__()
        self._inner = inner
        self._owns = owns
        self._update = update
        self._done = done
        self.count = 0
        self._reported = 0

    def readable(self) -> bool:
        return True

    def readinto(self, buffer: Any) -> int:
        n = self._inner.readinto(buffer) or 0
        if n:
            self.count += n
            if self.count - self._reported >= READ_BLOCK:
                self._report()
        else:
            self._finish(True)
        return n

    def _report(self) -> None:
        if self._update is not None and self.count > self._reported:
            self._update(self.count - self._reported)
        self._reported = self.count

    def _finish(self, complete: bool) -> None:
        self._report()
        done, self._done = self._done, None
        if done is not None:
            done(complete)

    def close(self) -> None:
        if self.closed:
            return
        try:
            self._finish(False)
            if self._owns:
                self._inner.close()
        finally:
            super().close()


class _StdinView(io.TextIOBase):
    """Lines of a text-only ``sys.stdin``; closing the view leaves stdin open."""

    def __init__(self, inner: Any) -> None:
        super().__init__()
        self._inner = inner

    def readable(self) -> bool:
        return True

    def readline(self, size: Optional[int] = -1) -> str:  # type: ignore[override]
        return self._inner.readline(-1 if size is None else size)

    def read(self, size: Optional[int] = -1) -> str:
        return self._inner.read(-1 if size is None else size)


def _is_stdin(source: Any) -> bool:
    return isinstance(source, str) and source == "-"


def _decompressing(buffered: io.BufferedReader) -> IO[bytes]:
    """*buffered*, wrapped in a decompressor chosen by its first bytes.

    Sniffed with ``peek``, which consumes nothing, so a pipe loses no data.
    """
    head = buffered.peek(3)[:3]
    stream: Any = buffered
    if head[:2] == GZIP_MAGIC:
        stream = gzip.GzipFile(fileobj=buffered, mode="rb")
    elif head[:3] == BZIP2_MAGIC:
        stream = bz2.BZ2File(buffered, mode="rb")
    if stream is not buffered:
        # GzipFile and BZ2File do not close a file object they were given. Close it with them,
        # so the raw reader (and its progress bar) ends when the text file is closed.
        close_decompressor = stream.close

        def close_both() -> None:
            try:
                close_decompressor()
            finally:
                buffered.close()

        stream.close = close_both
    return cast(IO[bytes], stream)


def _open_counted(
    source: Source,
    update: Optional[Callable[[int], None]] = None,
    done: Optional[Callable[[bool], None]] = None,
) -> Tuple[IO[bytes], _CountingRaw]:
    """Decompressed binary stream over a counting raw reader, and that reader."""
    if _is_stdin(source):
        raw = _CountingRaw(sys.stdin.buffer, False, update, done)
    else:
        inner = open(os.fspath(source), "rb", buffering=0)  # noqa: SIM115 - closed by raw
        raw = _CountingRaw(inner, True, update, done)
    try:
        return _decompressing(io.BufferedReader(raw, buffer_size=READ_BLOCK)), raw
    except BaseException:
        raw.close()
        raise


def _text(binary: IO[bytes], stdin: bool) -> IO[str]:
    """A text layer with the decoding of :func:`smart_open` (or of ``sys.stdin`` for ``-``)."""
    if stdin:
        # sys.stdin on POSIX decodes with its own encoding and error handler and does not
        # translate line endings.
        text = io.TextIOWrapper(
            cast(Any, binary),
            encoding=getattr(sys.stdin, "encoding", None),
            errors=getattr(sys.stdin, "errors", None),
            newline="\n",
        )
    else:
        # open(path, "rt") and gzip.open(path, "rt") defaults, as smart_open uses: locale
        # encoding, strict errors, universal newlines.
        text = io.TextIOWrapper(cast(Any, binary))
    # Larger reads from the layer below, so fewer calls into the counting reader. The lines are
    # the same whatever the chunk size.
    text._CHUNK_SIZE = READ_BLOCK  # type: ignore[attr-defined]
    return text


@contextmanager
def open_measured(source: Source) -> Iterator[Tuple[IO[bytes], Callable[[], int], Optional[int]]]:
    """Open *source* for binary reading, decompressed, with a byte count on the raw input.

    Yields ``(stream, position, size)``. ``stream`` gives the decompressed bytes. ``position()``
    is the number of bytes of the underlying file read so far (the compressed count for a
    compressed file). ``size`` is the file's size on disk, or None for standard input (``-``), a
    pipe or another non-regular file.
    """
    size: Optional[int] = None
    if not _is_stdin(source):
        info = os.stat(os.fspath(source))
        if stat.S_ISREG(info.st_mode):
            size = info.st_size
    stream, raw = _open_counted(source)
    try:
        yield stream, (lambda: raw.count), size
    finally:
        stream.close()


def _default_desc(source: Source) -> str:
    if _is_stdin(source):
        return "reading standard input"
    return "reading %s" % os.path.basename(os.fspath(source))


def _followed(path: str, size: int, desc: str) -> IO[str]:
    """*path* opened as text, with a progress bar following the file's offset on disk.

    The text layer sits directly on the file (on ``open(path, "rb")``, or on a decompressor over
    it), so the per-line loop is the one ``open`` gives. A poll thread reads the offset of a
    duplicate of the file descriptor, which shares the offset and stays valid after the file is
    closed.
    """
    raw = open(path, "rb")  # noqa: SIM115 - returned to the caller inside the text layer
    try:
        text = _text(_decompressing(raw), stdin=False)
    except BaseException:
        raw.close()
        raise
    fd = os.dup(raw.fileno())
    text_ref = weakref.ref(text)

    def position() -> Tuple[int, bool]:
        current = text_ref()
        return os.lseek(fd, 0, os.SEEK_CUR), current is None or current.closed

    progress.follow(desc, position, total=size, on_done=lambda: os.close(fd))
    return text


def stream_file(
    source: Source,
    *,
    desc: Optional[str] = None,
    quiet: bool = False,
    total_hint: Optional[int] = None,
) -> IO[str]:
    """Open *source*, a plain, gzip or bzip2 file or ``-`` for stdin, as text lines.

    Returns a text file object (use it in a ``with`` block) giving the lines that
    ``smart_open(source, "rt")`` gives, or that ``sys.stdin`` gives for ``-``. Closing it never
    closes ``sys.stdin``.

    The file is opened at the call, so a missing file raises ``FileNotFoundError`` there. Progress
    is shown in bytes of the file on disk, from the call until the end of the input or until the
    file is closed, unless *quiet* is true, progress is off, another bar is active, or the file is
    smaller than :data:`metawrap2.progress.MIN_STREAM_BYTES`. *desc* defaults to
    ``"reading <file name>"``. *total_hint* is the expected size in bytes of a non-seekable
    source; it is ignored for a regular file.
    """
    stdin = _is_stdin(source)
    total: Optional[int] = total_hint
    if stdin and not hasattr(sys.stdin, "buffer"):
        # sys.stdin replaced by a text-only object (an embedding application, a test).
        return cast(IO[str], _StdinView(sys.stdin))
    if not stdin:
        path = os.fspath(source)
        info = os.stat(path)
        if stat.S_ISREG(info.st_mode):
            total = info.st_size
            if quiet or total < progress.MIN_STREAM_BYTES or not progress.enabled():
                from .seqio import smart_open

                quiet_text = smart_open(path, "rt")
                quiet_text._CHUNK_SIZE = READ_BLOCK  # type: ignore[attr-defined]
                return quiet_text
            return _followed(path, total, desc or _default_desc(source))
    handle: Any = None
    if not quiet and (total is None or total >= progress.MIN_STREAM_BYTES):
        handle = progress.start(
            desc or _default_desc(source), total=total, unit="B", unit_scale=True
        )
    if handle is None or not handle.active:
        return _text(_open_counted(source)[0], stdin)
    try:
        binary, _raw = _open_counted(source, handle.update, handle.close)
    except BaseException:
        handle.close(False)
        raise
    return _text(binary, stdin)
