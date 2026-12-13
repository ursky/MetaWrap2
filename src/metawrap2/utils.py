"""Small utility functions shared across MetaWrap2 modules.

Has no heavy dependencies, so any module or helper script can import it.
"""

from __future__ import annotations

import hashlib
import os
import tempfile
from typing import Dict, Iterable, Optional, Sequence, Tuple

from .constants import CONTAMINATION_WEIGHT, DEREPLICATION_TIEBREAK


def quality_score(completeness: float, contamination: float, tiebreak: float = 0.0) -> float:
    """Bin quality score: completeness - 5*contamination (+ tiny tiebreaker).

    The tiebreaker is N50: `refinement._read_stats` reads column 5 of the CheckM ``.stats``
    file, which is ``N50`` in :data:`metawrap2.checkm.STATS_HEADER`. It only separates
    otherwise-equal bins and does not meaningfully shift ranking.
    """
    return completeness - CONTAMINATION_WEIGHT * contamination + DEREPLICATION_TIEBREAK * tiebreak


def bin_name_from_filename(filename: str) -> str:
    """Return a bin's name by stripping the directory and final extension.

    e.g. ``/path/bin.3.fa`` -> ``bin.3`` and ``some/dir/maxbin.007.fasta`` -> ``maxbin.007``.
    """
    base = os.path.basename(filename)
    stem, _ext = os.path.splitext(base)
    return stem


def strip_trailing_slash(path: str) -> str:
    """Remove a single trailing slash, matching the legacy scripts' path handling."""
    return path.removesuffix("/")


# ── yes/no columns in tables MetaWrap2 reads ─────────────────────────────────────────────────

#: Every spelling accepted in a yes/no column, mapped to its verdict. Matched after lowercasing.
#:
#: MetaWrap2 writes :data:`FLAG_YES`/:data:`FLAG_NO`, but it also reads tables other tools and
#: user scripts wrote, where the same column is spelled ``True``/``False`` or ``1``/``0``. One
#: vocabulary is accepted everywhere so the same bin set gives the same counts whichever tool
#: wrote the table.
FLAG_WORDS: Dict[str, bool] = {
    "yes": True,
    "y": True,
    "true": True,
    "t": True,
    "pass": True,
    "passed": True,
    "1": True,
    "no": False,
    "n": False,
    "false": False,
    "f": False,
    "fail": False,
    "failed": False,
    "0": False,
}

#: Cells that state no verdict: an empty cell, and the missing-value words a table written through
#: a dataframe library carries (GUNC writes ``nan`` for a bin it could not assess).
#: What MetaWrap2 writes in a yes/no column for a row a step has not reached yet. An empty cell
#: and a pass are one token apart for a reader who tests `cell == "no"`, and a consumer reading a
#: stats file while GUNC was still scoring counted every unscored bin as clean that way, reporting
#: 491 of 491 bins clean where the finished run had 18 failures. A row that says `pending` cannot
#: be read as a pass by accident, and :func:`parse_flag` still reads it as "nothing stated".
FLAG_PENDING = "pending"
FLAG_MISSING: Tuple[str, ...] = ("", "na", "n/a", "nan", "none", "-", FLAG_PENDING)

#: :data:`FLAG_WORDS` as one line, for an error message and for --help text.
FLAG_VOCABULARY = "yes/no, y/n, true/false, t/f, pass/fail, passed/failed, 1/0 (any case)"

#: What MetaWrap2 writes in a yes/no column, whatever vocabulary it read.
FLAG_YES = "yes"
FLAG_NO = "no"
#: An unassessed row's cell: empty, as for any measurement that was not made.
FLAG_BLANK = ""


class TableValueError(ValueError):
    """A table holds a value MetaWrap2 cannot read. The message names the file, column and row."""


def parse_flag(raw: object, *, path: str, column: str, row: str) -> Optional[bool]:
    """A yes/no cell as True or False, or None where the cell states nothing.

    *path*, *column* and *row* are used in the error. Anything outside :data:`FLAG_WORDS` and
    :data:`FLAG_MISSING` raises :class:`TableValueError`: read as a failure an unknown value
    understates the set, read as a pass it overstates it.
    """
    text = ("" if raw is None else str(raw)).strip()
    folded = text.lower()
    if folded in FLAG_MISSING:
        return None
    if folded in FLAG_WORDS:
        return FLAG_WORDS[folded]
    raise TableValueError(
        "Unrecognised %s value %r for %s in %s.\n"
        "Accepted: %s, or an empty cell for a row that was not assessed."
        % (column, text, row, path, FLAG_VOCABULARY)
    )


def flag_text(verdict: Optional[bool], *, pending: bool = False) -> str:
    """*verdict* as MetaWrap2 writes it: ``yes``, ``no``, or nothing stated for None.

    With *pending*, None is written as :data:`FLAG_PENDING` instead of an empty cell: the step
    that fills the column has not reached this row, which is a different thing from a row it
    reached and could not score.
    """
    if verdict is None:
        return FLAG_PENDING if pending else FLAG_BLANK
    return FLAG_YES if verdict else FLAG_NO


def write_rows_atomic(path: str, rows: Iterable[Sequence[str]]) -> None:
    """Write tab-separated *rows* to *path* so no reader ever sees a half-written table.

    Several of MetaWrap2's tables are rewritten in place to add columns, and every one of them is
    read by something else: the bin stats table by any consumer of a run, the depth table by the
    binners. Truncating the file and writing it again leaves a window in which the table is short
    a column or a row, and a reader in that window gets a wrong answer rather than an error. The
    rows go to a temporary file in the same directory and are moved over the target, which is
    atomic within a filesystem, so a reader sees either the old table or the new one.
    """
    directory = os.path.dirname(os.path.abspath(path))
    handle, tmp = tempfile.mkstemp(dir=directory, prefix=".tmp-", suffix=".tsv")
    try:
        with os.fdopen(handle, "w") as fh:
            fh.writelines("\t".join(row) + "\n" for row in rows)
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise


def write_text_atomic(path: str, text: str) -> None:
    """Write *text* to *path* through a temporary file in the same directory.

    For the files a reader treats as "this run exists": ``run_config.json``, ``provenance.txt``.
    A process killed partway through a plain write leaves the file there and invalid, and a
    reader that only tests ``os.path.isfile`` then refuses the output directory for every later
    run. :func:`write_rows_atomic` does the same for tables.
    """
    directory = os.path.dirname(os.path.abspath(path))
    os.makedirs(directory, exist_ok=True)
    handle, tmp = tempfile.mkstemp(dir=directory, prefix=".tmp-")
    try:
        with os.fdopen(handle, "w") as fh:
            fh.write(text)
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise


#: Linux gives a unix-domain socket address 108 bytes of ``sun_path`` including the terminator, so
#: 107 usable characters. Several tools MetaWrap2 runs set their temp directory process-wide
#: (CheckM1 assigns ``tempfile.tempdir``; SemiBin2 exports ``TMPDIR``), and Python's
#: ``multiprocessing`` binds its listener socket inside it. With a long temp directory ``bind()``
#: fails in the child and the parent reports an unexplained ``EOFError`` from ``recv()``. A
#: 90-character tmpdir under a benchmark work directory failed this way; the same bins passed under
#: /tmp.
SOCKET_PATH_LIMIT = 107
#: What ``multiprocessing`` adds below the temp directory before binding: ``get_temp_dir()``
#: creates a subdirectory ``pymp-`` plus 8 random characters, then ``arbitrary_address()`` adds
#: ``listener-`` plus 8 more inside it.
#:
#: This gives 75 usable characters, checked by binding real sockets under directories of 60 to 90
#: characters: 75 succeeds, 76 raises ``AF_UNIX path too long`` in the child (a bare ``EOFError``
#: in the parent).
_MP_TEMP_DIR = len("/pymp-") + 8
_LISTENER_NAME = len("/listener-") + 8
MAX_TMPDIR_LEN = SOCKET_PATH_LIMIT - _MP_TEMP_DIR - _LISTENER_NAME


def short_tmpdir(real: str) -> str:
    """Create *real* and return a path to it short enough to hold a unix socket.

    The directory stays where the caller asked (these temp directories hold GBs and belong on the
    run's filesystem, not /tmp). When the path is too long (see :data:`MAX_TMPDIR_LEN`), a short
    symlink to it under the system temp directory is returned instead, so socket names stay short
    while data is still written to *real*. The symlink name is a hash of the real path, so
    ``--resume`` reuses it.
    """
    os.makedirs(real, exist_ok=True)  # harmless under --dry-run; the tools need it to exist
    if len(real) <= MAX_TMPDIR_LEN:
        return real
    digest = hashlib.sha1(os.path.abspath(real).encode()).hexdigest()[:8]
    link = os.path.join(tempfile.gettempdir(), "mw2-tmp-" + digest)
    if os.path.islink(link) and os.path.realpath(link) != os.path.realpath(real):
        os.remove(link)  # a stale link from a deleted run that hashed the same
    try:
        os.symlink(real, link)
    except FileExistsError:
        # Either the link is already right, or something else holds the name. Two concurrent
        # `-j N` steps of one resumed run hash the same path and both reached the create, and
        # the loser failed its step.
        pass
    except OSError:
        return real  # no symlink support; the long path is better than no directory
    if not os.path.islink(link):
        # A real directory under that name, left by another tool or another user in a shared
        # /tmp. Returning it would send the tool's temp data somewhere that is not the caller's
        # directory, so the long path is used instead.
        return real
    if os.path.realpath(link) != os.path.realpath(real):
        return real
    return link
