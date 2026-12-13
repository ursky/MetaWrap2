"""``--cleanup``: delete the large intermediates a finished step no longer needs.

Several steps write far more than they deliver. One deeply sequenced sample, 287 million read pairs
against a 1.2 GB assembly, left a 13 GB BAM with 33 GB of ``samtools sort`` temporaries beside it,
a 46 GB peak in one binning run's ``work_files``. An assembly keeps the assembler's per-k
directories and its error-corrected reads. A reassembly writes one read set per bin per cut-off. A
co-assembly writes every sample's reads again, uncompressed, as one file.

``--cleanup`` removes them. It is spelled and worded the same way in every module that has
something to remove, and on ``run`` and ``cohort``, which pass it to those steps. It is off by
default, because the intermediates are the user's files.

What a module may offer as a target:

**Nothing another step reads.** The step graph in :mod:`metawrap2.commands.run` declares each
step's ``inputs`` and ``outputs``, so a file that is any step's declared input or output is not a
target. ``tests/test_cleanup.py`` checks every target set against the inputs and outputs a planned
study declares.

**Nothing of the user's.** A copy MetaWrap2 made inside its own output directory is a target. The
path the user typed is never one, even where the copy holds the same bytes. Callers pass their
input paths as *keep* and :class:`Cleaner` refuses a target that is one of them, is inside one, or
holds one. Every target must also be inside the module's own ``-o``, the only tree a module owns.

**No symlink.** ``binning --bams`` links supplied BAMs into its work directory, and the data behind
them belongs to whoever made it.

Under ``--dry-run`` nothing is removed and the sizes are printed instead.
"""

from __future__ import annotations

import os
import shutil
import stat
from typing import List, Optional, Sequence, Tuple

from .command import runner
from .limits import human
from .logging import comm, warning

__all__ = ["FLAG", "Cleaner", "add_cleanup_arg", "tree_size"]

#: The flag, in one place, so a module never spells it differently and the driver can look for it.
FLAG = "--cleanup"


def add_cleanup_arg(parser, targets: str, kept: str = "") -> None:
    """Add ``--cleanup`` to *parser*, described by what that module removes.

    One name and one meaning everywhere: *targets* names the files the module removes and *kept*
    the ones it keeps, as whole sentences. The rest of the help is the same wherever the flag
    appears.
    """
    parser.add_argument(
        FLAG,
        action="store_true",
        help="delete %s once this run's results are written, and report how much space that "
        "freed. Off by default. %sFiles given on the command line are never removed, nor is "
        "anything a later step reads; with --dry-run the sizes are printed and nothing is "
        "deleted" % (targets, kept + " " if kept else ""),
    )


def tree_size(path: str) -> int:
    """How many bytes *path* holds: a file's size, or the sum over a directory tree.

    Symlinks count as nothing, in the tree and at the top, because the bytes are somewhere else
    and removing the link does not free them. A file that cannot be read is skipped rather than
    raising: this measures what a delete is about to free, and an unreadable file frees nothing.
    """
    try:
        info = os.lstat(path)
    except OSError:
        return 0
    if stat.S_ISLNK(info.st_mode):
        return 0
    if not stat.S_ISDIR(info.st_mode):
        return info.st_size
    total = 0
    for root, _dirs, names in os.walk(path, followlinks=False):
        for name in names:
            try:
                entry = os.lstat(os.path.join(root, name))
            except OSError:
                continue
            if not stat.S_ISLNK(entry.st_mode):
                total += entry.st_size
    return total


def _real(path: str) -> str:
    return os.path.realpath(os.path.abspath(path))


def _inside(path: str, directory: str) -> bool:
    return path.startswith(directory.rstrip(os.sep) + os.sep)


class Cleaner:
    """Removes a module's own intermediates, refusing anything it cannot prove is its own.

    *output* is the module's ``-o``; *keep* are the paths the user named on the command line. Both
    are compared after resolving symlinks, so a reads file reached through a link into the output
    directory is still recognised as the user's.
    """

    def __init__(self, output: str, keep: Sequence[Optional[str]] = ()):
        self.output = _real(output)
        # None is accepted so a caller can pass an optional argument (`args.nanopore`) straight in.
        self.keep = tuple(sorted({_real(path) for path in keep if path}))

    def refusal(self, path: str) -> Optional[str]:
        """Why *path* must not be removed, or None when it may be.

        Public because the tests read it, and because a module adding a target wants the reason
        rather than a silent omission.
        """
        if os.path.islink(path):
            return "it is a symlink, and the data behind it is not this run's"
        real = _real(path)
        if real == self.output:
            return "it is the output directory itself"
        if not _inside(real, self.output):
            return "it is outside %s, the only directory this run owns" % self.output
        for kept in self.keep:
            if real == kept:
                return "it was given on the command line"
            if _inside(real, kept):
                return "it is inside %s, which was given on the command line" % kept
            if _inside(kept, real):
                return "it holds %s, which was given on the command line" % kept
        return None

    def plan(self, targets: Sequence[str]) -> Tuple[List[str], List[str], List[str]]:
        """``(to remove, symlinks left alone, refused with a reason)`` out of *targets*.

        A target that is not there is in none of the three: a file that has already gone is the
        outcome this is after.
        """
        planned: List[str] = []
        links: List[str] = []
        refused: List[str] = []
        for target in targets:
            path = os.path.abspath(target)
            if not os.path.lexists(path):
                continue
            reason = self.refusal(path)
            if reason is None:
                planned.append(path)
            elif os.path.islink(path):
                links.append(path)
            else:
                refused.append("%s (%s)" % (path, reason))
        return planned, links, refused

    def remove(self, targets: Sequence[str], what: str) -> int:
        """Remove *targets*, report what went and how much that freed, and return the bytes freed.

        *what* names the set in the message ("the assembler's intermediates"). Returns 0 under
        ``--dry-run``, where the same message is printed with "would".

        A file that vanishes between the sizing and the delete is the wanted outcome and is
        skipped. Any other failure is reported and the run continues: the step's results are
        already written, and reclaiming space is not worth losing them over.
        """
        planned, links, refused = self.plan(targets)
        for message in refused:
            warning("%s not removed: %s" % (FLAG, message))
        if links:
            comm(
                "%s left %d symlinked path(s) in place; the data behind them is not this run's"
                % (FLAG, len(links))
            )
        if not planned:
            comm("%s found nothing to remove in %s" % (FLAG, self.output))
            return 0
        if runner.dry_run:
            directories = sum(1 for path in planned if os.path.isdir(path))
            comm(
                "(dry run) %s would remove %s of %s and free %s"
                % (
                    FLAG,
                    _describe(len(planned) - directories, directories),
                    what,
                    human(sum(tree_size(path) for path in planned)),
                )
            )
            return 0
        freed = files = directories = 0
        failed: List[str] = []
        for path in planned:
            size = tree_size(path)
            # Counted before the delete, since afterwards nothing can be asked what it was.
            is_dir = os.path.isdir(path)
            try:
                if is_dir:
                    shutil.rmtree(path)
                else:
                    os.remove(path)
            except FileNotFoundError:
                continue
            except OSError as exc:
                failed.append("%s (%s)" % (path, exc.strerror or exc))
                continue
            freed += size
            directories += 1 if is_dir else 0
            files += 0 if is_dir else 1
        if failed:
            warning(
                "%s could not remove %d path(s): %s. The results of this step are written, so the "
                "run continues; reclaim the space by hand if it matters."
                % (FLAG, len(failed), ", ".join(sorted(failed)[:5]))
            )
        if files or directories:
            comm(
                "%s removed %s of %s, freeing %s"
                % (FLAG, _describe(files, directories), what, human(freed))
            )
        return freed


def _describe(files: int, directories: int) -> str:
    """How much went, as "3 file(s) and 1 directory(ies)", for the message."""
    parts = []
    if files:
        parts.append("%d file(s)" % files)
    if directories:
        parts.append("%d directory(ies)" % directories)
    return " and ".join(parts) or "nothing"
