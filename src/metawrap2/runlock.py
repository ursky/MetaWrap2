"""One writer per output directory.

Two runs writing the same ``-o`` directory overwrite each other's intermediates, append to the
same logs and race on the manifest, leaving output from two runs with different parameters
without an error. Common causes are a resubmitted cluster job, a forgotten background run, or a
`--resume` started while the original is still running.

:class:`RunLock` writes a small JSON file (PID, host, user, command, start time), written in full
to a temporary file and hard-linked into place, so the lock never exists without its content. A
second run finds it, reports the holder and stops.

A lock whose process is gone (same host, PID not alive) is stale and is taken over, which is the
usual case after a reboot mid-run. A lock from a different host cannot be checked and is honoured;
``--force`` overrides it. This guards one filesystem against accidental concurrent runs; it is not
a distributed lock.
"""

from __future__ import annotations

import errno
import getpass
import json
import os
import socket
import sys
import time
import uuid
from types import TracebackType
from typing import Any, Dict, Optional, Type

#: Lock filename inside the output directory.
LOCK_NAME = ".metawrap2.lock"

#: How many times to retry the atomic create after taking over a stale or forced lock, before
#: reporting that something keeps re-creating the file.
TAKEOVER_ATTEMPTS = 20

#: How old an unreadable lock file must be before it is replaced, in seconds. Younger, it may be
#: a lock another run is still writing.
UNREADABLE_GRACE_SECONDS = 2.0


class LockHeld(Exception):
    """The output directory is locked by another run."""


def lock_path(output_dir: str) -> str:
    return os.path.join(output_dir, LOCK_NAME)


def _identity() -> Dict[str, Any]:
    try:
        user = getpass.getuser()
    except (KeyError, OSError):
        user = "?"
    try:
        host = socket.gethostname()
    except OSError:
        host = "?"
    return {
        "pid": os.getpid(),
        "host": host,
        "user": user,
        "command": list(sys.argv),
        "started": time.strftime("%Y-%m-%dT%H:%M:%S"),
        # Identifies the file on disk as this object's. pid and host do not: a forced second run
        # replaces the file, and the first run's release() then removed the second run's lock.
        "token": uuid.uuid4().hex,
    }


def read(output_dir: str) -> Optional[Dict[str, Any]]:
    """The lock record held on *output_dir*, or None if there is none or it is unreadable."""
    try:
        with open(lock_path(output_dir)) as fh:
            data = json.load(fh)
    except (OSError, ValueError):
        return None
    return data if isinstance(data, dict) else None


def _process_alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True  # exists, owned by someone else
    except OSError:
        return True  # cannot tell; assume it is there
    return True


def is_stale(record: Dict[str, Any]) -> bool:
    """True if the holding process is definitely gone.

    Only decidable for a lock taken on this host. Returns False when unsure, since treating a live
    run as stale is the costlier error.
    """
    try:
        host = socket.gethostname()
    except OSError:
        return False
    if record.get("host") != host:
        return False
    pid = record.get("pid")
    if not isinstance(pid, int):
        return False
    return not _process_alive(pid)


def _held_message(output_dir: str, record: Dict[str, Any], path: str) -> str:
    return (
        "%s is already in use by another MetaWrap2 run (%s).\n"
        "Two runs writing one output directory overwrite each other's intermediates, so this run "
        "is stopping.\n"
        "If that run is no longer running, delete %s, or re-run with --force."
        % (output_dir, describe(record), path)
    )


def describe(record: Dict[str, Any]) -> str:
    return "pid %s on %s as %s, started %s" % (
        record.get("pid", "?"),
        record.get("host", "?"),
        record.get("user", "?"),
        record.get("started", "?"),
    )


class RunLock:
    """Hold the lock on an output directory for the duration of a run.

    Used as a context manager. ``acquire()`` raises :class:`LockHeld` when another live run holds
    it; ``force=True`` (the global ``--force``) takes it anyway. Releasing only removes a lock this
    object created, so a forced second run cannot delete a third run's.
    """

    def __init__(self, output_dir: str, force: bool = False, enabled: bool = True):
        self.output_dir = output_dir
        self.force = force
        self.enabled = enabled
        self.path = lock_path(output_dir)
        self.acquired = False
        #: The token of the record this object wrote, so release() can recognise its own file.
        self.token: Optional[str] = None

    def acquire(self) -> Optional[str]:
        """Take the lock. Returns a note to log, or None. Raises LockHeld if it is held."""
        if not self.enabled:
            return None
        os.makedirs(self.output_dir, exist_ok=True)
        identity = _identity()
        payload = json.dumps(identity, indent=2, sort_keys=True) + "\n"
        note = None
        for _attempt in range(TAKEOVER_ATTEMPTS):
            try:
                self._create(payload)
            except FileExistsError:
                record = self._read_settled()
                if record is None:
                    # Unreadable or half-written lock file: replace it.
                    note = "replaced an unreadable lock file at %s" % self.path
                elif is_stale(record):
                    note = "took over a stale lock (%s is no longer running)" % describe(record)
                elif self.force:
                    note = "--force: taking the lock from %s" % describe(record)
                else:
                    raise LockHeld(_held_message(self.output_dir, record, self.path))
                self._remove_if_still(record)
                continue
            self.acquired = True
            self.token = identity["token"]
            return note
        # Another process keeps re-creating the file as fast as this one removes it. Reported
        # rather than spun on forever.
        raise LockHeld(
            "%s could not be locked after %d attempts: another process keeps re-creating %s. "
            "Check for a loop of MetaWrap2 runs on this directory."
            % (self.output_dir, TAKEOVER_ATTEMPTS, self.path)
        )

    def _create(self, payload: str) -> None:
        """Create the lock file already holding *payload*. Raises FileExistsError if it exists.

        The payload is written to a temporary file first and hard-linked into place, which
        either fails because the lock exists or creates it complete. Creating the file with
        ``O_EXCL`` and writing it afterwards left a moment when it existed empty; a second run
        that read it then took it as unreadable, removed it and created its own, and both runs
        went ahead. Filesystems without hard links fall back to that create-then-write, and
        :meth:`_read_settled` covers the moment there.
        """
        temporary = "%s.%d.%s.tmp" % (self.path, os.getpid(), uuid.uuid4().hex[:8])
        with open(temporary, "w") as fh:
            fh.write(payload)
        try:
            os.link(temporary, self.path)
        except FileExistsError:
            raise
        except OSError:
            # No hard links here (some network and FUSE filesystems).
            fd = os.open(self.path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
            with os.fdopen(fd, "w") as fh:
                fh.write(payload)
        finally:
            try:
                os.remove(temporary)
            except OSError:
                pass

    def _read_settled(self) -> Optional[Dict[str, Any]]:
        """The lock record on disk, waiting a little for one that may still be being written.

        An unreadable file is only taken as broken once it is :data:`UNREADABLE_GRACE_SECONDS`
        old, so a lock another run created a moment ago (on a filesystem where :meth:`_create`
        could not write it in one step) is not removed before its owner has written it.
        """
        while True:
            record = read(self.output_dir)
            if record is not None:
                return record
            try:
                age = time.time() - os.path.getmtime(self.path)
            except OSError:
                return None  # gone; the next create attempt decides
            if age >= UNREADABLE_GRACE_SECONDS or age < 0:
                return None
            time.sleep(0.05)

    def _remove_if_still(self, record: Optional[Dict[str, Any]]) -> None:
        """Remove the lock file only while it still holds *record*.

        Two runs that both read one stale record both decided to take it over; the loser then
        removed the winner's fresh lock and created its own, so both ran. Re-reading the record
        before the remove closes that: the loser now sees a different token, leaves the file
        alone, and the next ``O_EXCL`` attempt reports the winner as the holder.
        """
        current = read(self.output_dir)
        if current is not None and current.get("token") != (record or {}).get("token"):
            return
        try:
            os.remove(self.path)
        except OSError as exc:
            if exc.errno != errno.ENOENT:
                raise

    def release(self) -> None:
        """Remove the lock, but only if this object's record is still the one on disk."""
        if not self.acquired:
            return
        self.acquired = False
        record = read(self.output_dir)
        if record is not None and record.get("token") != self.token:
            # A --force run took the lock from under this one; removing the file now would leave
            # that run unprotected.
            return
        try:
            os.remove(self.path)
        except OSError:
            pass  # already gone, or the directory was removed under us

    # typing.Self needs 3.11+ or typing_extensions; `from __future__ import annotations` makes
    # this annotation a string.
    def __enter__(self) -> RunLock:  # noqa: PYI034
        self.acquire()
        return self

    def __exit__(
        self,
        exc_type: Optional[Type[BaseException]],
        exc: Optional[BaseException],
        tb: Optional[TracebackType],
    ) -> None:
        self.release()
