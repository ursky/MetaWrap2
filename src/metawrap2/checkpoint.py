"""Step checkpointing so a run can resume where it left off.

Each module wraps its major stages in a checkpoint: a stage that finished writes a marker
under ``<output>/.metawrap2/steps/<stage>.done``. With ``--resume`` a re-run skips any stage
whose marker exists (and reuses the output dir); without it, a fresh run clears old markers.

A marker holds ``{"status": "done", "dry_run": false}``. ``--dry-run`` writes no markers, and a
marker that records a dry run is not honoured, since nothing ran. A marker holding the plain text
``done`` (written before 2.1.5) counts as done.

Usage in a module::

    ckpt = make_checkpoint(args.output)
    if ckpt.todo("align_reads"):
        _align_reads(...)
        ckpt.done("align_reads")

Stages are listed explicitly in each module, so the resumable stages are visible in the code.

A stage whose output depends on parameters passes them to :meth:`Checkpoint.todo`::

    if ckpt.todo("cluster", params=cluster_parameters(args, labels)):
        _cluster(...)
        ckpt.done("cluster")

The marker then records a digest of those parameters, and a ``--resume`` with different ones
re-runs the stage instead of reusing its output. :func:`stage_options` picks the options a stage
depends on out of the parsed arguments, so a module names them once::

    if ckpt.todo("metabat2", params=stage_options(args, "min_len", "binsplit")):

A stage whose output feeds a later one should include its options in the later stage's too, so a
change re-runs everything downstream of it. A marker written before a stage recorded parameters
(no digest in it) counts as matching, so upgrading does not re-run finished work. Without this a marker said only "this stage
finished once", so a re-run at a different identity threshold or with a different grouper kept
the earlier result while the run's own record claimed the new parameters. The study driver does
the same thing one level up, with each step's resume key (see
:meth:`metawrap2.manifest.Manifest.can_skip`).
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
from typing import Any, Dict, Optional

from . import command
from . import logging as _log
from . import outputs as _outputs

_STEPS_SUBDIR = os.path.join(".metawrap2", "steps")

#: The stage that is running (the last one :meth:`Checkpoint.todo` let start and that has not been
#: marked done) and the last one marked done, in this process. Read when a run stops early, to say
#: where (see ``RUN_INCOMPLETE`` in :mod:`metawrap2.modules._common`).
current_step: Optional[str] = None
last_done: Optional[str] = None

#: The module running in this process and its parsed arguments, set by :func:`begin_run`. They
#: select the declared stage outputs (:data:`metawrap2.outputs.STEP_OUTPUTS`) that
#: :meth:`Checkpoint.done` checks before writing a marker.
current_module: Optional[str] = None
current_params: Dict[str, Any] = {}


def reset_progress() -> None:
    """Forget the stage progress, at the start of a module run."""
    global current_step, last_done
    current_step = last_done = None


def begin_run(module: Optional[str], params: Optional[Dict[str, Any]] = None) -> None:
    """Name the module whose stages this process is about to record (None when it ends)."""
    global current_module, current_params
    current_module = module
    current_params = dict(params or {})


def params_fingerprint(params: Any) -> str:
    """A short, stable digest of the parameters that produced a stage's output.

    Hashed from a sorted JSON form, so the digest does not depend on dict ordering. Values that
    JSON cannot hold are rendered with ``str``, which is enough to tell one setting from another.
    """
    text = json.dumps(params, sort_keys=True, default=str)
    return hashlib.sha256(text.encode()).hexdigest()[:16]


def stage_options(args: Any, *names: str, **extra: Any) -> Dict[str, Any]:
    """The options named by *names* from *args* (a parsed Namespace or a mapping), plus *extra*.

    For :meth:`Checkpoint.todo`'s *params*. An option *args* does not have is recorded as None, so
    a stage keeps the same digest whether or not an older caller set it.
    """
    source = args if isinstance(args, dict) else vars(args)
    chosen: Dict[str, Any] = {name: source.get(name) for name in names}
    chosen.update(extra)
    return chosen


class Checkpoint:
    def __init__(self, output_dir: str, resume: bool):
        self.output_dir = output_dir
        self.dir = os.path.join(output_dir, _STEPS_SUBDIR)
        self.resume = resume
        #: Fingerprint per stage, from the last :meth:`todo` call, written by :meth:`done`. Kept
        #: here so a stage names its parameters in one place instead of in both calls.
        self._fingerprints: Dict[str, str] = {}
        #: Stages whose marker was rejected because their parameters changed, for a module that
        #: wants to say so.
        self.stale: Dict[str, str] = {}

    def _marker(self, step: str) -> str:
        return os.path.join(self.dir, step + ".done")

    def finished(self, step: str, fingerprint: Optional[str] = None) -> bool:
        """True if a real (not ``--dry-run``) run recorded *step* as finished.

        With *fingerprint*, a marker that records different parameters does not count as
        finished. A marker with no recorded parameters does count: it was written by a version
        that kept none, and treating that as changed would re-run every stage of every study on
        upgrade.
        """
        try:
            with open(self._marker(step)) as fh:
                text = fh.read().strip()
        except OSError:
            return False
        if text == "done":
            return True
        try:
            marker = json.loads(text)
        except ValueError:
            return False
        if not (
            isinstance(marker, dict)
            and marker.get("status") == "done"
            and marker.get("dry_run") is False
        ):
            return False
        recorded = marker.get("params")
        if fingerprint is not None and recorded is not None and recorded != fingerprint:
            self.stale[step] = str(recorded)
            return False
        return True

    def todo(self, step: str, params: Any = None) -> bool:
        """True if *step* should run now (always, unless resuming and it already finished).

        *params* are the settings this stage's output depends on. A resume reuses the stage only
        when they match the ones recorded with the marker.
        """
        global current_step
        fingerprint = None if params is None else params_fingerprint(params)
        if fingerprint is not None:
            self._fingerprints[step] = fingerprint
        run_now = not (self.resume and self.finished(step, fingerprint=fingerprint))
        if run_now:
            current_step = step
            if self.resume and step in self.stale:
                _log.comm(
                    "re-running stage '%s': its options differ from the ones recorded when it "
                    "finished" % step
                )
        return run_now

    def changed_parameters(self, step: str) -> bool:
        """Whether *step* is re-running because its parameters differ from the recorded ones."""
        return step in self.stale

    def changed(self, step: str, params: Any) -> bool:
        """Whether *step* finished before, but with parameters other than *params*.

        For a module that must undo part of a finished layout before a stage re-runs. False when
        the stage never finished, and for a marker that recorded no parameters.
        """
        if not self.finished(step):
            return False
        return not self.finished(step, fingerprint=params_fingerprint(params))

    def done(self, step: str) -> None:
        """Record that *step* finished. Writes nothing under ``--dry-run``, where nothing ran.

        A stage with declared outputs (:data:`metawrap2.outputs.STEP_OUTPUTS`) is recorded only
        if they are present and usable; otherwise the run stops with an error naming the file,
        and no marker is written, so a ``--resume`` runs the stage again.
        """
        global current_step, last_done
        if command.runner.dry_run:
            return
        if current_module:
            problems = _outputs.step_problems(current_module, step, self.output_dir, current_params)
            if problems:
                _log.error(_outputs.describe(problems, "%s stage '%s'" % (current_module, step)))
        last_done = step
        if current_step == step:
            current_step = None
        os.makedirs(self.dir, exist_ok=True)
        marker: Dict[str, Any] = {"status": "done", "dry_run": False}
        fingerprint = self._fingerprints.get(step)
        if fingerprint is not None:
            marker["params"] = fingerprint
        with open(self._marker(step), "w") as fh:
            json.dump(marker, fh, sort_keys=True)
            fh.write("\n")

    def clear(self, step: str) -> None:
        """Forget that *step* finished, so a later --resume runs it again.

        Used for stages whose outputs a module deletes; otherwise a resume would skip the stage
        and pass missing files to the next one. Does nothing under ``--dry-run``.
        """
        if command.runner.dry_run:
            return
        if os.path.exists(self._marker(step)):
            os.remove(self._marker(step))

    def reset(self) -> None:
        """Clear all markers (used for a fresh, non-resume run).

        Removes the markers directory only. It used to remove its parent, ``<output>/.metawrap2``,
        which is also where the study driver keeps ``run_steps/manifest.json`` and its generated
        Slurm scripts, so a module whose ``-o`` was a study root dropped the study's resume state.
        """
        if os.path.isdir(self.dir):
            shutil.rmtree(self.dir, ignore_errors=True)


def make_checkpoint(output_dir: str) -> Checkpoint:
    """Build a Checkpoint honoring the run's --resume / --force state.

    With --resume, existing markers are reused. A fresh run clears them so markers from a
    previous run cannot cause steps to be skipped.
    """
    ckpt = Checkpoint(output_dir, resume=command.runner.resume)
    if not command.runner.resume and not command.runner.dry_run:
        ckpt.reset()
    return ckpt
