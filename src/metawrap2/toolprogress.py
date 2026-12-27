"""Stage progress for MEGAHIT and SPAdes, read from the lines they print while they run.

Both assemblers announce each stage as they start it, and both state the plan near the start of a
run, so a counter over the stages gives an ETA for the module's longest step:

* **MEGAHIT** prints ``k list: 21,29,39,...`` once it has read the reads. That is the ladder it
  will execute: it has already dropped the k values above the longest read (``k-max reset to:``),
  so the requested ``--k-list`` or ``--k-max`` can overstate it. The steps counted are the k-mer
  counting (``Extract solid (k+1)-mers``), one per k (``Assemble contigs from SdBG for k = N``) and
  the final merge (``Merging to output final contigs``).
* **SPAdes** (and metaSPAdes) writes its pipeline to ``run_spades.yaml`` in the output directory
  before it starts, and prints ``===== <stage> started.`` for each command. The stages counted are
  read error correction, each K iteration (``K21``, ``K33``, ...) and mismatch correction
  (``--careful``); bookkeeping stages carry no weight. Without the YAML the plan comes from the
  parameters SPAdes prints first (``k: [21, 33, 55]``).

A stage counts as done when a later one starts, and the run as done when the tool says so
(``ALL DONE``, ``SPAdes pipeline finished``). A resumed run (MEGAHIT ``--continue``, SPAdes
``--restart-from``) starts part-way down the plan; the stages before the first one seen are left
out of the total, so the ETA is for the work this run does.

The lines come from the runner (:func:`metawrap2.command.observe_lines`), so the command lines are
not changed. Nothing here can fail a run: a log that does not parse shows no bar and leaves the
runner's heartbeat, and an error in a parser stops the bar and nothing else.
"""

from __future__ import annotations

import os
import re
from contextlib import contextmanager
from typing import Any, Dict, Iterator, List, Optional, Sequence

from . import command, progress

__all__ = ["MegahitLog", "SpadesLog", "Stages", "follow_stages", "megahit", "spades"]


class Stages:
    """An ordered plan of named stages with weights, advanced by "stage X started" events."""

    def __init__(self) -> None:
        self.names: List[str] = []
        self.weights: Dict[str, int] = {}
        self.started: List[str] = []
        #: Stages before the first one started in this run (done by an earlier, resumed run).
        self.dropped: set = set()
        self.complete = False

    @property
    def planned(self) -> bool:
        return bool(self.names)

    def set_plan(self, names: Sequence[str], weights: Optional[Dict[str, int]] = None) -> None:
        """Set the plan, keeping the first occurrence of each name. Events so far are replayed."""
        ordered = list(dict.fromkeys(names))
        if not ordered:
            return
        self.names = ordered
        self.weights = {name: (weights or {}).get(name, 1) for name in ordered}
        seen, self.started, self.dropped = self.started, [], set()
        for name in seen:
            self.start(name)

    def start(self, name: str) -> None:
        if name in self.started:
            return
        if name in self.names and not any(n in self.names for n in self.started):
            self.dropped = set(self.names[: self.names.index(name)])
        self.started.append(name)

    def end(self) -> None:
        self.complete = True

    def _counted(self) -> List[str]:
        return [name for name in self.names if name not in self.dropped]

    @property
    def total(self) -> Optional[int]:
        """Summed weight of the stages this run does, or None without a plan."""
        if not self.names:
            return None
        return sum(self.weights[name] for name in self._counted())

    @property
    def done(self) -> int:
        """Summed weight of the stages finished: every planned stage before the latest started."""
        if not self.names:
            return 0
        if self.complete:
            return self.total or 0
        positions = [self.names.index(n) for n in self.started if n in self.names]
        if not positions:
            return 0
        latest = max(positions)
        return sum(self.weights[name] for name in self._counted()[: self._rank(latest)])

    def _rank(self, index: int) -> int:
        """How many counted stages come before plan position *index*."""
        return sum(1 for name in self.names[:index] if name not in self.dropped)


# --- MEGAHIT -----------------------------------------------------------------------------------

_MEGAHIT_K_LIST = re.compile(r"\bk list:\s*([\d,\s]+?)\s*$")
_MEGAHIT_K_MAX_RESET = re.compile(r"\bk-max reset to:\s*(\d+)")
_MEGAHIT_COUNT = re.compile(r"\bExtract solid \(k\+1\)-mers for k = (\d+)")
_MEGAHIT_ASSEMBLE = re.compile(r"\bAssemble contigs from SdBG for k = (\d+)")
_MEGAHIT_MERGE = re.compile(r"\bMerging to output final contigs")
_MEGAHIT_DONE = re.compile(r"\bALL DONE\.")

MEGAHIT_COUNT_STEP = "k-mer counting"
MEGAHIT_FINAL_STEP = "final contigs"


def megahit_step(k: int) -> str:
    return "k=%d" % k


class MegahitLog:
    """The steps of one MEGAHIT run, from the lines it prints (its ``log``)."""

    unit = " step"

    def __init__(self) -> None:
        self.stages = Stages()
        self.ladder: List[int] = []
        self.k_max_reset: Optional[int] = None

    def _plan(self) -> None:
        ladder = [k for k in self.ladder if self.k_max_reset is None or k <= self.k_max_reset]
        if ladder:
            names = [MEGAHIT_COUNT_STEP] + [megahit_step(k) for k in ladder] + [MEGAHIT_FINAL_STEP]
            self.stages.set_plan(names)

    def feed(self, line: str) -> None:
        found = _MEGAHIT_K_LIST.search(line)
        if found:
            ks = [int(k) for k in re.split(r"[,\s]+", found.group(1)) if k]
            if ks:
                self.ladder = ks
                self._plan()
            return
        found = _MEGAHIT_K_MAX_RESET.search(line)
        if found:
            self.k_max_reset = int(found.group(1))
            if self.ladder:
                self._plan()
            return
        if _MEGAHIT_COUNT.search(line):
            self.stages.start(MEGAHIT_COUNT_STEP)
            return
        found = _MEGAHIT_ASSEMBLE.search(line)
        if found:
            self.stages.start(megahit_step(int(found.group(1))))
            return
        if _MEGAHIT_MERGE.search(line):
            self.stages.start(MEGAHIT_FINAL_STEP)
            return
        if _MEGAHIT_DONE.search(line):
            self.stages.end()


# --- SPAdes ------------------------------------------------------------------------------------

#: ``===== K21 started.``; ``=======`` (the pipeline banner) does not match.
_SPADES_STAGE = re.compile(r"^=====\s+(?P<name>\S.*?)\s+started\.")
_SPADES_FINISHED = re.compile(r"SPAdes pipeline finished")
_SPADES_HEADER_K = re.compile(r"^\s*k:\s*\[([\d,\s]+)\]")
_SPADES_HEADER_EC = re.compile(r"^Read error correction parameters:")
_SPADES_HEADER_CAREFUL_ON = re.compile(r"Mismatch careful mode is turned ON")
_SPADES_PIPELINE_STARTED = re.compile(r"SPAdes pipeline started")
_SPADES_YAML_STAGE = re.compile(r"^\s*-?\s*STAGE:\s*(?P<name>.+?)\s*$")

SPADES_PLAN_FILE = "run_spades.yaml"
SPADES_ERROR_CORRECTION = "Read error correction"
SPADES_MISMATCH_CORRECTION = "Mismatch correction"
_SPADES_K = re.compile(r"^K\d+$")


def spades_stage(name: str) -> str:
    """The stage *name* as planned: mismatch correction of contigs and scaffolds is one stage."""
    name = name.strip().strip("'\"").strip()
    if name.startswith(SPADES_MISMATCH_CORRECTION):
        return SPADES_MISMATCH_CORRECTION
    return name


def spades_weights(names: Sequence[str]) -> Dict[str, int]:
    """Weight 1 for error correction, each K and mismatch correction; 0 for bookkeeping stages.

    If none of those is in the plan (a SPAdes mode not seen here), every stage counts.
    """
    heavy = {
        name
        for name in names
        if name in (SPADES_ERROR_CORRECTION, SPADES_MISMATCH_CORRECTION) or _SPADES_K.match(name)
    }
    return {name: (1 if not heavy or name in heavy else 0) for name in names}


def spades_plan_from_yaml(text: str) -> List[str]:
    """The stage names in a ``run_spades.yaml``, in order, merged as :func:`spades_stage` does."""
    names = []
    for line in text.splitlines():
        found = _SPADES_YAML_STAGE.match(line)
        if found:
            names.append(spades_stage(found.group("name")))
    return list(dict.fromkeys(names))


class SpadesLog:
    """The stages of one SPAdes run, from the lines it prints (its ``spades.log``)."""

    unit = " stage"

    def __init__(self, out_dir: Optional[str] = None) -> None:
        self.out_dir = out_dir
        self.stages = Stages()
        self.header_k: List[int] = []
        self.error_correction = False
        self.careful = False

    def _plan_from_yaml(self) -> bool:
        if not self.out_dir:
            return False
        path = os.path.join(self.out_dir, SPADES_PLAN_FILE)
        try:
            with open(path) as handle:
                names = spades_plan_from_yaml(handle.read())
        except (OSError, UnicodeDecodeError):
            return False
        if not names:
            return False
        self.stages.set_plan(names, spades_weights(names))
        return True

    def _plan_from_header(self) -> bool:
        if not self.header_k:
            return False
        names = (
            ([SPADES_ERROR_CORRECTION] if self.error_correction else [])
            + ["K%d" % k for k in self.header_k]
            + ([SPADES_MISMATCH_CORRECTION] if self.careful else [])
        )
        self.stages.set_plan(names, spades_weights(names))
        return True

    def _ensure_plan(self) -> None:
        if not self.stages.planned:
            self._plan_from_yaml() or self._plan_from_header()

    def feed(self, line: str) -> None:
        text = line.rstrip("\n")
        found = _SPADES_STAGE.match(text)
        if found:
            self._ensure_plan()
            self.stages.start(spades_stage(found.group("name")))
            return
        if _SPADES_FINISHED.search(text):
            self.stages.end()
            return
        if _SPADES_PIPELINE_STARTED.search(text):
            self._ensure_plan()
            return
        if self.stages.planned:
            return
        found = _SPADES_HEADER_K.match(text)
        if found:
            self.header_k = [int(k) for k in re.split(r"[,\s]+", found.group(1)) if k]
        elif _SPADES_HEADER_EC.match(text):
            self.error_correction = True
        elif _SPADES_HEADER_CAREFUL_ON.search(text):
            self.careful = True


# --- the counter -------------------------------------------------------------------------------


class _Tracker:
    """Feeds a log parser and moves a progress counter to match its stages."""

    def __init__(self, parser, desc: str) -> None:
        self.parser = parser
        self.desc = desc
        self.handle: Any = None
        self.shown = 0
        self.total: Optional[int] = None
        self.stopped = False

    def __call__(self, line: str) -> None:
        if self.stopped:
            return
        try:
            self.parser.feed(line)
            self._sync()
        except Exception:  # noqa: BLE001 - progress must never fail the assembly
            self.stop(False)

    def _sync(self) -> None:
        stages = self.parser.stages
        total = stages.total
        if not total:
            return
        if self.handle is None:
            self.handle = progress.start(self.desc, total=total, unit=self.parser.unit)
            if not self.handle.active:
                # Progress is off or another bar is running: nothing to show for this run.
                self.stopped = True
                return
            self.total = total
        elif total != self.total:
            self.total = total
            self.handle.set_total(total)
        done = min(stages.done, total)
        if done > self.shown:
            self.handle.update(done - self.shown)
            self.shown = done

    def stop(self, complete: bool) -> None:
        self.stopped = True
        handle, self.handle = self.handle, None
        if handle is not None:
            try:
                handle.close(complete)
            except Exception:  # noqa: BLE001, S110 - see above
                pass


@contextmanager
def follow_stages(parser, desc: str) -> Iterator[None]:
    """Count *parser*'s stages over the commands this thread runs inside the block.

    Does nothing under a dry run, with progress off, or while another bar is running.
    """
    tracker: Optional[_Tracker] = None
    try:
        if not command.runner.dry_run and progress.mode() != "off" and not progress.busy():
            tracker = _Tracker(parser, desc)
    except Exception:  # noqa: BLE001 - see _Tracker
        tracker = None
    if tracker is None:
        yield
        return
    complete = False
    try:
        with command.observe_lines(tracker):
            yield
        complete = bool(parser.stages.complete)
    finally:
        tracker.stop(complete)


def megahit(desc: str):
    """:func:`follow_stages` for one MEGAHIT run."""
    return follow_stages(MegahitLog(), desc)


def spades(out_dir: str, desc: str):
    """:func:`follow_stages` for one SPAdes or metaSPAdes run writing to *out_dir*."""
    return follow_stages(SpadesLog(out_dir), desc)
