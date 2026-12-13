"""One scratch directory policy, and a disk-space check before a long step starts.

Scratch: ``[settings] scratch_dir`` in ``metawrap2.toml`` (or ``$METAWRAP2_SCRATCH``) sets the
temporary space for every module. On clusters ``/tmp`` is often small and node-local, too small for
a 200 GB SPAdes intermediate. When unset, scratch goes inside the run's output directory.

Disk space: metaSPAdes on 34M read pairs needs far more scratch than its final output.
:func:`check_space` estimates a step's need from its inputs as a rough multiple of input size and
refuses to start if the filesystem cannot hold it. ``skip_space_check = true`` under
``[settings]`` turns the check off.
"""

from __future__ import annotations

import os
import shutil
import threading
from typing import Any, Dict, Iterable, List, Optional, Tuple

#: Rough peak scratch+output need per module, as a multiple of total input size, from observed
#: runs. metaSPAdes is the largest: error correction writes a corrected copy of the library, and
#: the graph stages use more again.
SPACE_MULTIPLIERS: Dict[str, float] = {
    "assembly": 12.0,
    "read_qc": 4.0,
    "binning": 3.0,
    "reassemble_bins": 6.0,
    "bin_refinement": 2.0,
    "quant_bins": 2.0,
    # Sketches are about 1/1000 of the distinct k-mers, so the output is a rounding error on the
    # input. The multiplier covers the sketch zip and the pairwise table only.
    "group_samples": 0.1,
    "kraken2": 1.5,
    "classify_bins": 2.0,
    "annotate_bins": 1.5,
    "blobology": 3.0,
}

#: Never estimate less than this: even a tiny input needs room for tool overhead.
MINIMUM_ESTIMATE_BYTES = 2 * 1024**3  # 2 GB

_SCRATCH_ENV = "METAWRAP2_SCRATCH"


def scratch_root(settings: object, output_dir: str) -> str:
    """The directory a module should put its temporary space in.

    Resolution order: ``$METAWRAP2_SCRATCH``, then ``[settings] scratch_dir``, then a
    ``.metawrap2_tmp`` directory inside *output_dir*, the one location the user chose for
    this run.
    """
    configured = os.environ.get(_SCRATCH_ENV) or getattr(settings, "scratch_dir", "") or ""
    if configured:
        return os.path.abspath(os.path.expanduser(configured))
    return os.path.join(os.path.abspath(output_dir), ".metawrap2_tmp")


#: Scratch directories :func:`scratch_dir` created in this process, for :func:`cleanup`. Only the
#: ones this run made, so a shared ``[settings] scratch_dir`` holding another run's work is left
#: alone.
_created: List[str] = []
_created_lock = threading.Lock()


def scratch_dir(settings: object, output_dir: str, name: str) -> str:
    """Create and return a named scratch subdirectory, e.g. ``metaspades``.

    The path is remembered so :func:`cleanup` can remove it however the run ends.
    """
    path = os.path.join(scratch_root(settings, output_dir), name)
    os.makedirs(path, exist_ok=True)
    with _created_lock:
        if path not in _created:
            _created.append(path)
    return path


def cleanup() -> List[str]:
    """Remove the scratch directories this process created. Returns the paths removed.

    Called from the module run's ``finally``, so a ToolError, an ``error()``, Ctrl-C, a
    scheduler's SIGTERM or the disk ceiling does not leave the scratch behind. Each module's own
    success-path ``rmtree`` covered none of those, and with ``[settings] scratch_dir`` on a
    cluster's node-local disk a failed assembly left hundreds of GB that nothing reclaimed; the
    disk ceiling then stopped the next run and blamed it for the usage.
    """
    with _created_lock:
        paths = list(_created)
        _created.clear()
    removed = []
    # Deepest first, so a parent is removed after the children it holds.
    for path in sorted(paths, key=len, reverse=True):
        if os.path.isdir(path):
            shutil.rmtree(path, ignore_errors=True)
            removed.append(path)
    return removed


def forget_created() -> None:
    """Drop the record of created scratch directories without removing them (used by tests)."""
    with _created_lock:
        _created.clear()


def total_size(paths: Iterable[str]) -> int:
    """Total bytes of *paths*, following into directories one level deep."""
    total = 0
    for path in paths:
        if not path:
            continue
        try:
            if os.path.isdir(path):
                for name in os.listdir(path):
                    full = os.path.join(path, name)
                    if os.path.isfile(full):
                        total += os.path.getsize(full)
            elif os.path.isfile(path):
                total += os.path.getsize(path)
        except OSError:
            continue
    return total


def estimate_bytes(module: str, inputs: Iterable[str]) -> int:
    """Rough peak disk need for *module* given *inputs*."""
    multiplier = SPACE_MULTIPLIERS.get(module, 2.0)
    return max(MINIMUM_ESTIMATE_BYTES, int(total_size(inputs) * multiplier))


def free_bytes(path: str) -> Optional[int]:
    """Free space on the filesystem holding *path* (or its nearest existing parent)."""
    probe = os.path.abspath(path)
    while probe and not os.path.exists(probe):
        parent = os.path.dirname(probe)
        if parent == probe:
            return None
        probe = parent
    try:
        return shutil.disk_usage(probe).free
    except OSError:
        return None


def human(size: Optional[float]) -> str:
    if size is None:
        return "unknown"
    units = ["B", "KB", "MB", "GB", "TB", "PB"]
    value = float(size)
    for unit in units:
        if value < 1024 or unit == units[-1]:
            return "%.1f %s" % (value, unit)
        value /= 1024
    return "%.1f PB" % value


def check_space(module: str, inputs: Iterable[str], targets: Iterable[str]) -> Tuple[bool, str]:
    """Check that there is likely room for *module*. Returns ``(ok, message)``.

    *targets* are the directories that will be written to (output and scratch, which may be on
    different filesystems). Each filesystem is checked against the full estimate.
    """
    needed = estimate_bytes(module, inputs)
    problems: List[str] = []
    details: List[str] = []
    checked: Dict[Tuple[str, Any], str] = {}
    for target in targets:
        if not target:
            continue
        free = free_bytes(target)
        if free is None:
            continue
        try:
            probe = os.path.abspath(target)
            while probe and not os.path.exists(probe):
                probe = os.path.dirname(probe)
            key = ("dev", os.stat(probe).st_dev)
        except OSError:
            # Tagged separately from a real st_dev, which can be 0, 1 or 2 and collided with the
            # fallback key, dropping a second filesystem from the check.
            key = ("unknown", len(checked))
        if key in checked:  # same filesystem as something already reported
            continue
        checked[key] = target
        details.append("%s: %s free" % (target, human(free)))
        if free < needed:
            problems.append(
                "%s has %s free but this step may need about %s"
                % (target, human(free), human(needed))
            )
    message = "estimated need ~%s; %s" % (human(needed), "; ".join(details) or "no target checked")
    if problems:
        return False, "\n".join(problems)
    return True, message
