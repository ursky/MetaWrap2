"""Run the test suite as if on a small, nearly full machine: 2 cores, 4 GB of RAM, 95% disk used.

The pre-push hook and CI run pytest this way. tests/conftest.py pins a fixed test machine; running
under these limits catches tests that read the real core count or free disk, which would otherwise
pass on a large workstation and fail on a small CI runner.

    python tests/run_on_small_machine.py [pytest args...]
    python tests/run_on_small_machine.py -n auto -q      # one worker per core of the real host

Two details make `-n auto` work rather than be swallowed:

- The limits are applied by apply(), not at import. A pytest-xdist worker is a fresh interpreter
  started by execnet, so it inherits none of the patches made here; tests/conftest.py calls
  apply_if_requested() as it is imported, which is once per worker.
- `auto` is resolved against the real host before the patches land. Left to pytest-xdist, it would
  ask the patched os.cpu_count() and start two workers on any machine.
"""

import collections
import os
import shutil
import sys

#: apply() sets this in the environment, which the workers inherit, so each one knows to apply the
#: same limits to itself.
ENV_FLAG = "METAWRAP2_SMALL_MACHINE"

CORES = 2
MEMORY_BYTES = 4 * 1024**3
PAGE_SIZE = 4096  # the usual 4 KiB page
DISK = (100 * 1024**3, 95 * 1024**3, 5 * 1024**3)  # total, used, free

#: Worker counts that pytest-xdist would measure from the machine itself.
MEASURED_WORKER_COUNTS = ("auto", "logical")

_real_sysconf = os.sysconf
_DiskUsage = collections.namedtuple("usage", "total used free")


def _sysconf(name):
    if name == "SC_PHYS_PAGES":
        return MEMORY_BYTES // PAGE_SIZE
    if name == "SC_PAGE_SIZE":
        return PAGE_SIZE
    return _real_sysconf(name)


def real_cores():
    """The host's usable cores, measured as metawrap2.limits measures them.

    Call this before apply(); afterwards the answer is CORES.
    """
    affinity = getattr(os, "sched_getaffinity", None)  # Linux only
    try:
        return len(affinity(0)) if affinity else (os.cpu_count() or 1)
    except OSError:
        return os.cpu_count() or 1


def apply():
    """Make this process see the small machine. Idempotent."""
    os.cpu_count = lambda: CORES
    os.sched_getaffinity = lambda _pid: set(range(CORES))
    os.sysconf = _sysconf
    shutil.disk_usage = lambda _path: _DiskUsage(*DISK)
    os.environ[ENV_FLAG] = "1"


def apply_if_requested():
    """Apply the limits in a process started by this script, such as a pytest-xdist worker."""
    if os.environ.get(ENV_FLAG) == "1":
        apply()


def resolve_worker_count(args, cores):
    """Return `args` with a measured `-n auto` replaced by `cores`, the real core count."""
    out = []
    wants_value = False
    for arg in args:
        if wants_value:
            wants_value = False
            out.append(str(cores) if arg in MEASURED_WORKER_COUNTS else arg)
        elif arg in ("-n", "--numprocesses"):
            wants_value = True
            out.append(arg)
        elif arg.startswith("-n") and arg[2:] in MEASURED_WORKER_COUNTS:
            out.append("-n%d" % cores)
        elif arg.startswith("--numprocesses=") and arg.split("=", 1)[1] in MEASURED_WORKER_COUNTS:
            out.append("--numprocesses=%d" % cores)
        else:
            out.append(arg)
    return out


if __name__ == "__main__":
    args = resolve_worker_count(sys.argv[1:] or ["-q"], real_cores())
    apply()

    import pytest

    sys.exit(pytest.main(args))
