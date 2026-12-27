import os
import sys

import pytest

_HERE = os.path.dirname(os.path.abspath(__file__))
# Allow tests to import the package from src/ without an install step, and this directory, so the
# small-machine helper beside this file imports under any pytest import mode.
sys.path.insert(0, os.path.join(_HERE, "..", "src"))
sys.path.insert(0, _HERE)

# pytest captures stderr into a temporary regular file, which metawrap2.progress treats as a log
# and would write progress lines to. Off unless a run asks for it; subprocesses inherit this.
os.environ.setdefault("METAWRAP2_PROGRESS", "0")

import run_on_small_machine

# A pytest-xdist worker is a fresh interpreter, so it inherits none of the limits
# run_on_small_machine.py applied to the process it started. Each worker imports this file as it
# starts and applies them to itself; the flag is in the environment, which workers inherit, so a
# plain `pytest` run is unaffected.
run_on_small_machine.apply_if_requested()


@pytest.fixture(autouse=True)
def _conda_env_policy(request, tmp_path_factory, monkeypatch):
    """Pin ``use_conda_envs`` for every test instead of inheriting the machine's config.

    Most tests fake the tool call and want no env wrapping. Tests about env resolution mark
    themselves ``@pytest.mark.conda_envs``. Without this, results would depend on the local
    ``~/.metawrap2/config.toml`` or ``$METAWRAP2_CONFIG``.
    """
    wanted = request.node.get_closest_marker("conda_envs") is not None
    path = tmp_path_factory.mktemp("config") / "metawrap2.toml"
    # The shared score cache is off, so no test reads or writes scores kept between runs. A test
    # that writes its own config without the key gets a temporary default directory instead.
    path.write_text(
        '[settings]\nuse_conda_envs = %s\nscore_cache_dir = ""\n' % ("true" if wanted else "false")
    )
    monkeypatch.setenv("METAWRAP2_CONFIG", str(path))
    from metawrap2 import scorecache

    monkeypatch.setattr(
        scorecache, "DEFAULT_DIR", str(tmp_path_factory.mktemp("score_cache_default"))
    )


#: Fake machine seen by every test: 32 cores, 128 GB, no GPU, 1.8 TB free of 2 TB. It is larger
#: than any limit a test exercises, so thread caps and disk ceilings are tested against the cap.
#: The real readers, captured before any fixture patches them, so a test marked ``real_machine``
#: can be given them back whatever else has run in this worker. Captured at import, which happens
#: once per xdist worker and before any test runs.
def _real_machine_readers():
    import shutil

    from metawrap2 import limits

    return (
        limits.machine_cores,
        limits.machine_memory_bytes,
        limits.machine_gpus,
        shutil.disk_usage,
    )


(
    _REAL_MACHINE_CORES,
    _REAL_MACHINE_MEMORY_BYTES,
    _REAL_MACHINE_GPUS,
    _REAL_DISK_USAGE,
) = _real_machine_readers()

TEST_MACHINE_CORES = 32
TEST_MACHINE_MEMORY = 128 * 1024**3
TEST_DISK = (2 * 1024**4, 200 * 1024**3, 2 * 1024**4 - 200 * 1024**3)  # total, used, free


@pytest.fixture(autouse=True)
def _no_env_manager_off_path(monkeypatch):
    """Find mamba or conda on PATH only, as on a clean CI runner.

    Off PATH, the command runner also looks in $MAMBA_EXE, $CONDA_EXE and the usual install
    locations, which differ between machines. Tests of that search set them up themselves.
    """
    from metawrap2 import command

    monkeypatch.delenv("MAMBA_EXE", raising=False)
    monkeypatch.delenv("CONDA_EXE", raising=False)
    monkeypatch.setattr(command, "ENV_MANAGER_ROOTS", ())
    monkeypatch.setattr(command, "_configured_env_manager", "")


@pytest.fixture(autouse=True)
def _default_runner_options():
    """Give every test the runner's options as they were, not as the test before it left them.

    ``metawrap2.command.runner`` is process-global, and the global flags (``--dry-run``,
    ``--force``, ``--resume``, ``--skip-validation`` and the rest) are applied to it by
    ``cli.main``, which many tests call. Nothing put them back, so the options a test started with
    depended on what had run before it: harmless in one fixed serial order, but under ``-n auto``
    each worker gets different neighbours, and a leaked ``--force`` let `score` write into a
    finished run instead of refusing it.
    """
    from metawrap2 import command

    # Only the option names, and only those this fixture saved. An earlier version snapshotted the
    # whole instance __dict__ and cleared it on teardown, which broke any test that monkeypatched a
    # method on the runner: pytest records `notset` for an attribute that is not in the instance
    # dict, so its undo calls delattr, and the clear here had already removed it. The AttributeError
    # that raised aborted the rest of that test's monkeypatch teardown, leaking every other patch it
    # held into the next test on the same xdist worker.
    names = tuple(type(command.runner).__annotations__)
    state = vars(command.runner)
    saved = {name: state[name] for name in names if name in state}
    yield
    for name in names:
        state.pop(name, None)
    state.update(saved)


@pytest.fixture(autouse=True)
def _default_signal_state():
    """Put the stop-signal handlers and the recorded signal back after every test.

    ``metawrap2.interrupt`` keeps the signal that stopped the process in a module global, and
    ``exit_code()`` reads it, so the exit code a test sees from the `run` driver depended on
    whether an earlier test had delivered a signal. The `run` and `cohort` drivers call
    ``install_handlers()`` as every module does, which also leaves real SIGTERM and SIGHUP
    handlers in the test process.
    """
    import signal

    from metawrap2 import interrupt

    saved_handlers = {}
    for name in interrupt.STOP_SIGNALS + ["SIGINT"]:
        signum = getattr(signal, name, None)
        if signum is not None:
            try:
                saved_handlers[signum] = signal.getsignal(signum)
            except (OSError, ValueError):  # pragma: no cover - platform dependent
                pass
    saved_received = interrupt.received()
    saved_installed = interrupt.handlers_installed()
    yield
    for signum, handler in saved_handlers.items():
        try:
            signal.signal(signum, handler)
        except (OSError, ValueError, TypeError):  # pragma: no cover - platform dependent
            pass
    interrupt._received = saved_received
    interrupt._installed = saved_installed


@pytest.fixture(autouse=True)
def _fixed_machine(request, monkeypatch):
    """Give every test the same cores, memory, GPUs and free disk, whatever the host.

    Several modules clamp to the machine (threads to cores, downloads to free disk), so without
    this the results would differ between a workstation and a CI runner.

    Tests that measure the real host mark themselves ``@pytest.mark.real_machine``. Tests that need
    a different machine monkeypatch on top of this, which takes precedence.
    """
    import collections
    import shutil

    from metawrap2 import limits

    if request.node.get_closest_marker("real_machine") is not None:
        # Put the real readers back rather than only declining to patch them. A test that measures
        # the host has to measure it even if something earlier in this worker left a stub behind,
        # and one did: a monkeypatch teardown that raised partway left this fixture's own lambdas
        # installed, and the test read 128 GiB of test machine where it had written 64 GiB of
        # cgroup limit to disk.
        monkeypatch.setattr(limits, "machine_cores", _REAL_MACHINE_CORES)
        monkeypatch.setattr(limits, "machine_memory_bytes", _REAL_MACHINE_MEMORY_BYTES)
        monkeypatch.setattr(limits, "machine_gpus", _REAL_MACHINE_GPUS)
        monkeypatch.setattr(shutil, "disk_usage", _REAL_DISK_USAGE)
        return

    monkeypatch.setattr(limits, "machine_cores", lambda: TEST_MACHINE_CORES)
    monkeypatch.setattr(limits, "machine_memory_bytes", lambda: TEST_MACHINE_MEMORY)
    monkeypatch.setattr(limits, "machine_gpus", lambda: 0)
    usage = collections.namedtuple("usage", "total used free")(*TEST_DISK)
    monkeypatch.setattr(shutil, "disk_usage", lambda _path: usage)
