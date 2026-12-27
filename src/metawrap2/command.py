"""Running external commands in MetaWrap2.

Everything about executing a tool goes through :class:`CommandRunner`:

* wrapping the command in a module's conda environment via **mamba** (``mamba run -n env``);
* honoring ``--dry-run`` (record and print the command, don't execute);
* streaming the child's stdout and stderr live to the user's screen **and** teeing them to
  ``run.stdout`` / ``run.stderr`` in the run's output directory (two reader threads, so the
  screen output is never blocked or interleaved into one stream);
* redirecting a command's stdout to a data file when that stdout *is* the output
  (``stdout_path=`` - e.g. ``bwa mem > x.sam``), keeping stderr separate;
* passing the configured database paths a tool reads from its environment (``GTDBTK_DATA_PATH``
  and others; see :data:`metawrap2.config.DB_ENV_VARS`);
* recording each command into the active provenance recorder;
* checking the exit code and raising a clear :class:`ToolError` on failure;
* cleaning up the child process group on Ctrl-C;
* telling MetaWrap2's own child scripts whether to report progress (``METAWRAP2_PROGRESS``), and
  handing a tool's output lines to an observer (:func:`observe_lines`), which is how
  :mod:`metawrap2.toolprogress` follows an assembler's stages.

Modules never call subprocess directly - they call :func:`run` (re-exported via
``modules._common``). There is one module-level :data:`runner` instance; the CLI and
``start_run`` configure it (dry-run, env manager, per-run log files, recorder).
"""

from __future__ import annotations

import os
import shlex
import shutil
import signal
import subprocess
import sys
import threading
from contextlib import contextmanager
from dataclasses import dataclass
from typing import (
    Callable,
    Dict,
    Iterator,
    List,
    Optional,
    Protocol,
    Sequence,
    TextIO,
    Tuple,
    Union,
)

from . import progress
from .logfilter import HEARTBEAT_SECONDS, Heartbeat, LogFilter
from .logging import log_tool_output


class Recorder(Protocol):
    """What the runner needs from a provenance recorder.

    A Protocol instead of importing RunRecorder, which avoids a circular import with provenance.
    """

    def record_command(self, cmd: str) -> None: ...


__all__ = [
    "CommandRunner",
    "EnvManagerMissing",
    "ToolError",
    "observe_lines",
    "run",
    "runner",
    "set_dry_run",
    "set_env_manager",
    "set_force",
    "set_heartbeat_seconds",
    "set_recorder",
    "set_resume",
    "set_run_logs",
    "set_skip_space_check",
    "set_skip_validation",
    "set_verbose_logs",
    "tool_path_in_env",
]

#: A function given each line a tool prints, on either stream, before any filtering.
LineObserver = Callable[[str], None]

_observers = threading.local()


@contextmanager
def observe_lines(observer: LineObserver) -> Iterator[None]:
    """Hand every line of the commands this thread runs inside the block to *observer*.

    Per thread, so commands run at the same time from other threads (``--parallel``) are not
    seen. The observer runs in the runner's reader threads; an exception from it is dropped and
    the observer is not called again for that command, so it can never fail the command.
    """
    stack = getattr(_observers, "stack", None)
    if stack is None:
        stack = _observers.stack = []
    stack.append(observer)
    try:
        yield
    finally:
        stack.remove(observer)


def _current_observers() -> List[LineObserver]:
    return list(getattr(_observers, "stack", None) or [])


def _echo(screen: TextIO, text: str) -> None:
    """Write tool output (or a heartbeat) to the screen, around a progress bar if one is drawn."""
    if progress.drawing() and screen in (sys.stderr, sys.stdout):
        progress.write(text, stream=screen)
    else:
        screen.write(text)
        screen.flush()


def child_progress_env() -> Dict[str, str]:
    """``METAWRAP2_PROGRESS`` for a child process, or nothing to leave it as inherited.

    A child's stderr is a pipe to this runner, so a MetaWrap2 script started by a module would
    report no progress by itself (see :func:`metawrap2.progress.mode`). When this process would
    show progress, the child is told to (``1``), and reports in plain lines that the runner
    echoes. When this process already has a bar running, the child is told not to (``0``), so
    the outer bar stays the only one. With progress off here nothing is set.
    """
    if progress.mode() == "off":
        return {}
    return {progress.ENV_VAR: "0" if progress.busy() else "1"}


@dataclass
class ToolError(RuntimeError):
    """Raised when an external tool exits non-zero."""

    tool: str
    returncode: int
    cmd: Sequence[str]
    log_tail: str = ""
    hint: str = ""

    def __str__(self) -> str:
        msg = ["%s failed (exit code %d)." % (self.tool, self.returncode)]
        msg.append("Command: " + " ".join(str(c) for c in self.cmd))
        if self.log_tail:
            msg.append("Last output:\n" + self.log_tail)
        if self.hint:
            msg.append("Hint: " + self.hint)
        return "\n".join(msg)


class EnvManagerMissing(RuntimeError):
    """Raised when a command needs a conda environment but the env manager is not on PATH.

    Raised while building the argv, so a pipeline stops at its first step with a clear message
    instead of a ``FileNotFoundError: 'mamba'`` from :func:`subprocess.Popen`.
    """

    def __init__(self, env_manager: str, env: str) -> None:
        super().__init__(
            "%s was not found, so tools cannot run inside their conda environment (%s).\n"
            "It was looked for on PATH, in $MAMBA_EXE and $CONDA_EXE, in [settings] env_manager "
            "and under %s. Non-login shells and most batch schedulers do not set PATH for "
            "conda. Set env_manager under [settings] in ~/.metawrap2/config.toml to the mamba or "
            "conda executable (for example ~/miniforge3/bin/mamba), export MAMBA_EXE, or add its "
            "directory to PATH. To run the tools already on PATH instead, set use_conda_envs = "
            "false under [settings]." % (env_manager, env, ", ".join(ENV_MANAGER_ROOTS))
        )
        self.env_manager = env_manager
        self.env = env


#: Conda installations looked in for mamba or conda when neither is on PATH, after $MAMBA_EXE,
#: $CONDA_EXE and ``[settings] env_manager``.
ENV_MANAGER_ROOTS = ("~/miniforge3", "~/mambaforge", "~/miniconda3", "~/anaconda3", "~/micromamba")

#: ``[settings] env_manager`` of the running module, set by :func:`set_configured_env_manager`.
_configured_env_manager = ""


def set_configured_env_manager(path: str) -> None:
    """Record ``[settings] env_manager`` (a path to mamba or conda, or empty for unset)."""
    global _configured_env_manager
    _configured_env_manager = path or ""


def _executable(path: str) -> Optional[str]:
    path = os.path.expanduser(path)
    return path if os.path.isfile(path) and os.access(path, os.X_OK) else None


def locate_env_manager(name: str) -> Optional[str]:
    """The executable that runs ``<manager> run -n env``, or None if none is found.

    *name* (``mamba``) on PATH is used as it is. Otherwise, in order: ``[settings] env_manager``,
    ``$MAMBA_EXE``, ``$CONDA_EXE``, then mamba and conda under the usual install locations
    (:data:`ENV_MANAGER_ROOTS`). A non-login shell or a batch job often has none of them on PATH.
    """
    if shutil.which(name):
        return name
    candidates = [_configured_env_manager, os.environ.get("MAMBA_EXE", "")]
    candidates.append(os.environ.get("CONDA_EXE", ""))
    for program in ("mamba", "conda"):
        for root in ENV_MANAGER_ROOTS:
            for sub in ("bin", "condabin"):
                candidates.append(os.path.join(root, sub, program))
    for candidate in candidates:
        found = _executable(candidate) if candidate else None
        if found:
            return found
    return None


def ensure_env_manager() -> bool:
    """Point the runner at an env manager, found off PATH if need be. False if there is none."""
    found = locate_env_manager(runner.env_manager)
    if found is None:
        return False
    if found != runner.env_manager:
        runner.configure(env_manager=found)
    return True


_RUN_FLAGS_CACHE: dict = {}


def _has_activation_hooks(prefix: str) -> bool:
    """Whether conda env *prefix* carries activation scripts.

    ``etc/conda/activate.d/*.sh`` is the only part of an activation that cannot be reproduced by
    putting the env's ``bin`` on ``PATH`` and setting ``CONDA_PREFIX``: a hook can export a
    database path, a library path or a tool's own configuration. An env with one is run through
    the env manager, which executes the hooks.
    """
    hook_dir = os.path.join(prefix, "etc", "conda", "activate.d")
    try:
        return any(name.endswith(".sh") for name in os.listdir(hook_dir))
    except OSError:
        return False


def _run_flags(env_manager: str) -> List[str]:
    """Extra flags for ``<env_manager> run`` so the child's output streams through live.

    ``--no-capture-output`` is a conda flag. mamba 2.x does not accept it and mis-parses it into
    the generated wrapper script, so every command fails with ``exec: --: invalid option``. mamba
    2.x streams output by default, so the flag is omitted when unsupported. The result is cached
    per process.
    """
    if env_manager in _RUN_FLAGS_CACHE:
        return _RUN_FLAGS_CACHE[env_manager]
    flags: List[str] = []
    try:
        helptext = (
            subprocess.run(
                [env_manager, "run", "--help"],
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=60,
                check=False,
            ).stdout
            or ""
        )
        if "--no-capture-output" in helptext:
            flags = ["--no-capture-output"]
    except (OSError, subprocess.SubprocessError):
        flags = []
    _RUN_FLAGS_CACHE[env_manager] = flags
    return flags


#: The configured heartbeat interval, read once per process on first use. Not at import, because
#: ``--config``/``$METAWRAP2_CONFIG`` are not known yet then; cached, because a module runs hundreds
#: of commands.
_CONFIGURED_HEARTBEAT: Optional[float] = None


def configured_heartbeat_seconds() -> float:
    """``[settings] heartbeat_seconds``, or the default when the config does not set it."""
    global _CONFIGURED_HEARTBEAT
    if _CONFIGURED_HEARTBEAT is None:
        from .config import load_settings

        # strict=False: config errors are reported when the run loads the config, and a key that
        # only controls a progress line must not fail a step.
        value = load_settings(strict=False).heartbeat_seconds
        _CONFIGURED_HEARTBEAT = HEARTBEAT_SECONDS if value is None else max(0.0, float(value))
    return _CONFIGURED_HEARTBEAT


_CONFIGURED_DATABASES: Optional[Dict[str, str]] = None


def configured_databases() -> Dict[str, str]:
    """``[databases]`` from the config file, read once per process. Empty if it cannot be read."""
    global _CONFIGURED_DATABASES
    if _CONFIGURED_DATABASES is None:
        from .config import load_settings

        try:
            _CONFIGURED_DATABASES = dict(load_settings(strict=False).databases)
        except Exception:  # noqa: BLE001 - config errors are reported when the run loads it
            _CONFIGURED_DATABASES = {}
    return _CONFIGURED_DATABASES


def database_env(databases: Dict[str, str]) -> Dict[str, str]:
    """The environment variables tools read their databases from, set from *databases*.

    Mapped by :data:`metawrap2.config.DB_ENV_VARS` (GTDB-Tk reads GTDBTK_DATA_PATH, CheckV
    CHECKVDB, ...). Passing them on every call means a rebuilt conda env, which loses its
    ``conda env config vars``, still finds its database. A configured value replaces the same
    variable in the user's shell, because the config is what `check` and `doctor` report.
    """
    from .config import DB_ENV_VARS

    return {var: databases[key] for key, var in DB_ENV_VARS.items() if databases.get(key)}


def _beat(heartbeat: Heartbeat, screen: Optional[TextIO], stop: threading.Event) -> None:
    """Print *heartbeat* lines to *screen* until *stop* is set.

    A separate thread, because the output pumps are blocked in ``pipe.readline`` while the tool is
    silent. The lines go to the screen only, never to ``run.stdout``/``run.stderr`` (see
    :class:`metawrap2.logfilter.Heartbeat`).
    """
    while not stop.is_set():
        stop.wait(heartbeat.tick_seconds)
        if stop.is_set():
            # Checked again after the wait, so no heartbeat follows the output of a finished step.
            return
        line = heartbeat.due()
        if line and screen is not None:
            _echo(screen, line)


def _pump(
    pipe,
    screen: Optional[TextIO],
    logfile,
    tail: Optional[list],
    log_filter: Optional[LogFilter] = None,
    stream_name: str = "stdout",
    observers: Optional[List[LineObserver]] = None,
) -> None:
    """Read *pipe* line by line, echoing to *screen* and appending to *logfile*/*tail*.

    *log_filter* collapses progress-bar redraws and caps runaway repeated messages (see
    :mod:`metawrap2.logfilter`). The error *tail* always gets the unfiltered line, so a ToolError
    shows what the tool last printed. *observers* get every line unfiltered (see
    :func:`observe_lines`).
    """
    watching = list(observers or [])
    try:
        for line in iter(pipe.readline, ""):
            if tail is not None:
                tail.append(line)
                if len(tail) > 25:
                    tail.pop(0)
            for observer in list(watching):
                try:
                    observer(line)
                except Exception:  # noqa: BLE001 - an observer must never stop the output
                    watching.remove(observer)
            shown = log_filter.feed(line) if log_filter is not None else line
            if shown is None:
                continue
            if screen is not None:
                _echo(screen, shown)
            if logfile is not None:
                logfile.write(shown)
                logfile.flush()
            # Also write it to the combined run log (metawrap2.log), in order with MetaWrap2's
            # own messages.
            log_tool_output(shown, stream_name)
    finally:
        pipe.close()


@dataclass
class CommandRunner:
    """Runs external commands with env-wrapping, logging, provenance, and dry-run."""

    env_manager: str = "mamba"  # program used for `... run -n env`
    dry_run: bool = False
    force: bool = False  # overwrite an existing MetaWrap2 output dir
    resume: bool = False  # reuse an existing output dir, skip finished steps
    recorder: Optional[Recorder] = None  # provenance RunRecorder (or None)
    run_stdout_path: Optional[str] = None
    run_stderr_path: Optional[str] = None
    verbose_logs: bool = False  # True disables log noise filtering
    skip_space_check: bool = False  # True disables the preflight disk-space estimate
    skip_validation: bool = False  # True bypasses input/intermediate file validation
    #: Seconds of silence before a progress heartbeat is printed; 0 turns them off. None uses the
    #: config file. Set it to override the config, as tests do.
    heartbeat_seconds: Optional[float] = None
    #: Database paths (config key -> path) to hand to tools as environment variables; see
    #: :func:`database_env`. None uses the running module's config, read by ``start_run``.
    databases: Optional[Dict[str, str]] = None

    # -- configuration --------------------------------------------------------------------

    def configure(self, **kw) -> None:
        for key, value in kw.items():
            if not hasattr(self, key):
                raise AttributeError("CommandRunner has no option %r" % key)
            setattr(self, key, value)

    def env_prefix(self, env: Optional[str]) -> List[str]:
        """argv prefix that runs a command inside conda env *env* (or [] if None).

        ``-n <name>`` resolves only against the active conda root, so an env created with
        ``mamba env create --prefix /somewhere/<name>`` cannot be entered that way even though it
        exists and works. Where the env is found outside the active root, ``-p <prefix>`` is used
        instead, which is how ``install-env`` already reports such an env (GitHub issue 11). A dry
        run keeps the ``-n`` form, because the printed plan must not embed this machine's paths.
        """
        if not env:
            return []
        # Not under a dry run, which should print the plan even with nothing installed.
        missing = not self.dry_run and shutil.which(self.env_manager) is None
        if missing and not ensure_env_manager():
            raise EnvManagerMissing(self.env_manager, env)
        return [self.env_manager, "run"] + _run_flags(self.env_manager) + self.env_selector(env)

    def env_selector(self, env: str) -> List[str]:
        """``["-n", env]`` or ``["-p", prefix]``: how the env manager is told which env to use.

        The one place that choice is made. :meth:`env_prefix` uses it for ``run``, and the
        helpers that enter an env outside :meth:`run` (:func:`capture_in_env`,
        :func:`tool_path_in_env`, the depth stage's samtools, the provenance package list) go
        through it too, so an env made with ``--prefix`` is found by all of them or by none.

        ``-p`` is used whenever the env's prefix is known and ``-n`` might not find it: outside
        the active conda root, or when there is no active root to compare with (a batch job that
        never activated conda), since ``-n`` then resolves against whatever root the env manager
        defaults to. A dry run keeps ``-n``, because the printed plan must not embed this
        machine's paths.
        """
        if self.dry_run:
            return ["-n", env]
        from . import config as _config

        prefix = _config.env_prefix(env)
        if prefix and (
            _config.active_conda_root() is None or not _config.prefix_in_active_root(prefix)
        ):
            return ["-p", prefix]
        return ["-n", env]

    def in_env(self, env: Optional[str], argv: List[str]) -> Tuple[List[str], Dict[str, str]]:
        """argv and extra environment for running *argv* inside conda env *env*.

        ``<env_manager> run -n env`` costs one conda activation per call, and the ``coverage``
        module launches one per sample, so a cohort pays that cost once per sample per tool. When
        the env itself holds the executable it is therefore run directly, with the env's ``bin``
        first on ``PATH`` and
        ``CONDA_PREFIX`` set, which is what an activation does that a tool can observe: a tool that
        shells out to a sibling in the same env still finds it. Anything the env does not hold - a
        shell builtin, a tool an activation hook puts on ``PATH``, an env this install cannot find -
        still goes through the env manager, so behaviour is unchanged wherever the shortcut does
        not apply.

        The shortcut is refused for any env carrying ``etc/conda/activate.d`` scripts. Those are
        the one thing an activation does that setting ``PATH`` and ``CONDA_PREFIX`` cannot
        reproduce: they can export a database path, a library path or a tool's own configuration,
        and skipping them fails late and quietly, after a tool has been handed work. A run of the
        naive form of this shortcut, without the ``PATH`` injection and without this check, left
        1,159 bins binned but unscoreable because CheckM2 could not find ``prodigal``, so the
        failure mode is measured rather than hypothetical.

        Dry runs keep the ``<env_manager> run`` form, because the printed plan is meant to be
        runnable by hand and must not embed this machine's env paths.
        """
        if not env or not argv or self.dry_run:
            return self.env_prefix(env) + argv, {}
        from .config import env_prefix as _env_location

        prefix = _env_location(env)
        if prefix and not _has_activation_hooks(prefix):
            binary = os.path.join(prefix, "bin", argv[0])
            if os.access(binary, os.X_OK):
                bin_dir = os.path.join(prefix, "bin")
                path = os.environ.get("PATH", "")
                return [binary] + list(argv[1:]), {
                    "PATH": bin_dir + os.pathsep + path if path else bin_dir,
                    "CONDA_PREFIX": prefix,
                }
        return self.env_prefix(env) + argv, {}

    # -- execution ------------------------------------------------------------------------

    def run(
        self,
        cmd: Union[str, Sequence[str]],  # noqa: UP007 - py3.8 target
        *,
        env: Optional[str] = None,
        tool: Optional[str] = None,
        stdout_path: Optional[str] = None,
        log_path: Optional[str] = None,  # backwards-compatible alias for stdout_path
        hint: str = "",
        check: bool = True,
        cwd: Optional[str] = None,
        extra_env: Optional[Dict[str, str]] = None,
    ) -> int:
        argv = shlex.split(cmd) if isinstance(cmd, str) else list(cmd)
        tool = tool or (argv[0] if argv else "external tool")
        stdout_path = stdout_path or log_path
        full, activation = self.in_env(env, argv)
        if activation:
            extra_env = {**activation, **(extra_env or {})}

        # The provenance record and the printed line always show the env-manager form, even when
        # the executable was resolved inside the env: that form is portable and reproducible by
        # hand, while an absolute path names this machine's conda install.
        recorded = shlex.join(
            ([self.env_manager, "run", "-n", env] + argv) if (env and activation) else full
        )
        if cwd:
            recorded = "cd %s && %s" % (shlex.quote(cwd), recorded)
        if stdout_path:
            recorded += " > " + shlex.quote(stdout_path)
        if self.recorder is not None:
            self.recorder.record_command(recorded)

        if self.dry_run:
            sys.stderr.write("[dry-run] %s\n" % recorded)
            return 0

        return self._execute(
            full,
            tool=tool,
            stdout_path=stdout_path,
            hint=hint,
            check=check,
            cwd=cwd,
            recorded=recorded,
            isolate_user_site=bool(env),
            extra_env=extra_env,
        )

    def _open_run_log(self, path: Optional[str], header: str):
        if not path:
            return None
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        fh = open(path, "a")  # noqa: SIM115 - closed in _execute's finally, spans the child
        fh.write(header)
        return fh

    def _child_env(
        self, isolate_user_site: bool, extra: Optional[Dict[str, str]] = None
    ) -> Optional[Dict[str, str]]:
        """The environment for the child process, or None to inherit this one unchanged.

        A tool running inside a conda env gets ``PYTHONNOUSERSITE=1``, because ``~/.local`` comes
        before the env on ``sys.path`` and overrides the env's pins. (AMBER's env pins matplotlib
        below 3.9; a matplotlib 3.11 in the user's site-packages was imported instead and crashed
        it.) Commands without an env are left alone, since a tool pip-installed into ``~/.local``
        is then the one the user meant.

        Every tool also gets the configured database paths it reads from the environment (see
        :func:`database_env`), and ``METAWRAP2_PROGRESS`` when this process shows progress (see
        :func:`child_progress_env`). *extra* is for a tool that needs a variable set for it
        specifically; see THREAD_LIMITS. It is applied last, so it wins.
        """
        databases = database_env(self._databases())
        reporting = child_progress_env()
        if not isolate_user_site and not extra and not databases and not reporting:
            return None
        child = dict(os.environ)
        child.update(databases)
        child.update(reporting)
        if isolate_user_site:
            child["PYTHONNOUSERSITE"] = "1"
        child.update(extra or {})
        return child

    def _databases(self) -> Dict[str, str]:
        """The database paths: set on the runner, else the running module's, else the config's."""
        if self.databases is not None:
            return self.databases
        recorded = getattr(self.recorder, "databases", None)
        if isinstance(recorded, dict):
            # start_run records the module's resolved config, including a --config file.
            return recorded
        return configured_databases()

    def _execute(
        self,
        full,
        *,
        tool,
        stdout_path,
        hint,
        check,
        cwd,
        recorded,
        isolate_user_site=False,
        extra_env=None,
    ) -> int:
        header = "\n$ %s\n" % recorded
        run_out = self._open_run_log(self.run_stdout_path, header)
        run_err = self._open_run_log(self.run_stderr_path, header)
        # A command whose stdout *is* the result goes straight to the file, unfiltered.

        # closed in the finally below.
        data_out = open(stdout_path, "w") if stdout_path else None  # noqa: SIM115
        interval = (
            self.heartbeat_seconds
            if self.heartbeat_seconds is not None
            else configured_heartbeat_seconds()
        )
        # One heartbeat shared by both streams, so output on either one counts.
        beat = Heartbeat(step=tool, interval=interval)
        out_filter = LogFilter(enabled=not self.verbose_logs, heartbeat=beat)
        err_filter = LogFilter(enabled=not self.verbose_logs, heartbeat=beat)
        stop_beating = threading.Event()
        beat_thread = threading.Thread(
            target=_beat, args=(beat, sys.stderr, stop_beating), daemon=True
        )
        tail: list = []
        threads: List[threading.Thread] = []
        observers = _current_observers()
        proc = None
        try:
            proc = subprocess.Popen(
                list(full),
                stdout=(data_out if data_out is not None else subprocess.PIPE),
                stderr=subprocess.PIPE,
                cwd=cwd,
                text=True,
                # A tool that prints one byte that is not UTF-8 must not stop the run with a
                # UnicodeDecodeError in a reader thread; the byte is shown as U+FFFD instead.
                encoding="utf-8",
                errors="replace",
                bufsize=1,
                env=self._child_env(isolate_user_site, extra_env),
                start_new_session=True,  # own process group, so Ctrl-C can kill the tree
            )
            # stderr always streams to the screen + run.stderr (+ tail for error messages)
            threads.append(
                threading.Thread(
                    target=_pump,
                    args=(
                        proc.stderr,
                        sys.stderr,
                        run_err,
                        tail,
                        err_filter,
                        "stderr",
                        observers,
                    ),
                    daemon=True,
                )
            )
            # stdout: to the screen + run.stdout, unless it was redirected to a data file
            if data_out is None:
                threads.append(
                    threading.Thread(
                        target=_pump,
                        args=(
                            proc.stdout,
                            sys.stdout,
                            run_out,
                            None,
                            out_filter,
                            "stdout",
                            observers,
                        ),
                        daemon=True,
                    )
                )
            for t in threads:
                t.start()
            if beat.enabled:
                beat_thread.start()
            rc = proc.wait()
            for t in threads:
                t.join()
        except KeyboardInterrupt:
            # Cover everything from Popen on, not just the wait: an interrupt while the output
            # pumps were starting used to leave the tool running as an orphan.
            if proc is not None:
                self._terminate(proc)
            raise
        finally:
            # Stop the heartbeat first, so none can be printed after the step's summary.
            stop_beating.set()
            if beat_thread.is_alive():
                beat_thread.join(timeout=beat.tick_seconds + 1.0)
            # Report what was collapsed, so the log shows that it was filtered.
            for fh, filt in ((run_out, out_filter), (run_err, err_filter)):
                if fh is None:
                    continue
                for line in filt.summary():
                    fh.write(line)
            for line in err_filter.summary():
                _echo(sys.stderr, line)
            for fh in (run_out, run_err, data_out):
                if fh is not None:
                    fh.close()

        if check and rc != 0:
            raise ToolError(
                tool=tool, returncode=rc, cmd=full, log_tail="".join(tail).rstrip(), hint=hint
            )
        return rc

    @staticmethod
    def _terminate(proc) -> None:
        try:
            os.killpg(os.getpgid(proc.pid), signal.SIGTERM)
        except (ProcessLookupError, PermissionError, OSError):
            proc.terminate()


# One shared instance the whole package uses; configured by the CLI and start_run().
runner = CommandRunner()


#: Environment that limits a tool's numerical libraries to the parallelism it was asked for.
#:
#: Numerical libraries size their thread pools from the core count, so a tool that forks N workers
#: doing linear algebra gets N x cores threads.
#:
#: Capping them took CONCOCT binning one CAMI2 sample from 29.9 CPU-hours to 23.8 (1.3x), with an
#: identical bin set.
#:
#: The same CONCOCT version with identical arguments and input costs 5.6 CPU-hours in a pipeline
#: whose environment has MKL and Python 2.7 instead of pthreads OpenBLAS and 3.12. The cap closes
#: about a fifth of that gap; the rest is in the compiled numerical stack and is not addressed here.
#:
#: For tools that fork and do array maths. Passed per tool, not set globally, because internally
#: threaded tools that do not fork need the opposite.
THREAD_LIMITS = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
}


def run(cmd, **kw) -> int:
    return runner.run(cmd, **kw)


def set_recorder(recorder) -> None:
    runner.configure(recorder=recorder)


def set_dry_run(value: bool) -> None:
    runner.configure(dry_run=bool(value))


def set_force(value: bool) -> None:
    runner.configure(force=bool(value))


def set_resume(value: bool) -> None:
    runner.configure(resume=bool(value))


def set_run_logs(stdout_path: Optional[str], stderr_path: Optional[str]) -> None:
    runner.configure(run_stdout_path=stdout_path, run_stderr_path=stderr_path)


def set_env_manager(name: str) -> None:
    runner.configure(env_manager=name)


def set_verbose_logs(value: bool) -> None:
    runner.configure(verbose_logs=bool(value))


def set_heartbeat_seconds(value: Optional[float]) -> None:
    """Override the heartbeat interval for this process. None restores the configured value."""
    runner.configure(heartbeat_seconds=None if value is None else max(0.0, float(value)))


def set_skip_space_check(value: bool) -> None:
    runner.configure(skip_space_check=bool(value))


def set_skip_validation(value: bool) -> None:
    runner.configure(skip_validation=bool(value))


_TOOL_PATH_CACHE: dict = {}


def tool_path_in_env(env: Optional[str], tool: str) -> str:
    """Absolute path to *tool* inside conda env *env* (or just *tool* if not found).

    MetaWrap2's Python helpers run in the host interpreter, but some call a tool that exists only
    in a module's conda env (blobology's gc_cov_annotate needs samtools). The absolute path lets
    them call it without relying on PATH. Cached per process.
    """
    if not env:
        return tool
    key = (env, tool)
    if key in _TOOL_PATH_CACHE:
        return _TOOL_PATH_CACHE[key]
    resolved = tool
    try:
        argv = runner.env_prefix(env) + ["bash", "-c", "command -v %s" % shlex.quote(tool)]
        out = subprocess.run(
            argv,
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=120,
            check=False,
        )
        candidate = (out.stdout or "").strip().splitlines()
        if out.returncode == 0 and candidate and os.path.isabs(candidate[-1]):
            resolved = candidate[-1]
    except (OSError, subprocess.SubprocessError, EnvManagerMissing):
        pass
    _TOOL_PATH_CACHE[key] = resolved
    return resolved


def capture_in_env(env: Optional[str], argv: Sequence[str], timeout: int = 120) -> str:
    """Run *argv* inside conda env *env* and return its stdout, or ``""`` if anything went wrong.

    For probing an env (for example, whether torch can see a GPU) to decide a flag. Errors are
    not reported: every caller has a fallback.

    The env is entered the way :meth:`CommandRunner.run` enters it (:meth:`CommandRunner.in_env`),
    so an env made with ``--prefix`` outside the active conda root is found. With a hand-built
    ``-n <name>`` such an env could not be entered, and every probe returned ``""``: an empty
    ``samtools view -H`` header, read by coverage and binning as a BAM with no contigs to rename.
    """
    try:
        full, extra = runner.in_env(env, list(argv)) if env else (list(argv), {})
        out = subprocess.run(
            full,
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=timeout,
            check=False,
            env=dict(os.environ, **extra) if extra else None,
        )
        return (out.stdout or "") if out.returncode == 0 else ""
    except (OSError, subprocess.SubprocessError, EnvManagerMissing):
        return ""
