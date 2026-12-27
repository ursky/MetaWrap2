"""`metawrap2 install-env [module ...] [--all]` - create per-module conda envs with mamba.

MetaWrap2 manages everything through conda environments but drives them with **mamba**
(much faster solves). This installer makes sure mamba is available (bootstrapping it once
via conda if needed), creates each module's small env from ``envs/<module>.yaml``, then
verifies what it built with ``metawrap2 test``.

Environments are built several at a time (``-t``), since each one solves and downloads
independently. Each env's solver output goes to its own log file, and a line is printed when each
env starts and finishes, with its duration.
"""

from __future__ import annotations

import concurrent.futures
import os
import platform
import shutil
import subprocess
import tempfile
import threading
import time
from typing import List, Optional, Tuple

from ..cliformat import make_parser
from ..command import run, runner
from ..config import (
    LEGACY_ENV_ALIASES,
    MODULE_ENVS,
    OPTIONAL_ENVS,
    conda_env_exists,
    env_prefix,
    explain_unknown_name,
    known_envs,
    prefix_in_active_root,
    resolve_env_name,
)

# Solving and downloading are independent per env, so parallel builds scale nearly linearly. The
# default is kept low for slow connections; raise it with -t.
DEFAULT_PARALLEL_ENVS = 4


def format_duration(seconds: float) -> str:
    """Format a duration as ``45s``, ``3m12s`` or ``1h04m``, for progress lines."""
    seconds = max(0.0, seconds)
    if seconds < 60:
        return "%.0fs" % seconds
    minutes, secs = divmod(int(seconds), 60)
    if minutes < 60:
        return "%dm%02ds" % (minutes, secs)
    hours, minutes = divmod(minutes, 60)
    return "%dh%02dm" % (hours, minutes)


def still_building_line(building: List[str], total: int) -> str:
    """``  still building: annotate, learned (2 of 12)``, or ``""`` when none is building."""
    if not building:
        return ""
    names = sorted(env.removeprefix("metawrap2-") for env in building)
    return "  still building: %s (%d of %d)" % (", ".join(names), len(names), total)


def envs_dir() -> str:
    """Locate the ``envs/`` directory of yaml environment specs.

    ``$METAWRAP2_ENVS_DIR`` takes precedence, for user-edited specs. Otherwise walk up from this
    file, which finds ``envs/`` in a source checkout, an editable install, or the installed
    package.
    """
    override = os.environ.get("METAWRAP2_ENVS_DIR")
    if override:
        return override
    here = os.path.dirname(os.path.abspath(__file__))
    for _ in range(6):
        cand = os.path.join(here, "envs")
        if os.path.isdir(cand):
            return cand
        parent = os.path.dirname(here)
        if parent == here:
            break
        here = parent
    # Fallback: the old repo-relative path, so an error names a plausible location.
    return os.path.normpath(os.path.join(os.path.dirname(__file__), "..", "..", "..", "envs"))


def _env_yaml(env: str) -> str:
    """Locate the yaml that builds conda environment *env*.

    Specs are named after the environment: env ``metawrap2-<basename>`` is built from
    ``<basename>.yaml``. This lets modules share an env; ``coverage`` uses ``metawrap2-bins``
    and has no ``coverage.yaml``.
    """
    base = env.removeprefix("metawrap2-")
    return os.path.join(envs_dir(), "%s.yaml" % base)


def _env_for(name: str) -> Optional[str]:
    """Alias for config.resolve_env_name, used by tests and callers here.

    Delegates instead of reimplementing; separate copies here and in `check` and `doctor` had
    diverged.
    """
    return resolve_env_name(name)


def default_run_envs(modules: List[str]) -> List[str]:
    """The separate envs a default run of *modules* uses, as install-env names.

    These are the OPTIONAL_ENVS that config.DEFAULT_OPTIONAL_ENVS assigns to a module (CheckM2
    for bin_refinement and reassemble_bins, the norm env for assembly, filter_reads, coverage and
    binning), and the learned-binner env when the default binning tier includes SemiBin2. Only
    module names count: an env's own name (``reads``, ``bins``) builds that env alone.
    """
    from ..config import DEFAULT_OPTIONAL_ENVS
    from ..modules.binning import DEFAULT_PRESET, PRESETS

    names: List[str] = []
    for key, users in DEFAULT_OPTIONAL_ENVS.items():
        if any(module in modules for module in users):
            names.append(key)
    if "binning" in modules:
        for binner in PRESETS[DEFAULT_PRESET]:
            env = OPTIONAL_ENVS.get(binner)
            name = env.removeprefix("metawrap2-") if env else None
            if name and name not in names:
                names.append(name)
    return names


def _with_default_run_envs(names: List[str]) -> List[str]:
    """*names* followed by the separate envs their default run uses and *names* does not cover."""
    covered = {resolve_env_name(name) for name in names}
    extra = []
    for name in default_run_envs(names):
        env = resolve_env_name(name)
        if env not in covered:
            covered.add(env)
            extra.append(name)
    if extra:
        print(
            "Also installing %s, which the default run of these modules uses. Name an env "
            "(for example `install-env reads`) to build only that env."
            % ", ".join(str(resolve_env_name(name)) for name in extra)
        )
    return list(names) + extra


def _resolve_or_explain(name: str) -> Optional[str]:
    """Like _env_for, but prints suggestions when the name is unknown."""
    env = _env_for(name)
    if env:
        if name in LEGACY_ENV_ALIASES:
            print(
                "'%s' was an environment name in MetaWrap2 2.0.x. Environments are now grouped by "
                "workflow; it is part of '%s', which will be installed." % (name, env)
            )
        return env
    for line in explain_unknown_name(name):
        print(line)
    return None


def ensure_mamba() -> bool:
    """Make sure `mamba` is on PATH; bootstrap it into the base env via conda if not.

    Returns True if mamba is available afterwards. This is the only place conda itself is used.
    """
    if shutil.which("mamba"):
        return True
    if not shutil.which("conda"):
        print(
            "Neither mamba nor conda was found on PATH. Install Miniforge "
            "(https://github.com/conda-forge/miniforge), which includes mamba, then re-run."
        )
        return False
    print("mamba not found; installing it into the base environment with conda (one-time)...")
    run(
        ["conda", "install", "-n", "base", "-y", "-c", "conda-forge", "mamba"],
        tool="conda",
        check=False,
    )
    return shutil.which("mamba") is not None


#: Lockfiles are per-platform: a build hash that exists for linux-64 does not for osx-arm64.
def lock_platform() -> str:
    """The conda platform tag for this machine, used in lockfile names."""
    machine = platform.machine().lower()
    system = platform.system().lower()
    arch = {"x86_64": "64", "amd64": "64", "aarch64": "aarch64", "arm64": "arm64"}.get(
        machine, machine
    )
    prefix = {"linux": "linux", "darwin": "osx", "windows": "win"}.get(system, system)
    return "%s-%s" % (prefix, arch)


def lock_path(module: str, plat: Optional[str] = None) -> str:
    """Where a module's lockfile lives: ``envs/locks/<module>.<platform>.lock``."""
    return os.path.join(envs_dir(), "locks", "%s.%s.lock" % (module, plat or lock_platform()))


def write_lockfile(module: str, env: str, plat: Optional[str] = None) -> Optional[str]:
    """Write an exact-build lockfile for an existing env. Returns the path, or None.

    Uses ``conda list --explicit --md5``, which lists the URL and checksum of every installed
    package. ``conda create --file`` recreates the env from it without conda-lock, and changes
    are readable in a diff.

    The env is selected by prefix when one can be found, because ``-n`` only searches the active
    conda root: an environment created with ``--prefix`` elsewhere (which the install docs
    describe as supported) reported "could not lock" under ``-n``.
    """
    manager = shutil.which("conda") or shutil.which("mamba") or shutil.which("micromamba")
    if not manager:
        return None
    prefix = env_prefix(env)
    select = ["-p", prefix] if prefix else ["-n", env]
    try:
        out = subprocess.run(
            [manager, "list"] + select + ["--explicit", "--md5"],
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=300,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    if out.returncode != 0 or "@EXPLICIT" not in (out.stdout or ""):
        return None
    path = lock_path(module, plat)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    header = (
        "# MetaWrap2 lockfile for the %s module (%s).\n"
        "# Exact builds of every package in the %s environment, for reproducing a run.\n"
        "# Generated with:  metawrap2 install-env %s --lock\n"
        "# Recreate with:  conda create -n %s --file %s\n"
        % (module, plat or lock_platform(), env, module, env, os.path.basename(path))
    )
    with open(path, "w") as fh:
        fh.write(header)
        fh.write(out.stdout)
    return path


#: Directory holding the vendored `mw2norm` source, its lockfile and its vendored crates.
_PKG = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MW2NORM_SRC = os.path.join(_PKG, "mw2norm")
MW2DEPTH_SRC = os.path.join(_PKG, "mw2depth")

#: The crates compiled into the norm env, as (tool, source). Both link only libc, so one toolchain
#: builds both and the binaries are usable from any env they are copied into. mw2depth has no
#: dependencies at all, so it needs no vendor tree.
VENDORED_RUST = (("mw2norm", MW2NORM_SRC), ("mw2depth", MW2DEPTH_SRC))

#: The env `mw2norm` is compiled into. Taken from the registry so an env rename follows, and read
#: as an env name because callers reach it under two names ("norm" and "mw2norm").
NORM_ENV = OPTIONAL_ENVS["mw2norm"]


def _build_crate(tool: str, source: str, env: str, fh) -> int:
    """Compile the vendored crate *tool* at *source* into *env*'s ``bin/``, output to *fh*.

    `mw2norm` is on no conda channel, so the norm env ships a Rust toolchain and the binary is
    built here instead of installed by the solver. ``--offline`` with the crates vendored beside
    the source means the compile needs no network, which is the case on a cluster node without an
    outbound route.

    The build runs with its working directory in `MW2NORM_SRC` rather than passing
    ``--manifest-path``. Cargo discovers ``.cargo/config.toml`` by walking up from the working
    directory and not from the manifest, so building from anywhere else silently ignores the source
    replacement that points at the vendored crates, and ``--offline`` then fails against the
    crates.io index. A machine with a warm cargo registry resolves anyway, which is what made this
    look like it worked.

    Cargo's output goes to a temporary ``CARGO_TARGET_DIR``, not to ``target/`` beside the
    source: the source is inside the installed package, which a system pip, a shared conda or a
    container image leaves unwritable by the user building the env.

    Returns the exit status of the first step that failed, or 0.
    """
    build_dir = tempfile.mkdtemp(prefix="metawrap2-%s-build-" % tool)
    try:
        return _build_crate_in(tool, source, env, fh, build_dir)
    finally:
        shutil.rmtree(build_dir, ignore_errors=True)


def _build_crate_in(tool: str, source: str, env: str, fh, build_dir: str) -> int:
    """:func:`_build_crate` with cargo's output in *build_dir*."""
    target = os.path.join(build_dir, "release", tool)
    # Selected as the runner selects envs, so a norm env outside the active conda root is found.
    select = runner.env_selector(env)
    build = [
        "mamba",
        "run",
        *select,
        "cargo",
        "build",
        "--release",
        "--offline",
    ]
    fh.write("$ cd %s && CARGO_TARGET_DIR=%s %s\n\n" % (source, build_dir, " ".join(build)))
    fh.flush()
    rc = subprocess.call(
        build,
        cwd=source,
        env=dict(os.environ, CARGO_TARGET_DIR=build_dir),
        stdout=fh,
        stderr=subprocess.STDOUT,
    )
    if rc != 0:
        return rc
    # `mamba run ... which` resolves inside the env, which is where the binary has to land for
    # `doctor` to find it and for the module to reach it the way it reaches every other tool.
    out = subprocess.run(
        [
            "mamba",
            "run",
            *select,
            "python",
            "-c",
            "import sys, os; print(os.path.dirname(sys.executable))",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    bindir = out.stdout.strip()
    if not bindir or not os.path.isdir(bindir):
        fh.write("\ncould not locate %s's bin directory to install %s into\n" % (env, tool))
        return 1
    dest = os.path.join(bindir, tool)
    fh.write("\n$ install %s -> %s\n" % (target, dest))
    shutil.copy2(target, dest)
    os.chmod(dest, 0o755)
    return 0


def build_mw2norm(env: str, fh) -> int:
    """Compile every vendored crate into *env*, returning the first non-zero status.

    The name is kept because `_create_one` calls it and because the norm env is still what the
    crates are built into. Both tools are built together: the toolchain is the expensive part and
    it is already here, so a second crate costs a compile rather than another 300 MB env.
    """
    for tool, source in VENDORED_RUST:
        rc = _build_crate(tool, source, env, fh)
        if rc != 0:
            return rc
    return 0


def _uncompiled_crates(env: str, prefix: Optional[str]) -> List[str]:
    """The vendored tools missing from *env*'s ``bin/``, when *env* is the one they compile into."""
    if env != NORM_ENV or not prefix or not os.path.isdir(os.path.join(prefix, "bin")):
        return []
    return [
        tool
        for tool, _source in VENDORED_RUST
        if not os.path.isfile(os.path.join(prefix, "bin", tool))
    ]


def _create_one(
    module: str, env: str, yaml: str, force: bool, log_dir: str, lock: Optional[str] = None
) -> Tuple[str, bool, str]:
    """Create one env, capturing its output to a log file. Returns (module, ok, log path).

    Output goes to a file because several builds run at once. The log path is reported on failure.
    """
    log = os.path.join(log_dir, "install-env-%s.log" % module)
    # A rebuild removes the env first: mamba 2.x's `env create` rejects --force ("The following
    # argument was not expected: --force").
    if lock:
        # An explicit lockfile names every package build, so no solve is needed.
        steps = [["mamba", "create", "-y", "-n", env, "--file", lock]]
    else:
        steps = [["mamba", "env", "create", "-y", "-f", yaml]]
    if force:
        steps.insert(0, ["mamba", "env", "remove", "-y", "-n", env])
    rc = 0
    with open(log, "w") as fh:
        for cmd in steps:
            fh.write("$ %s\n\n" % " ".join(cmd))
            fh.flush()
            rc = subprocess.call(cmd, stdout=fh, stderr=subprocess.STDOUT)
            # A failed `env remove` is not fatal (the env may not exist); a failed create is.
            # Matched on the word rather than on argv position, because the two create forms put
            # it in different places ("mamba env create" against "mamba create -y").
            if rc != 0 and "create" in cmd:
                break
        # The norm env is a toolchain, not the tool: the binary it exists for is compiled here.
        #
        # Gated on the env rather than on the name the caller typed. Both resolve to
        # metawrap2-norm, and `quickstart` passes "mw2norm" (the OPTIONAL_ENVS key), so a check
        # against "norm" built the toolchain and skipped the compile on every fresh install.
        if rc == 0 and env == NORM_ENV:
            rc = build_mw2norm(env, fh)
    return module, rc == 0, log


def main(argv: List[str]) -> int:
    ap = make_parser(
        prog="metawrap2 install-env",
        description="Create the per-module conda environments, several at a time.",
    )
    ap.add_argument("modules", nargs="*", help="modules whose envs to create")
    ap.add_argument(
        "--all",
        action="store_true",
        help="create every environment, including the opt-in ones (gtdbtk, eggnog, rgi, tracs, "
        "longasm, tiara, eukcc, the benchmark's amber). Several of these are large",
    )
    ap.add_argument("--no-test", action="store_true", help="don't verify envs after creating")
    ap.add_argument(
        "--force",
        action="store_true",
        help="recreate envs that already exist (default: leave them alone)",
    )
    ap.add_argument(
        "-t",
        "--threads",
        type=int,
        default=DEFAULT_PARALLEL_ENVS,
        help="how many environments to build at once (default %d). Each "
        "env solves and downloads independently. Use 1 for serial "
        "output that is easier to read." % DEFAULT_PARALLEL_ENVS,
    )
    ap.add_argument(
        "--lock",
        action="store_true",
        help="write an exact-build lockfile for each named module's existing "
        "environment into envs/locks/, instead of creating anything",
    )
    ap.add_argument(
        "--from-lock",
        action="store_true",
        help="create the environment(s) from their committed lockfiles instead "
        "of solving the yaml, which reproduces the exact builds",
    )
    ap.add_argument(
        "--log-dir",
        default=None,
        help="where to write per-env build logs (default: a temp directory)",
    )
    args = ap.parse_args(argv)
    # `--force` is also a global flag, which the CLI strips before this parser sees it, so check
    # both.
    force = args.force or runner.force

    # --all iterates env names, not modules, because several modules share an env. It includes
    # the separate envs, both those a default run uses (checkm2, learned) and those a flag selects.
    if args.all:
        modules = [env.removeprefix("metawrap2-") for env in sorted(known_envs())]
    else:
        modules = args.modules
    if not modules:
        ap.error("specify one or more modules, or --all")
    #: The names as typed, which the post-build check verifies. `doctor <module>` already probes
    #: the separate envs a module's default run uses.
    typed = list(modules)
    if not args.all and not args.lock:
        # A module's default run needs these, and `doctor` counts a missing one as a failure, so
        # `install-env assembly` without the norm env exited 1 after building the reads env.
        modules = _with_default_run_envs(modules)

    if args.lock:
        # Locking reads existing environments; it does not need mamba bootstrapped.
        rc = 0
        for module in modules:
            env = _resolve_or_explain(module)
            if env is None:
                rc = 1
                continue
            if not conda_env_exists(env):
                print("%s does not exist yet; create it before locking it." % env)
                rc = 1
                continue
            # Named after the env, not the name typed, so `--lock binning` and `--lock bins` write
            # the same file that --from-lock reads.
            path = write_lockfile(env.removeprefix("metawrap2-"), env)
            if path:
                print("wrote %s" % path)
            else:
                print("could not lock %s (is conda on PATH?)" % env)
                rc = 1
        return rc

    if not ensure_mamba():
        return 1

    rc = 0
    todo = []
    # Envs already handled in this run, whether queued or skipped as existing, so a shared env is
    # reported once.
    seen_envs = set()
    for module in modules:
        env = _resolve_or_explain(module)
        if env is None:
            rc = 1
            continue
        yaml = _env_yaml(env)
        if not os.path.isfile(yaml):
            print("No env file for module '%s' (%s); skipping." % (module, yaml))
            rc = 1
            continue
        if env in seen_envs:
            # Modules sharing an env; building it twice at once would write one prefix twice.
            print("%s is already covered by this run; skipping (%s shares it)." % (env, module))
            continue
        seen_envs.add(env)
        if conda_env_exists(env) and not force:
            # Print the prefix: `conda_env_exists` searches every conda installation on the
            # machine, so the existing env may belong to a different conda.
            where = env_prefix(env)
            uncompiled = _uncompiled_crates(env, where)
            if uncompiled:
                # The env was created and the compile failed (or predates a crate): a plain
                # re-run used to skip it as existing, so the compile was never retried.
                print(
                    "%s exists but %s %s not compiled into it; compiling."
                    % (env, " and ".join(uncompiled), "is" if len(uncompiled) == 1 else "are")
                )
                if runner.dry_run:
                    print("[dry-run] cargo build --release --offline (%s)" % ", ".join(uncompiled))
                    continue
                log_dir = args.log_dir or tempfile.mkdtemp(prefix="metawrap2-install-env-")
                os.makedirs(log_dir, exist_ok=True)
                log = os.path.join(log_dir, "install-env-%s-compile.log" % module)
                with open(log, "w") as fh:
                    if build_mw2norm(env, fh) != 0:
                        print("  FAILED  compiling into %s   -> %s" % (env, log))
                        rc = 1
                continue
            print(
                "%s already exists at %s; skipping (use --force to recreate)."
                % (env, where or "a location conda did not report")
            )
            if where and not prefix_in_active_root(where):
                print(
                    "    note: that prefix is not under the conda installation on your PATH, so "
                    "this environment was built by a different conda."
                )
            continue
        lock = None
        if args.from_lock:
            candidate = lock_path(env.removeprefix("metawrap2-"))
            if os.path.isfile(candidate):
                lock = candidate
            else:
                print(
                    "No %s lockfile for %s; solving %s instead, so the builds may differ."
                    % (lock_platform(), env, os.path.basename(yaml))
                )
        todo.append((module, env, yaml, lock))

    if todo and runner.dry_run:
        # The global --dry-run prints the commands without running them.
        for _module, env, yaml, lock in todo:
            if force:
                print("[dry-run] mamba env remove -y -n %s" % env)
            if lock:
                print("[dry-run] mamba create -y -n %s --file %s" % (env, lock))
            else:
                print("[dry-run] mamba env create -y -f %s" % yaml)
        return rc

    if not todo:
        print("Nothing to create.")
    else:
        log_dir = args.log_dir or tempfile.mkdtemp(prefix="metawrap2-install-env-")
        os.makedirs(log_dir, exist_ok=True)
        workers = max(1, min(args.threads, len(todo)))
        print(
            "Creating %d environment(s) with %d worker(s). Logs: %s\n"
            % (len(todo), workers, log_dir)
        )
        for module, env, _yaml, _lock in todo:
            print("  queued  %s  (%s)" % (env, module))
        print()

        total = len(todo)
        #: Envs whose build has started and not finished, for the line printed after each one ends.
        building: List[str] = []
        building_lock = threading.Lock()

        def build(
            position: int,
            module: str,
            env: str,
            yaml: str,
            lock: Optional[str],
            rebuild: bool = False,
        ) -> Tuple[str, bool, str]:
            """Create one env, printing when it starts and how long it took.

            Solver output goes to the per-env log, and this step can be long (29 minutes for
            eleven environments; a full quickstart builds fourteen), so start and finish lines
            show progress. Each line names its env, since workers interleave. Output is flushed
            because stdout is often a pipe (`tee`, `nohup`, CI).
            """
            print("  [%d/%d] %-22s solving..." % (position, total, env), flush=True)
            started = time.time()
            with building_lock:
                building.append(env)
            try:
                result = _create_one(module, env, yaml, force or rebuild, log_dir, lock)
            finally:
                with building_lock:
                    building.remove(env)
            _m, ok, log = result
            if ok:
                print(
                    "  [%d/%d] %-22s done in %s"
                    % (position, total, env, format_duration(time.time() - started)),
                    flush=True,
                )
            else:
                print(
                    "  [%d/%d] %-22s FAILED after %s   -> %s"
                    % (position, total, env, format_duration(time.time() - started), log),
                    flush=True,
                )
            return result

        def attempt(position: int, module: str, env: str, yaml: str, lock, rebuild=False) -> bool:
            try:
                return build(position, module, env, yaml, lock, rebuild)[1]
            except Exception as exc:  # noqa: BLE001 - keep building the other envs
                # build() did not print a result line in this case, so print one here.
                print("  FAILED  %s   -> %s" % (env, exc))
                return False

        queue = list(enumerate(todo, start=1))
        failed = []
        if workers > 1 and len(queue) > 1:
            # Parallel mamba processes share one package cache. The first build runs alone so the
            # channel indexes are downloaded once, not written by several processes at once.
            position, (m, e, y, lk) = queue.pop(0)
            if not attempt(position, m, e, y, lk):
                failed.append((position, (m, e, y, lk)))
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {
                pool.submit(attempt, i, m, e, y, lk): (i, (m, e, y, lk))
                for i, (m, e, y, lk) in queue
            }
            for future in concurrent.futures.as_completed(futures):
                if not future.result():
                    failed.append(futures[future])
                with building_lock:
                    line = still_building_line(building, total)
                if line:
                    print(line, flush=True)

        if failed and workers > 1:
            # Concurrent downloads into the shared package cache can leave a truncated index or a
            # missing archive; the same env usually builds when retried on its own.
            print(
                "\nRetrying %d environment(s) one at a time; builds running in parallel can "
                "collide in conda's package cache." % len(failed)
            )
            retried = []
            for position, (m, e, y, lk) in sorted(failed):
                if not attempt(position, m, e, y, lk, rebuild=env_prefix(e) is not None):
                    retried.append((position, (m, e, y, lk)))
            failed = retried
        if failed:
            rc = 1

    if not args.no_test:
        # Verify only names that resolved; otherwise `doctor` reports an unknown name as a
        # missing env. Module names are passed as typed; anything else (such as a 2.0.x alias
        # like "bin_refinement-checkm2", which doctor does not know) is passed as the resolved
        # env's base name.
        verifiable = []
        for name in typed:
            env = _env_for(name)
            if not env:
                continue
            verifiable.append(name if name in MODULE_ENVS else env.removeprefix("metawrap2-"))
        if verifiable:
            from .doctor import main as test_main

            print("\nVerifying the environment(s)...")
            if test_main(verifiable + ["--tools-only"]) != 0:
                rc = 1
    return rc
