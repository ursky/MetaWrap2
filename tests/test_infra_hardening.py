"""The lock, the scratch, the checkpoint, the manifest and the budget, on the paths that fail.

Each of these was documented to behave one way and behaved another when a run was stopped,
forced, or re-run with different parameters.
"""

import json
import os
import subprocess
import sys
import threading

import pytest

from metawrap2 import checkpoint, command, limits, manifest, runlock, scratch, utils

# --- the lock removes its own file, not whatever file is there -----------------------------


def test_a_finished_run_does_not_delete_a_forced_second_runs_lock(tmp_path):
    """`acquired` only recorded "I took it at some point", and nothing identified the file.

    Run A holds the lock; run B starts with --force and replaces it; A finishes and its
    release() removed B's file, so a third run could start beside B, which is the situation this
    module exists to prevent.
    """
    out = str(tmp_path / "out")
    first = runlock.RunLock(out)
    first.acquire()
    second = runlock.RunLock(out, force=True)
    assert second.acquire().startswith("--force")
    first.release()
    assert os.path.exists(runlock.lock_path(out)), "the first run deleted the second run's lock"
    assert runlock.read(out)["token"] == second.token
    second.release()
    assert not os.path.exists(runlock.lock_path(out))


def test_a_run_removes_its_own_lock(tmp_path):
    out = str(tmp_path / "out")
    lock = runlock.RunLock(out)
    lock.acquire()
    assert os.path.exists(runlock.lock_path(out))
    lock.release()
    assert not os.path.exists(runlock.lock_path(out))


def test_a_stale_lock_already_replaced_by_the_winner_is_honoured(tmp_path, monkeypatch):
    """Two runs that read the same stale record both decided to take it over.

    The O_EXCL create is atomic but read -> is_stale -> remove is not, so the loser removed the
    winner's fresh lock and created its own, and both ran.
    """
    out = str(tmp_path / "out")
    os.makedirs(out)
    stale = {"pid": 999999, "host": runlock.socket.gethostname(), "token": "stale"}
    with open(runlock.lock_path(out), "w") as fh:
        json.dump(stale, fh)
    monkeypatch.setattr(runlock, "is_stale", lambda record: record.get("token") == "stale")

    winner = runlock.RunLock(out)
    winner.acquire()  # removed the stale record and created its own

    # The loser read the stale record before the winner replaced it.
    loser = runlock.RunLock(out)
    with pytest.raises(runlock.LockHeld):
        loser._remove_if_still(stale)
        loser.acquire()
    assert runlock.read(out)["token"] == winner.token


def test_a_lock_file_something_keeps_recreating_is_reported_not_spun_on(tmp_path, monkeypatch):
    out = str(tmp_path / "out")
    os.makedirs(out)
    monkeypatch.setattr(runlock, "read", lambda _dir: {"token": "x"})
    monkeypatch.setattr(runlock, "is_stale", lambda _record: True)
    # The file is always there and always stale, so the create never wins.
    with open(runlock.lock_path(out), "w") as fh:
        fh.write("{}")
    calls = []
    real_remove = os.remove

    def remove_then_recreate(path):
        if path != runlock.lock_path(out):
            # The temporary file each create attempt writes and removes.
            real_remove(path)
            return
        calls.append(path)
        real_remove(path)
        with open(path, "w") as fh:
            fh.write("{}")

    monkeypatch.setattr(os, "remove", remove_then_recreate)
    with pytest.raises(runlock.LockHeld) as exc:
        runlock.RunLock(out).acquire()
    assert "keeps re-creating" in str(exc.value)
    assert len(calls) == runlock.TAKEOVER_ATTEMPTS


# --- scratch is removed however the run ends ----------------------------------------------


class _Settings:
    scratch_dir = ""


@pytest.fixture(autouse=True)
def _no_scratch_left_over():
    """Each test starts with no recorded scratch and leaves none, since the list is global."""
    scratch.forget_created()
    yield
    scratch.forget_created()


def test_a_scratch_directory_is_removed_when_the_step_fails(tmp_path):
    """The rmtree was on the straight-line success path, so a ToolError, an error(), Ctrl-C, a
    SIGTERM or the disk ceiling all skipped it.

    With `[settings] scratch_dir` on a cluster's node-local disk, hundreds of GB per failed
    assembly accumulated and nothing reclaimed them.
    """
    path = scratch.scratch_dir(_Settings(), str(tmp_path / "out"), "metaspades")
    with open(os.path.join(path, "corrected.fq"), "w") as fh:
        fh.write("x" * 1024)
    try:
        raise RuntimeError("the tool failed")
    except RuntimeError:
        assert scratch.cleanup() == [path]
    assert not os.path.exists(path)


def test_cleanup_removes_only_what_this_process_created(tmp_path):
    """A shared scratch_dir holds other runs' work, so the root is never removed wholesale."""
    root = str(tmp_path / "shared")
    mine = scratch.scratch_dir(_Settings(), str(tmp_path / "out"), "metaspades")
    theirs = os.path.join(root, "another_run")
    os.makedirs(theirs)
    scratch.cleanup()
    assert not os.path.exists(mine)
    assert os.path.isdir(theirs)


def test_cleanup_is_safe_to_call_twice(tmp_path):
    scratch.scratch_dir(_Settings(), str(tmp_path / "out"), "metaspades")
    assert scratch.cleanup()
    assert scratch.cleanup() == []


def test_a_real_device_number_does_not_collide_with_the_unreadable_fallback(tmp_path, monkeypatch):
    """`key = (st_dev, 0)` and `key = (len(checked), 0)` collided for st_dev 0, 1 or 2, silently
    dropping a second filesystem from the check."""
    first = tmp_path / "one"
    second = tmp_path / "two"
    for path in (first, second):
        path.mkdir()
    real_stat = os.stat

    def stat_with_low_device(path, *args, **kwargs):
        result = real_stat(path, *args, **kwargs)

        class _Result:
            st_dev = 0

            def __getattr__(self, name):
                return getattr(result, name)

        return _Result()

    monkeypatch.setattr(os, "stat", stat_with_low_device)
    _ok, message = scratch.check_space("binning", [], [str(first), str(second)])
    # Both targets report the same device, so one line is right; the point is that the fallback
    # key cannot masquerade as device 0.
    assert str(first) in message
    assert scratch.check_space("binning", [], [])[1].endswith("no target checked")


# --- the checkpoint knows what parameters produced a stage --------------------------------


def test_a_stage_rerun_with_different_parameters_is_not_reused(tmp_path):
    """A marker said only "this stage finished once".

    `catalogue`'s cluster step and `group_samples`' partition were reused under --resume even
    when the identity threshold or the grouper that produced them changed, so the output was the
    old parameters' and the run's record claimed the new ones.
    """
    out = str(tmp_path / "out")
    first = checkpoint.Checkpoint(out, resume=True)
    assert first.todo("cluster", params={"identity": 0.95}) is True
    first.done("cluster")

    same = checkpoint.Checkpoint(out, resume=True)
    assert same.todo("cluster", params={"identity": 0.95}) is False

    changed = checkpoint.Checkpoint(out, resume=True)
    assert changed.todo("cluster", params={"identity": 0.90}) is True
    assert changed.changed_parameters("cluster") is True


def test_the_parameter_digest_does_not_depend_on_dict_order():
    assert checkpoint.params_fingerprint({"a": 1, "b": 2}) == checkpoint.params_fingerprint(
        {"b": 2, "a": 1}
    )


def test_a_stage_that_declares_no_parameters_behaves_as_before(tmp_path):
    out = str(tmp_path / "out")
    first = checkpoint.Checkpoint(out, resume=True)
    assert first.todo("align_reads") is True
    first.done("align_reads")
    assert checkpoint.Checkpoint(out, resume=True).todo("align_reads") is False


def test_a_marker_from_a_version_that_kept_no_parameters_is_still_honoured(tmp_path):
    """Treating "cannot tell" as changed would re-run every stage of every study on upgrade."""
    out = str(tmp_path / "out")
    marker_dir = os.path.join(out, ".metawrap2", "steps")
    os.makedirs(marker_dir)
    with open(os.path.join(marker_dir, "cluster.done"), "w") as fh:
        json.dump({"status": "done", "dry_run": False}, fh)
    ckpt = checkpoint.Checkpoint(out, resume=True)
    assert ckpt.todo("cluster", params={"identity": 0.95}) is False


def test_resetting_the_markers_keeps_the_studys_own_state(tmp_path):
    """reset() removed <output>/.metawrap2, which is also where the study driver keeps
    run_steps/manifest.json and its generated Slurm scripts."""
    out = str(tmp_path / "study")
    state_dir = os.path.join(out, ".metawrap2", "run_steps")
    os.makedirs(state_dir)
    kept = os.path.join(state_dir, "manifest.json")
    with open(kept, "w") as fh:
        fh.write("{}")
    ckpt = checkpoint.Checkpoint(out, resume=False)
    ckpt.done("stage")
    assert os.path.isdir(ckpt.dir)
    ckpt.reset()
    assert not os.path.isdir(ckpt.dir)
    assert os.path.isfile(kept), "the study's resume state was deleted with the markers"


# --- the manifest ---------------------------------------------------------------------------


def test_describing_a_directory_whose_file_disappears_does_not_raise(tmp_path, monkeypatch):
    """describe() is called from the driver's `finally`; a FileNotFoundError there replaced the
    step's real status with a traceback and killed the driver after the work was done."""
    folder = tmp_path / "work"
    folder.mkdir()
    (folder / "a.bam").write_text("x")
    (folder / "tmp.0001.bam").write_text("y")
    real_getsize = os.path.getsize

    def getsize_losing_a_temp_file(path):
        if path.endswith("tmp.0001.bam"):
            raise FileNotFoundError(path)
        return real_getsize(path)

    monkeypatch.setattr(os.path, "getsize", getsize_losing_a_temp_file)
    entry = manifest.describe(str(folder))
    assert entry["kind"] == "directory" and entry["fingerprint"]


def test_describing_an_unreadable_directory_does_not_raise(tmp_path, monkeypatch):
    folder = tmp_path / "work"
    folder.mkdir()
    monkeypatch.setattr(os, "listdir", lambda _p: (_ for _ in ()).throw(PermissionError(_p)))
    entry = manifest.describe(str(folder))
    assert entry["kind"] == "directory" and entry["entries"] == 0


def test_a_step_is_not_skipped_when_its_recorded_key_differs(tmp_path):
    path = str(tmp_path / "manifest.json")
    produced = tmp_path / "out.txt"
    produced.write_text("x")
    book = manifest.Manifest(path)
    started = book.start("binning", ["cmd"], [], key=["binning", "--metabat2"])
    book.finish("binning", started, manifest.COMPLETED, outputs=[str(produced)])
    ok, reason = book.can_skip("binning", key=["binning", "--metabat2"])
    assert ok, reason
    ok, reason = book.can_skip("binning", key=["binning", "--concoct"])
    assert not ok and "different options" in reason
    assert "--concoct" in reason


def test_the_key_difference_names_what_changed_not_both_whole_lists():
    assert manifest._key_difference(["a", "-c", "70"], ["a", "-c", "50"]) == "was 70; now 50"


# --- the atomic text write ------------------------------------------------------------------


def test_a_text_file_is_moved_into_place_not_written_in_place(tmp_path):
    """A process killed during the write left run_config.json there and invalid, and the next
    start_run then refused the directory because it only tested os.path.isfile."""
    target = tmp_path / "run_config.json"
    utils.write_text_atomic(str(target), json.dumps({"dry_run": False}))
    assert json.loads(target.read_text()) == {"dry_run": False}
    # No temp file left behind.
    assert [p.name for p in tmp_path.iterdir()] == ["run_config.json"]


def test_a_failed_atomic_write_leaves_the_previous_file_and_no_temp(tmp_path, monkeypatch):
    target = tmp_path / "provenance.txt"
    target.write_text("the previous run")
    monkeypatch.setattr(
        os, "replace", lambda *a: (_ for _ in ()).throw(OSError("no space left on device"))
    )
    with pytest.raises(OSError):
        utils.write_text_atomic(str(target), "the new run")
    assert target.read_text() == "the previous run"
    assert [p.name for p in tmp_path.iterdir()] == ["provenance.txt"]


# --- the short temp directory ---------------------------------------------------------------


def test_a_real_directory_holding_the_short_name_is_not_used(tmp_path, monkeypatch):
    """Neither test matched, so the function returned a path that is not the caller's directory
    and CheckM1/SemiBin2 wrote their temp data somewhere else entirely."""
    fake_tmp = tmp_path / "tmp"
    fake_tmp.mkdir()
    monkeypatch.setattr(utils.tempfile, "gettempdir", lambda: str(fake_tmp))
    monkeypatch.setattr(utils, "MAX_TMPDIR_LEN", 1)  # force the symlink path
    real = tmp_path / "a_long_scratch_directory"
    digest = utils.hashlib.sha1(os.path.abspath(str(real)).encode()).hexdigest()[:8]
    (fake_tmp / ("mw2-tmp-" + digest)).mkdir()  # a real directory, not a symlink
    assert utils.short_tmpdir(str(real)) == str(real)


def test_two_steps_racing_for_the_same_short_name_both_get_it(tmp_path, monkeypatch):
    """os.path.exists -> os.symlink is a TOCTOU, and the loser raised FileExistsError."""
    fake_tmp = tmp_path / "tmp"
    fake_tmp.mkdir()
    monkeypatch.setattr(utils.tempfile, "gettempdir", lambda: str(fake_tmp))
    monkeypatch.setattr(utils, "MAX_TMPDIR_LEN", 1)
    real = tmp_path / "scratch"
    results = []
    errors = []

    def worker():
        try:
            results.append(utils.short_tmpdir(str(real)))
        except OSError as exc:  # pragma: no cover - FileExistsError was the defect
            errors.append(exc)

    threads = [threading.Thread(target=worker) for _ in range(8)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    assert not errors
    assert len(set(results)) == 1
    assert os.path.realpath(results[0]) == os.path.realpath(str(real))


# --- the budget reads this process's own cgroup ---------------------------------------------


@pytest.mark.real_machine
def test_a_nested_cgroup_path_is_read_not_only_the_hierarchy_root(tmp_path, monkeypatch):
    """Slurm's cgroup plugin and a plain systemd unit put the process in a nested path.

    The root file reads `max` and was discarded, so a step in a --mem=64G job on a 512 GB node
    resolved 512 GiB and passed `metaspades.py -m 409`, to be OOM-killed by the cgroup at 64.
    """
    root = tmp_path / "cgroup"
    nested = root / "system.slice" / "slurmstepd.scope" / "job_123"
    nested.mkdir(parents=True)
    (root / "memory.max").write_text("max\n")
    (nested / "memory.max").write_text(str(64 * 1024**3) + "\n")
    monkeypatch.setattr(limits, "CGROUP_ROOT", str(root))
    monkeypatch.setattr(
        limits,
        "_own_cgroup_paths",
        lambda leaf, controller="": [
            str(nested / leaf),
            str(root / "system.slice" / leaf),
            str(root / leaf),
        ],
    )
    monkeypatch.setattr(
        os, "sysconf", lambda name: 4096 if name == "SC_PAGE_SIZE" else 512 * 1024**3 // 4096
    )
    assert limits.machine_memory_bytes() == 64 * 1024**3


@pytest.mark.real_machine
def test_the_cgroup_paths_run_from_this_processs_own_cgroup_up_to_the_root(tmp_path, monkeypatch):
    proc = tmp_path / "cgroup"
    proc.write_text("0::/system.slice/slurmstepd.scope/job_7\n")
    real_open = open

    def open_reading_our_proc_file(path, *args, **kwargs):
        if path == "/proc/self/cgroup":
            return real_open(str(proc), *args, **kwargs)
        return real_open(path, *args, **kwargs)

    monkeypatch.setattr("builtins.open", open_reading_our_proc_file)
    paths = limits._own_cgroup_paths("memory.max")
    assert paths[0] == os.path.join(
        limits.CGROUP_ROOT, "system.slice", "slurmstepd.scope", "job_7", "memory.max"
    )
    assert paths[-1] == os.path.join(limits.CGROUP_ROOT, "memory.max")
    assert len(paths) == len(set(paths)), "a path is listed twice"


def test_a_gpu_name_holding_a_comma_does_not_shift_the_numbers():
    """nvidia-smi's CSV is unquoted, so every later field was read from the wrong cell."""
    state = limits.parse_gpu_query("0, GPU-abc, Tesla T4, Inc, 10 %, 16000 MiB, 15000 MiB")[0]
    assert state.name == "Tesla T4, Inc"
    assert state.utilisation_percent == 10
    assert state.memory_total_mb == 16000 and state.memory_free_mb == 15000


# --- [settings] values are checked -----------------------------------------------------------


def test_a_non_numeric_threads_setting_is_a_config_problem_not_a_traceback(tmp_path):
    """`threads = "eight"` raised a bare ValueError out of load_settings, so the CLI printed a
    traceback instead of the ConfigError it formats."""
    from metawrap2 import config

    path = tmp_path / "metawrap2.toml"
    path.write_text('[settings]\nthreads = "eight"\n')
    problems, _notes = config.check_config({"settings": {"threads": "eight"}}, str(path))
    assert any("settings.threads" in p and "must be a number" in p for p in problems)
    with pytest.raises(config.ConfigError):
        config.load_settings(str(path))
    # Not strict: the value is dropped rather than raising, so a step still runs.
    assert config.load_settings(str(path), strict=False).threads is None


@pytest.mark.parametrize("value", [0, -4])
def test_a_threads_setting_below_one_is_a_config_problem(tmp_path, value):
    """`-4` surfaced as an error naming a --threads flag the user never passed, and `0` was
    silently swallowed by `settings.threads or budget.threads`."""
    from metawrap2 import config

    path = tmp_path / "metawrap2.toml"
    path.write_text("[settings]\nthreads = %d\n" % value)
    problems, _notes = config.check_config({"settings": {"threads": value}}, str(path))
    assert any("settings.threads" in p and "at least" in p for p in problems)
    assert config.load_settings(str(path), strict=False).threads is None


def test_a_good_threads_setting_is_still_read(tmp_path):
    from metawrap2 import config

    path = tmp_path / "metawrap2.toml"
    path.write_text("[settings]\nthreads = 12\n")
    assert config.load_settings(str(path)).threads == 12


def test_a_non_numeric_heartbeat_setting_is_reported(tmp_path):
    from metawrap2 import config

    path = tmp_path / "metawrap2.toml"
    path.write_text('[settings]\nheartbeat_seconds = "soon"\n')
    problems, _notes = config.check_config({"settings": {"heartbeat_seconds": "soon"}}, str(path))
    assert any("heartbeat_seconds" in p for p in problems)


# --- a BAM is reused only when its sort finished ---------------------------------------------


def test_a_bam_with_no_completion_marker_is_not_reused(tmp_path):
    """samtools sort writes the BAM in place, so a step killed mid-sort leaves a truncated file
    with no BGZF end-of-file block, and "the path exists" accepted it.

    The depth computation then read short coverage for the tail contigs and the binners binned
    on that, with exit code 0.
    """
    from metawrap2.modules import _common

    bam = tmp_path / "A.bam"
    bam.write_bytes(b"BAM\x01truncated")
    assert _common.bam_is_complete(str(bam)) is False
    with open(str(bam) + _common.BAM_MARKER, "w") as fh:
        fh.write("done\n")
    assert _common.bam_is_complete(str(bam)) is True


def test_an_empty_bam_is_not_reused_even_with_a_marker(tmp_path):
    from metawrap2.modules import _common

    bam = tmp_path / "A.bam"
    bam.write_bytes(b"")
    with open(str(bam) + _common.BAM_MARKER, "w") as fh:
        fh.write("done\n")
    assert _common.bam_is_complete(str(bam)) is False


def test_a_marker_older_than_its_bam_is_not_trusted(tmp_path):
    """A BAM rewritten after the marker was written is a new, unfinished one."""
    from metawrap2.modules import _common

    bam = tmp_path / "A.bam"
    bam.write_bytes(b"BAM\x01")
    marker = str(bam) + _common.BAM_MARKER
    with open(marker, "w") as fh:
        fh.write("done\n")
    os.utime(marker, (0, 0))
    assert _common.bam_is_complete(str(bam)) is False


def test_a_missing_bam_is_not_reused(tmp_path):
    from metawrap2.modules import _common

    assert _common.bam_is_complete(str(tmp_path / "nothing.bam")) is False


# --- the child process the driver waits for --------------------------------------------------


def test_run_measured_hands_the_child_to_its_caller():
    """The driver's main thread needs the child to kill it: run_measured blocks in os.wait4 on a
    worker thread, where no KeyboardInterrupt is ever delivered."""
    from metawrap2 import usage

    seen = []
    rc, _usage = usage.run_measured(
        [sys.executable, "-c", "pass"],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        on_child=seen.append,
    )
    assert rc == 0
    assert len(seen) == 1 and isinstance(seen[0], subprocess.Popen)


# --- a plain-text file named .gz ------------------------------------------------------------


def test_a_file_named_gz_that_holds_plain_text_is_flagged(tmp_path):
    """The same class of error the check exists to catch, in the other direction: the tools
    decide by the suffix and failed on an invalid gzip stream several modules later, with no
    message naming the file."""
    from metawrap2 import validate

    path = tmp_path / "reads_1.fastq.gz"
    path.write_text("@r\nACGT\n+\nIIII\n")
    problem = validate.compression_mismatch(str(path))
    assert problem and "holds no gzip stream" in problem


def test_a_plain_file_named_plainly_is_accepted(tmp_path):
    from metawrap2 import validate

    path = tmp_path / "reads_1.fastq"
    path.write_text("@r\nACGT\n+\nIIII\n")
    assert validate.compression_mismatch(str(path)) is None


def test_pigz_error_output_does_not_have_to_fit_a_pipe_buffer(tmp_path, monkeypatch):
    """stderr was a pipe that was read only after stdout reached EOF, so a pigz that emitted
    more than ~64 KB of warnings blocked while the parent blocked reading stdout.

    That is what a concatenated download with many trailing-garbage complaints produces, which
    is the corruption this function exists to detect.
    """
    from metawrap2 import validate

    path = tmp_path / "reads.fastq.gz"
    path.write_bytes(b"\x1f\x8b" + b"\x00" * 64)
    chatty = tmp_path / "pigz"
    chatty.write_text(
        "#!/bin/sh\n"
        "i=0\n"
        "while [ $i -lt 4000 ]; do echo 'pigz: warning: trailing garbage ignored' >&2;"
        " i=$((i+1)); done\n"
        "echo '@r'; echo ACGT; echo +; echo IIII\n"
        "exit 0\n"
    )
    chatty.chmod(0o755)
    monkeypatch.setattr(validate.shutil, "which", lambda _name: str(chatty))
    monkeypatch.setattr(validate, "detect_compression", lambda _p: "gzip")
    first, count, ends = validate._scan_lines(str(path))
    assert first == "@r" and count == 4 and ends is True


def test_a_pigz_that_fails_is_reported_with_its_message(tmp_path, monkeypatch):
    from metawrap2 import validate

    path = tmp_path / "reads.fastq.gz"
    path.write_bytes(b"\x1f\x8b" + b"\x00" * 64)
    broken = tmp_path / "pigz"
    broken.write_text("#!/bin/sh\necho 'pigz: skipping: invalid compressed data' >&2\nexit 1\n")
    broken.chmod(0o755)
    monkeypatch.setattr(validate.shutil, "which", lambda _name: str(broken))
    monkeypatch.setattr(validate, "detect_compression", lambda _p: "gzip")
    with pytest.raises(OSError) as exc:
        validate._scan_lines(str(path))
    assert "invalid compressed data" in str(exc.value)


# --- the runner's own options are not left changed -------------------------------------------


def test_this_file_leaves_the_runner_as_it_found_it():
    """The autouse fixture in conftest restores the runner; asserted here because these tests
    read force() and dry_run() through it."""
    assert command.runner.force is False


# --- the budget is divided in one place ------------------------------------------------------


def test_the_driver_and_the_budget_divide_the_same_way():
    """run.py reimplemented `max(1, total // workers)` inline beside Budget.per_worker, so there
    were two implementations of the same arithmetic."""
    budget = limits.Budget(
        threads=32,
        memory_bytes=128 * 1024**3,
        disk_fraction=0.7,
        gpus=2,
        disk_check_interval=60,
        machine_cores=32,
        machine_memory_bytes=128 * 1024**3,
        machine_gpus=2,
    )
    per = budget.per_worker(3)
    assert per.threads == limits.share(32, 3) == 10
    assert per.memory_bytes == limits.share(128 * 1024**3, 3)
    assert per.gpus == limits.share(2, 3, minimum=0) == 0


def test_more_workers_than_threads_still_gets_one_thread_each():
    assert limits.share(2, 8) == 1


def test_dividing_by_no_workers_is_refused():
    with pytest.raises(limits.LimitsError):
        limits.share(8, 0)


# --- -t all means the budget, not os.cpu_count -----------------------------------------------


def test_threads_all_resolves_to_the_budget_without_a_warning(monkeypatch):
    """`-t all` used os.cpu_count(), which ignores CPU affinity and the cgroup quota that
    machine_cores exists to read, and then looked like an oversized explicit request: every
    normal machine printed "Asked for 16 threads but the budget allows 8"."""
    import argparse

    from metawrap2.config import Settings
    from metawrap2.modules import _common

    said = []
    monkeypatch.setattr(_common, "warning", said.append)
    args = argparse.Namespace(threads=_common._threads_value("all"))
    assert args.threads == _common.THREADS_ALL
    resolved = _common.resolve_threads(args, Settings())
    # The conftest machine is 32 cores and the default thread fraction is 0.5.
    assert resolved == limits.resolve(Settings().limits).threads == 16
    assert args.threads == resolved
    assert said == [], "the flag's own documented meaning produced a warning"


def test_an_oversized_explicit_thread_request_still_warns(monkeypatch):
    import argparse

    from metawrap2.config import Settings
    from metawrap2.modules import _common

    said = []
    monkeypatch.setattr(_common, "warning", said.append)
    _common.resolve_threads(argparse.Namespace(threads=512), Settings())
    assert any("512" in m for m in said)


def test_threads_must_still_be_a_number_or_all():
    from metawrap2.modules import _common

    with pytest.raises(ValueError):
        _common._threads_value("some")


# --- --skip-validation keeps the post-condition check ----------------------------------------


def test_skip_validation_still_catches_a_tool_that_wrote_nothing(tmp_path, monkeypatch):
    """The flag is documented as skipping "input/intermediate file validation".

    expect_produced is the post-condition on a tool that exited 0 ("The step failed without
    reporting an error"), and turning it off let a tool that wrote nothing pass to the next
    module. A user who sets the flag after one false positive on a FASTQ lost that too.
    """
    from metawrap2.modules import _common

    empty = tmp_path / "scaffolds.fasta"
    empty.write_text("")
    command.set_skip_validation(True)
    with pytest.raises(SystemExit):
        _common.expect_produced(str(empty), "the assembly")


def test_skip_validation_drops_the_format_check(tmp_path):
    """Which is what the flag is for: a file that is there and non-empty passes, even when its
    FASTA structure would be refused."""
    from metawrap2.modules import _common

    odd = tmp_path / "scaffolds.fasta"
    odd.write_text("not a fasta at all\n")
    command.set_skip_validation(True)
    _common.expect_produced(str(odd), "the assembly")  # no SystemExit


def test_without_the_flag_a_malformed_fasta_is_refused(tmp_path):
    from metawrap2.modules import _common

    odd = tmp_path / "scaffolds.fasta"
    odd.write_text("not a fasta at all\n")
    with pytest.raises(SystemExit):
        _common.expect_produced(str(odd), "the assembly")
