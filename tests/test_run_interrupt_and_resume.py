"""Stopping a study, and what a resume does with the steps it finds.

Covers the driver's side of interrupt handling (the handlers it installs, cancelling a stage,
killing the child it waits for, the status it records and the exit code) and the per-step
``--resume``/``--force`` decision.
"""

import os
import signal
import subprocess
import sys
import threading

import pytest

from metawrap2 import interrupt
from metawrap2.commands import run as driver
from metawrap2.manifest import COMPLETED, INTERRUPTED, Manifest


def _layout(tmp_path):
    return driver.Layout(str(tmp_path / "study"))


def _step(name="read_qc:A", module="read_qc", argv=("-o", "out")):
    return driver.Step(name=name, module=module, argv=list(argv), parallel_group=module)


# --- the handlers the driver relies on ----------------------------------------------------


def test_the_run_driver_installs_the_stop_signal_handlers(tmp_path, monkeypatch):
    """A scheduler SIGTERMs the driver, not the modules, so the driver must handle it itself.

    Without this the driver died at default disposition: no `finally` ran, the steps in flight
    stayed recorded as `running`, and their children were left as orphans.
    """
    installed = []
    monkeypatch.setattr(interrupt, "install_handlers", lambda *a, **k: installed.append(True) or {})
    monkeypatch.setattr(driver, "_interrupt", interrupt)
    _run_main(tmp_path, monkeypatch)
    assert installed == [True]


def _run_main(tmp_path, monkeypatch, extra_argv=(), cohort=False):
    """Run the driver far enough to resolve everything, executing no step."""
    sheet = tmp_path / "samples.toml"
    sheet.write_text(
        '[settings]\nsteps = ["assembly"]\n\n[[samples]]\nname = "A"\n'
        'r1 = "a_1.fq"\nr2 = "a_2.fq"\n'
    )
    seen = {}

    def fake_execute(steps, layout, study, threads, jobs, config, flags, state, dry, **kwargs):
        seen.update(flags=list(flags), steps=steps, state=state)
        return 0

    monkeypatch.setattr(driver, "execute", fake_execute)
    monkeypatch.setattr(driver, "preflight_databases", lambda *a: None)
    rc = driver.main([str(sheet), "-o", str(tmp_path / "out"), *extra_argv], cohort=cohort)
    assert rc == 0
    return seen


# --- cancelling a stage -------------------------------------------------------------------


class _WatchedCancellation(driver.Cancellation):
    """A Cancellation that says when the step's child has started."""

    def __init__(self):
        super().__init__()
        self.started = threading.Event()

    def register(self, child):
        super().register(child)
        self.started.set()


def test_a_step_whose_stage_was_cancelled_does_not_start(tmp_path):
    cancellation = driver.Cancellation()
    cancellation.cancel()
    _step_back, status, _log = driver.run_step(
        _step(), _layout(tmp_path), 4, None, [], False, cancellation=cancellation
    )
    assert status == INTERRUPTED
    # Nothing ran, so there is no log directory either.
    assert not os.path.isdir(_layout(tmp_path).log_dir)


def test_cancelling_terminates_a_child_that_is_already_running():
    cancellation = driver.Cancellation()
    child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
    try:
        cancellation.register(child)
        cancellation.cancel()
        assert child.wait(timeout=30) != 0
    finally:
        if child.poll() is None:  # pragma: no cover - only if terminate failed
            child.kill()
            child.wait()


def test_a_child_registered_after_the_cancel_is_terminated_at_once():
    """A step whose Popen was in flight when the stage was cancelled must not survive it."""
    cancellation = driver.Cancellation()
    cancellation.cancel()
    child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
    try:
        cancellation.register(child)
        assert child.wait(timeout=30) != 0
    finally:
        if child.poll() is None:  # pragma: no cover - only if terminate failed
            child.kill()
            child.wait()


@pytest.mark.skipif(os.name != "posix", reason="process termination is checked on POSIX")
def test_a_terminated_step_is_recorded_as_interrupted_not_failed(tmp_path):
    """The manifest must say what happened, and `status` has no row the driver cannot produce.

    The child is in the driver's process group and exits non-zero when it is stopped, so the
    worker thread read it as a failure and wrote `failed`, while the message on screen said the
    step was recorded as interrupted. `metawrap2 status` then showed FAILED for a step the user
    merely stopped.
    """
    layout = _layout(tmp_path)
    os.makedirs(layout.log_dir, exist_ok=True)
    state = driver.StepState(layout, resume=False)
    step = _step(name="assembly", module="assembly", argv=["-o", str(tmp_path / "ASSEMBLY")])
    cancellation = _WatchedCancellation()
    argv = [sys.executable, "-c", "import time; time.sleep(60)"]
    result = {}

    def worker():
        result["value"] = driver._run_step_process(
            step, layout, argv, dict(os.environ), 4, False, state, None, None, cancellation
        )

    thread = threading.Thread(target=worker)
    thread.start()
    assert cancellation.started.wait(timeout=30), "the step's child never started"
    cancellation.cancel()
    thread.join(timeout=60)
    assert not thread.is_alive()

    _step_back, status, _log = result["value"]
    assert status == INTERRUPTED
    recorded = Manifest(os.path.join(layout.state_dir, "manifest.json")).step("assembly")
    assert recorded is not None and recorded.status == INTERRUPTED


def test_an_interrupt_leaves_the_queued_steps_of_the_stage_unrun(tmp_path, monkeypatch):
    """Leaving the thread pool drains its queue, so the rest of the stage used to run anyway.

    Ten samples at ``-j 2``: the two running children aborted and the eight queued steps then
    started, ran for hours, and only then did the driver print "Interrupted".
    """
    layout = _layout(tmp_path)
    study = driver.Study(samples=[driver.Sample(name=n, r1="%s.fq" % n) for n in "ABC"])
    steps = [_step(name="read_qc:%s" % n) for n in "ABC"]
    state = driver.StepState(layout, resume=False)
    calls = []

    def fake_run_step(step, *args, **kwargs):
        calls.append(step.name)
        if len(calls) == 1:
            raise KeyboardInterrupt
        return step, COMPLETED, "log"

    monkeypatch.setattr(driver, "run_step", fake_run_step)
    monkeypatch.setattr(driver, "comm", lambda *a: None)
    monkeypatch.setattr(driver, "warning", lambda *a: None)
    monkeypatch.setattr(driver, "announcement", lambda *a: None)
    rc = driver.execute(steps, layout, study, 8, 1, None, [], state, True)
    assert rc == 130
    assert calls == ["read_qc:A"], "a queued step started after the interrupt"


def test_a_signalled_run_exits_with_the_signal_number_not_a_fixed_130(tmp_path, monkeypatch):
    """cli.main documents 128 + signum for a scheduler's SIGTERM; the driver returned 130."""
    layout = _layout(tmp_path)
    study = driver.Study(samples=[driver.Sample(name="A", r1="a.fq")])
    steps = [_step(name="read_qc:A")]
    state = driver.StepState(layout, resume=False)
    monkeypatch.setattr(interrupt, "_received", signal.SIGTERM)
    monkeypatch.setattr(
        driver, "run_step", lambda *a, **k: (_ for _ in ()).throw(interrupt.Stopped(signal.SIGTERM))
    )
    for name in ("comm", "warning", "announcement"):
        monkeypatch.setattr(driver, name, lambda *a: None)
    assert driver.execute(steps, layout, study, 8, 1, None, [], state, True) == 128 + int(
        signal.SIGTERM
    )


# --- which flags a step's own process gets ------------------------------------------------


def test_a_step_redone_from_scratch_gets_force_instead_of_resume():
    """--resume is the one global flag whose right value differs per step.

    A step the driver re-runs because its inputs changed must not be told to reuse its own stage
    markers: the child skipped every finished stage, exited 0 having recomputed nothing, and the
    manifest then recorded the step as completed against the new input fingerprints.
    """
    assert driver.step_flags(["--resume", "--verbose-logs"], from_scratch=True) == [
        "--verbose-logs",
        "--force",
    ]
    # A step that was interrupted or failed keeps --resume, which is what continues it.
    assert driver.step_flags(["--resume", "--verbose-logs"], from_scratch=False) == [
        "--resume",
        "--verbose-logs",
    ]


def test_force_is_not_added_twice():
    assert driver.step_flags(["--force"], from_scratch=True) == ["--force"]


def test_redo_from_scratch_is_only_for_a_step_that_had_completed(tmp_path):
    layout = _layout(tmp_path)
    state = driver.StepState(layout, resume=True)
    step = _step(name="read_qc:A")
    assert state.redo_from_scratch(step) is False  # no record at all
    started = state.start(step, ["echo"], key=step.resume_key)
    state.finish(step, started, INTERRUPTED)
    assert state.redo_from_scratch(step) is False  # continue where it stopped
    state.finish(step, started, COMPLETED)
    assert state.redo_from_scratch(step) is True  # completed, yet the driver is re-running it


def test_a_resumed_study_passes_force_to_the_step_whose_input_changed(tmp_path, monkeypatch):
    layout = _layout(tmp_path)
    study = driver.Study(samples=[driver.Sample(name="A", r1="a.fq")])
    reads = tmp_path / "a.fq"
    reads.write_text("@r\nACGT\n+\nIIII\n")
    produced = tmp_path / "out.fastq"
    produced.write_text("@r\nACGT\n+\nIIII\n")
    step = driver.Step(
        name="read_qc:A",
        module="read_qc",
        argv=["-o", "qc"],
        inputs=[str(reads)],
        outputs=[str(produced)],
    )
    state = driver.StepState(layout, resume=True)
    started = state.start(step, ["echo"], key=step.resume_key)
    state.finish(step, started, COMPLETED, usage={})
    reads.write_text("@r\nACGTACGT\n+\nIIIIIIII\n")  # re-trimmed upstream

    seen = {}

    def fake_run_step(s, _layout, _threads, _config, flags, *args, **kwargs):
        seen["flags"] = list(flags)
        return s, COMPLETED, "log"

    monkeypatch.setattr(driver, "run_step", fake_run_step)
    for name in ("comm", "warning", "announcement"):
        monkeypatch.setattr(driver, name, lambda *a: None)
    assert driver.execute([step], layout, study, 8, 1, None, ["--resume"], state, True) == 0
    assert seen["flags"] == ["--force"]


# --- the resume key -----------------------------------------------------------------------


def test_a_step_rerun_with_different_options_is_not_skipped(tmp_path):
    """A study resumed with new -c/-x kept the bin set refined at the old thresholds.

    Inputs and outputs are unchanged by a threshold change, so the step was skipped with
    "outputs intact, inputs unchanged" while every report claimed the new numbers.
    """
    layout = _layout(tmp_path)
    produced = tmp_path / "bins"
    produced.mkdir()
    (produced / "bin.1.fa").write_text(">c\nACGT\n")
    state = driver.StepState(layout, resume=True)
    before = driver.Step(
        name="bin_refinement",
        module="bin_refinement",
        argv=["-o", "ref", "-c", "70", "-x", "10"],
        outputs=[str(produced)],
    )
    started = state.start(before, ["echo"], key=before.resume_key)
    state.finish(before, started, COMPLETED)
    assert state.skip_reason(before) is not None

    after = driver.Step(
        name="bin_refinement",
        module="bin_refinement",
        argv=["-o", "ref", "-c", "50", "-x", "5"],
        outputs=[str(produced)],
    )
    assert state.skip_reason(after) is None
    assert "different options" in state.rerun_reason(after)


def test_a_step_recorded_before_resume_keys_were_kept_is_still_skipped(tmp_path):
    """An older manifest has no key, so "cannot tell" must not re-run the whole study."""
    layout = _layout(tmp_path)
    produced = tmp_path / "out.txt"
    produced.write_text("x")
    state = driver.StepState(layout, resume=True)
    step = driver.Step(
        name="assembly", module="assembly", argv=["-o", "a"], outputs=[str(produced)]
    )
    started = state.start(step, ["echo"])  # no key, as an earlier version recorded it
    state.finish(step, started, COMPLETED)
    assert state.manifest.step("assembly").resume_key is None
    assert state.skip_reason(step) is not None


def test_a_resume_key_leaves_out_the_shares_the_driver_picks_per_run():
    """-t and -m follow -j and the machine, so comparing them would re-run everything."""
    step = driver.Step(name="assembly", module="assembly", argv=["-o", "a", "--memory", "500"])
    assert step.resume_key == ["assembly", "-o", "a", "--memory", "500"]
    command = step.command(16, "metawrap2.toml", ["--resume"], memory_gb=60)
    assert "-t" in command and "--config" in command
    assert "-t" not in step.resume_key and "--config" not in step.resume_key


# --- the study lock -----------------------------------------------------------------------


def test_a_second_driver_on_one_study_directory_is_refused(tmp_path, monkeypatch):
    """The manifest and CLEAN_READS belong to the driver, and Manifest's lock is per process.

    Two `metawrap2 run -o study` invocations both planned, both wrote the manifest and both
    rebuilt ALL_READS, colliding only once they reached the same module directory.
    """
    from metawrap2 import runlock

    study_dir = tmp_path / "out"
    study_dir.mkdir()
    held = runlock.RunLock(str(study_dir))
    held.acquire()
    try:
        with pytest.raises(SystemExit):
            _run_main(tmp_path, monkeypatch)
    finally:
        held.release()


def test_a_dry_run_takes_no_study_lock(tmp_path, monkeypatch):
    from metawrap2 import runlock

    _run_main(tmp_path, monkeypatch, extra_argv=["--dry-run"])
    assert not os.path.exists(runlock.lock_path(str(tmp_path / "out")))


def test_the_study_lock_is_released_when_the_run_ends(tmp_path, monkeypatch):
    from metawrap2 import runlock

    _run_main(tmp_path, monkeypatch)
    assert not os.path.exists(runlock.lock_path(str(tmp_path / "out")))
    # So a second run of the same command starts.
    _run_main(tmp_path, monkeypatch)


# --- grouping is a step like any other ----------------------------------------------------


def test_the_grouping_step_is_recorded_in_the_study_manifest(tmp_path, monkeypatch):
    """group_samples was the one stage outside the manifest, so `status` never listed it and the
    study's provenance left its cost out."""
    layout = _layout(tmp_path)
    study = driver.Study(
        samples=[driver.Sample(name=n, r1="%s.fq" % n) for n in "AB"],
        coassemble=False,
        steps=("group_samples", "assembly"),
    )
    table = layout.groups_table
    os.makedirs(os.path.dirname(table), exist_ok=True)

    def fake_run_step(step, _layout, _threads, _config, _flags, _dry, state=None, **kwargs):
        with open(table, "w") as fh:
            fh.write("sample\tgroup\nA\tG1\nB\tG1\n")
        started = state.start(step, ["echo"], key=step.resume_key)
        state.finish(step, started, COMPLETED)
        return step, COMPLETED, "log"

    monkeypatch.setattr(driver, "run_step", fake_run_step)
    for name in ("comm", "warning", "announcement"):
        monkeypatch.setattr(driver, name, lambda *a: None)
    state = driver.StepState(layout, resume=False)
    driver.compute_groups(study, layout, 8, 32, None, [], False, state=state)
    assert state.manifest.step("group_samples").status == COMPLETED
    assert study.groups == {"A": "G1", "B": "G1"}


def test_an_existing_groups_table_is_used_when_grouping_is_not_in_the_steps(tmp_path, monkeypatch):
    """`--skip group_samples` and the two-command form left study.groups empty.

    assembly_groups then fell back to one group per sample and every later step was pointed at
    ASSEMBLY/<sample>/ paths that the grouped run never wrote.
    """
    layout = _layout(tmp_path)
    study = driver.Study(
        samples=[driver.Sample(name=n, r1="%s.fq" % n) for n in "AB"],
        coassemble=False,
        steps=("assembly", "binning"),
    )
    os.makedirs(os.path.dirname(layout.groups_table), exist_ok=True)
    with open(layout.groups_table, "w") as fh:
        fh.write("sample\tgroup\nA\tG1\nB\tG1\n")
    monkeypatch.setattr(driver, "comm", lambda *a: None)
    driver.compute_groups(study, layout, 8, 32, None, [], False)
    assert study.groups == {"A": "G1", "B": "G1"}
    assert [label for label, _members in driver.assembly_groups(study)] == ["G1"]


def test_a_resumed_grouping_with_an_intact_table_is_not_run_again(tmp_path, monkeypatch):
    layout = _layout(tmp_path)
    study = driver.Study(
        samples=[driver.Sample(name=n, r1="%s.fq" % n) for n in "AB"],
        coassemble=False,
        steps=("group_samples", "assembly"),
    )
    os.makedirs(os.path.dirname(layout.groups_table), exist_ok=True)
    with open(layout.groups_table, "w") as fh:
        fh.write("sample\tgroup\nA\tG1\nB\tG1\n")
    state = driver.StepState(layout, resume=True)
    reads = [tmp_path / "A.fq", tmp_path / "B.fq"]
    for path in reads:
        path.write_text("@r\nACGT\n+\nIIII\n")
    monkeypatch.setattr(
        driver, "grouping_reads", lambda _layout, _study: ([str(p) for p in reads], False)
    )
    recorded = driver.Step(
        name="group_samples",
        module="group_samples",
        # The argv compute_groups builds for this study, so the resume key matches. -m is in it
        # because it is the k-mer ceiling that sizes the groups, not a resource grant.
        argv=["-o", layout.grouping_dir, "-m", "32"] + [str(p) for p in reads],
        inputs=[str(p) for p in reads],
        outputs=[layout.groups_table],
    )
    started = state.start(recorded, ["echo"], key=recorded.resume_key)
    state.finish(recorded, started, COMPLETED)

    ran = []

    def fake_run_step(step, *args, **kwargs):
        ran.append(step.name)
        return step, COMPLETED, "log"

    monkeypatch.setattr(driver, "run_step", fake_run_step)
    for name in ("comm", "warning", "announcement"):
        monkeypatch.setattr(driver, name, lambda *a: None)
    driver.compute_groups(study, layout, 8, 32, None, [], False, state=state)
    assert ran == [], "the grouping was sketched again on a resume"
    assert study.groups == {"A": "G1", "B": "G1"}


# --- the Slurm job's own allocation -------------------------------------------------------


def test_a_slurm_step_is_given_its_allocation_as_the_budget_ceiling():
    """Inside the job, limits re-derives the budget from the node and the 0.5 thread fraction
    halved it: a job allocated 32 CPUs ran its step with -t 16 and advised raising
    max_thread_fraction on every step."""
    flags = driver.allocation_flags(["--resume"], 32, 128)
    assert flags[0] == "--resume"
    assert flags[flags.index("--max-threads") + 1] == "32"
    assert flags[flags.index("--max-memory-gb") + 1] == "128"


def test_a_budget_ceiling_the_user_typed_is_left_alone():
    flags = driver.allocation_flags(["--max-threads", "4"], 32, 128)
    assert flags.count("--max-threads") == 1
    assert flags[flags.index("--max-threads") + 1] == "4"


def test_the_reconnect_check_ignores_the_flags_the_driver_rederives():
    """A job left running must be recognised across a change of [slurm] threads."""
    before = driver.allocation_flags([], 8, 32) + ["assembly", "-o", "a"]
    after = driver.allocation_flags(["--resume"], 16, 64) + ["assembly", "-o", "a"]
    assert driver._resume_form(before) == driver._resume_form(after)


def test_the_reconnect_check_still_sees_a_changed_module_option():
    before = driver.allocation_flags([], 8, 32) + ["assembly", "-o", "a"]
    after = driver.allocation_flags([], 8, 32) + ["assembly", "-o", "b"]
    assert driver._resume_form(before) != driver._resume_form(after)


# --- the provenance the driver writes -----------------------------------------------------


def test_the_study_provenance_lists_steps_in_pipeline_order_on_a_resume(tmp_path):
    """The manifest is saved with sorted keys, so after a reload the order was alphabetical."""
    layout = _layout(tmp_path)
    os.makedirs(layout.root, exist_ok=True)
    state = driver.StepState(layout, resume=True)
    for name in ("quant_bins", "assembly", "read_qc:A", "binning"):
        step = driver.Step(name=name, module=name.split(":")[0], argv=[])
        started = state.start(step, ["echo"], key=step.resume_key)
        state.finish(step, started, COMPLETED)
    # Reload, as a resume does.
    reloaded = driver.StepState(layout, resume=True)
    study = driver.Study(samples=[driver.Sample(name="A", r1="a.fq")])
    path = driver.write_study_provenance(reloaded, layout, study)
    # The step table only: "co-assembly" in the strategy line above it also holds "assembly".
    with open(path) as fh:
        lines = fh.read().splitlines()
    heading = "Steps (from %s):" % os.path.join(driver._STATE_DIR, "manifest.json")
    table = []
    for line in lines[lines.index(heading) + 1 :]:
        if not line.strip():
            break  # the totals block follows
        table.append(line.split()[0])
    assert table == ["read_qc:A", "assembly", "binning", "quant_bins"]


def test_the_study_provenance_is_written_atomically(tmp_path, monkeypatch):
    """finish_run writes it from a `finally` during an interrupt unwind, which is when a second
    signal arrives; a half-written file would be read as a real run's record."""
    layout = _layout(tmp_path)
    os.makedirs(layout.root, exist_ok=True)
    state = driver.StepState(layout, resume=False)
    study = driver.Study(samples=[driver.Sample(name="A", r1="a.fq")])
    opened = []
    real_replace = os.replace

    def watching_replace(src, dst):
        opened.append((src, dst))
        return real_replace(src, dst)

    monkeypatch.setattr(os, "replace", watching_replace)
    path = driver.write_study_provenance(state, layout, study)
    assert opened and opened[-1][1] == path
    assert os.path.isfile(path)


# --- the banner says what will happen -----------------------------------------------------


def test_the_banner_lists_the_steps_in_execution_order(tmp_path, monkeypatch):
    """plan_steps reads study.steps as a set and emits ALL_STEPS order, so the banner's own
    order was the user's and the module docstring promises "runs the steps in order"."""
    said = []
    monkeypatch.setattr(driver, "comm", said.append)
    monkeypatch.setattr(driver, "announcement", lambda *a: None)
    study = driver.Study(
        samples=[driver.Sample(name="A", r1="a.fq")], steps=("quant_bins", "read_qc")
    )
    driver.announce_study(study, _layout(tmp_path), [], "8 threads")
    assert "steps: read_qc -> quant_bins" in said
