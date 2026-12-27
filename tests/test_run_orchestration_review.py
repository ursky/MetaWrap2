"""Study driver orchestration: what the later steps read, the grouping flags, labels and state.

- A step after read_qc reads CLEAN_READS when an earlier run completed read_qc, also when read_qc
  is not in this run's steps.
- ``--no-grouping`` assembles each sample on its own even when an earlier run left groups.tsv.
- A cohort without dereplicate says that its catalogue steps read the first group's bins only.
- Fractional -c/-x reach the bin gate unrounded.
- A misspelt ``[modules]`` key is refused.
- A Slurm job whose cancel failed keeps its record and job ID.
- A step run on the main thread (group_samples) is stopped with the driver.
- Reserved sample names and ``=`` in labels are refused.
- The lock is never on disk without its content.
- ``status`` says its "would skip" does not cover changed options.
"""

from __future__ import annotations

import os
import socket
import subprocess
import sys
import threading
import time

import pytest

import metawrap2.config as config_mod
from metawrap2 import command, limits, runlock, slurm
from metawrap2.commands import cohort as cohort_cmd
from metawrap2.commands import run as driver
from metawrap2.commands import status_cmd
from metawrap2.constants import STATS_SUFFIX
from metawrap2.manifest import COMPLETED, INTERRUPTED, Manifest


@pytest.fixture(autouse=True)
def _reset_runner():
    command.runner.configure(resume=False, force=False, dry_run=False)
    yield
    command.runner.configure(resume=False, force=False, dry_run=False)
    limits.clear_overrides()


def _sheet(tmp_path, body):
    path = tmp_path / "samples.toml"
    path.write_text(body)
    return str(path)


def _samples(names, coassemble=True):
    lines = ["[settings]", "coassemble = %s" % ("true" if coassemble else "false"), ""]
    for name in names:
        lines += [
            "[[samples]]",
            'name = "%s"' % name,
            'r1 = "raw/%s_1.fastq"' % name,
            'r2 = "raw/%s_2.fastq"' % name,
            "",
        ]
    return "\n".join(lines)


def _capture_plan(monkeypatch):
    seen: dict = {}

    def fake_execute(steps, layout, study, *args, **kwargs):
        seen["study"] = study
        seen["steps"] = {step.name: step for step in steps}
        return 0

    monkeypatch.setattr(driver, "execute", fake_execute)
    monkeypatch.setattr(driver, "preflight_databases", lambda *args: None)
    said: list = []
    monkeypatch.setattr(driver, "warning", said.append)
    return seen, said


def _record_read_qc(layout, names, study_samples):
    """A manifest in which an earlier run completed read_qc, with its reads in CLEAN_READS."""
    manifest = Manifest(os.path.join(layout.state_dir, driver.MANIFEST_NAME))
    for sample in study_samples:
        if sample.name not in names:
            continue
        for path in layout.clean_pair(sample.name):
            os.makedirs(os.path.dirname(path), exist_ok=True)
            with open(path, "w") as fh:
                fh.write("@r\nACGT\n+\nIIII\n")
        name = "read_qc:%s" % sample.name
        manifest.finish(name, manifest.start(name, ["metawrap2", "read_qc"], []), COMPLETED)


# --- A6: the reads the later steps get when read_qc is left out --------------------------------


def test_steps_without_read_qc_read_the_qcd_reads_an_earlier_run_made(tmp_path, monkeypatch):
    sheet = _sheet(tmp_path, _samples(["A", "B"]))
    layout = driver.Layout(str(tmp_path / "study"))
    _record_read_qc(layout, ["A", "B"], driver.load_sheet(sheet).samples)
    seen, said = _capture_plan(monkeypatch)
    argv = [sheet, "-o", layout.root, "--steps", "binning", "quant_bins"]
    assert driver.main(argv) == 0
    for name in ("binning", "quant_bins"):
        reads = [a for a in seen["steps"][name].argv if a.endswith(".fastq")]
        assert reads == [p for s in ("A", "B") for p in layout.clean_pair(s)]
    assert not said


def test_steps_without_read_qc_keep_the_raw_reads_and_warn_when_only_some_were_qcd(
    tmp_path, monkeypatch
):
    sheet = _sheet(tmp_path, _samples(["A", "B"]))
    layout = driver.Layout(str(tmp_path / "study"))
    _record_read_qc(layout, ["A"], driver.load_sheet(sheet).samples)
    seen, said = _capture_plan(monkeypatch)
    assert driver.main([sheet, "-o", layout.root, "--steps", "binning"]) == 0
    assert "raw/A_1.fastq" in seen["steps"]["binning"].argv
    assert any("completed it for 1 of the 2 samples, but not for B" in m for m in said)


def test_a_study_whose_read_qc_never_ran_still_reads_the_raw_reads(tmp_path, monkeypatch):
    sheet = _sheet(tmp_path, _samples(["A", "B"]))
    seen, said = _capture_plan(monkeypatch)
    assert driver.main([sheet, "-o", str(tmp_path / "study"), "--steps", "binning"]) == 0
    assert "raw/A_1.fastq" in seen["steps"]["binning"].argv
    assert not seen["study"].qc_from_earlier_run and not said


def test_an_interleaved_sample_whose_read_qc_ran_before_can_be_assembled(tmp_path, monkeypatch):
    body = '[[samples]]\nname = "I"\nr1 = "raw/I.fastq"\nlayout = "interleaved"\n'
    sheet = _sheet(tmp_path, body)
    layout = driver.Layout(str(tmp_path / "study"))
    _record_read_qc(layout, ["I"], driver.load_sheet(sheet).samples)
    seen, _said = _capture_plan(monkeypatch)
    assert driver.main([sheet, "-o", layout.root, "--steps", "assembly"]) == 0
    assert "-2" in seen["steps"]["assembly"].argv


# --- A7: --no-grouping and an earlier groups.tsv -----------------------------------------------


def _groups_table(layout):
    os.makedirs(layout.grouping_dir)
    with open(layout.groups_table, "w") as fh:
        fh.write("sample\tgroup\nA\tG00\nB\tG00\nC\tG01\n")


def test_no_grouping_ignores_a_groups_table_from_an_earlier_run(tmp_path, monkeypatch):
    layout = driver.Layout(str(tmp_path / "study"))
    _groups_table(layout)
    seen, _said = _capture_plan(monkeypatch)
    sheet = _sheet(tmp_path, _samples(["A", "B", "C"], coassemble=False))
    assert cohort_cmd.main([sheet, "-o", layout.root, "--no-grouping"]) == 0
    assert seen["study"].groups == {}
    assert {"assembly:A", "assembly:B", "assembly:C"} <= set(seen["steps"])


def test_no_grouping_ignores_a_groups_table_under_the_slurm_executor(tmp_path, monkeypatch):
    layout = driver.Layout(str(tmp_path / "study"))
    _groups_table(layout)
    seen, _said = _capture_plan(monkeypatch)
    monkeypatch.setattr(slurm, "missing_commands", list)
    sheet = _sheet(tmp_path, _samples(["A", "B", "C"], coassemble=False))
    argv = [sheet, "-o", layout.root, "--no-grouping", "--executor", "slurm"]
    assert cohort_cmd.main(argv) == 0
    assert seen["study"].groups == {}
    assert "assembly:A" in seen["steps"]


def test_no_grouping_also_sets_aside_the_sheets_own_groups(tmp_path, monkeypatch):
    body = _samples(["A", "B"], coassemble=False).replace(
        'r2 = "raw/A_2.fastq"', 'r2 = "raw/A_2.fastq"\ngroup = "G"'
    )
    body = body.replace('r2 = "raw/B_2.fastq"', 'r2 = "raw/B_2.fastq"\ngroup = "G"')
    seen, _said = _capture_plan(monkeypatch)
    assert (
        cohort_cmd.main([_sheet(tmp_path, body), "-o", str(tmp_path / "s"), "--no-grouping"]) == 0
    )
    assert seen["study"].groups == {}
    assert "assembly:A" in seen["steps"] and "assembly:G" not in seen["steps"]


# --- A8: a cohort without dereplicate ----------------------------------------------------------


def test_a_cohort_without_dereplicate_says_its_tables_hold_one_groups_bins(tmp_path, monkeypatch):
    seen, said = _capture_plan(monkeypatch)
    sheet = _sheet(tmp_path, _samples(["A", "B", "C"], coassemble=False))
    argv = [sheet, "-o", str(tmp_path / "s"), "--no-grouping", "--skip", "dereplicate"]
    assert cohort_cmd.main(argv) == 0
    assert any("only the bins of A, the first of 3 assemblies" in m for m in said)
    assert "quant_bins" in seen["steps"]


def test_a_cohort_with_dereplicate_or_one_sample_is_not_warned(tmp_path, monkeypatch):
    _seen, said = _capture_plan(monkeypatch)
    sheet = _sheet(tmp_path, _samples(["A", "B"], coassemble=False))
    assert cohort_cmd.main([sheet, "-o", str(tmp_path / "s"), "--no-grouping"]) == 0
    one = _sheet(tmp_path, _samples(["A"], coassemble=False))
    argv = [one, "-o", str(tmp_path / "t"), "--no-grouping", "--skip", "dereplicate"]
    assert cohort_cmd.main(argv) == 0
    assert not [m for m in said if "first of" in m]


# --- A9: fractional thresholds ------------------------------------------------------------------


def test_fractional_thresholds_reach_the_gate_unrounded(tmp_path, monkeypatch):
    study = driver.Study(
        samples=[driver.Sample("A", "a_1.fq", "a_2.fq")],
        module_options={"bin_refinement": ["-c", "72.5", "-x", "7.5"]},
    )
    assert driver._quality_thresholds(study) == (72.5, 7.5)
    layout = driver.Layout(str(tmp_path / "study"))
    src = layout.refined_bins(72.5, 7.5)
    # The directory names drop the fraction, as bin_refinement's own name does.
    assert os.path.basename(src) == "metawrap_72_7_bins"
    assert os.path.basename(layout.passing_bins(72.5, 7.5)) == "passing_72_7_bins"
    os.makedirs(src)
    with open(src + STATS_SUFFIX, "w") as fh:
        fh.write("bin\tcompleteness\tcontamination\n")
    gated: list = []
    monkeypatch.setattr(driver._refinement, "copy_passing", lambda *a: gated.append(a[3:]) or 0)
    driver.gate_refined_bins(layout, study, dry_run=False)
    assert gated == [(72.5, 7.5)]


# --- A10: misspelt [modules] keys ---------------------------------------------------------------


def test_a_misspelt_modules_key_is_refused_with_a_suggestion(tmp_path):
    body = _samples(["A"]) + '\n[modules]\nbin_refinment = "-c 50 -x 5"\n'
    with pytest.raises(ValueError, match=r"bin_refinment \(did you mean bin_refinement\?\)"):
        driver.load_sheet(_sheet(tmp_path, body))


def test_known_modules_keys_are_kept(tmp_path):
    body = _samples(["A"]) + '\n[modules]\nbin_refinement = "-c 50 -x 5"\n'
    assert driver.load_sheet(_sheet(tmp_path, body)).extra("bin_refinement") == [
        "-c",
        "50",
        "-x",
        "5",
    ]


# --- A11: a Slurm job that could not be cancelled -----------------------------------------------


def test_a_job_whose_cancel_failed_stays_on_record_and_resume_reconnects(tmp_path, monkeypatch):
    layout = driver.Layout(str(tmp_path / "study"))
    out = os.path.join(layout.root, "ASSEMBLY")
    step = driver.Step("assembly", "assembly", ["-o", out], outputs=[os.path.join(out, "f.fa")])
    slurm_run = driver.SlurmRun(config_mod.Settings(slurm={}), {}, tag="t", cwd=str(tmp_path))
    submitted: list = []
    monkeypatch.setattr(slurm, "submit_job", lambda sbatch: submitted.append(sbatch) or "777")
    monkeypatch.setattr(slurm, "job_finished", lambda job_id: False)

    def interrupted(job_id, poll_seconds=30, stop=None, on_state=None):
        raise slurm.JobInterrupted(job_id)

    def cancel_fails(job_id):
        raise slurm.SlurmError("scancel timed out")

    monkeypatch.setattr(slurm, "wait_for_job", interrupted)
    monkeypatch.setattr(slurm, "cancel_job", cancel_fails)
    monkeypatch.setattr(driver, "warning", lambda message: None)
    state = driver.StepState(layout, resume=False)
    _step, status, _log = driver.run_slurm_step(step, layout, None, [], False, state, slurm_run)
    assert status == INTERRUPTED
    record = driver.StepState(layout, resume=True).manifest.step("assembly")
    assert record.status == "running" and record.data["scheduler_job_id"] == "777"

    waited: list = []
    monkeypatch.setattr(
        slurm,
        "wait_for_job",
        lambda job_id, *a, **k: waited.append(job_id) or slurm.SlurmResult(job_id, "COMPLETED", 0),
    )
    resumed = driver.StepState(layout, resume=True)
    _step, status, _log = driver.run_slurm_step(
        step, layout, None, ["--resume"], False, resumed, slurm_run
    )
    assert status == COMPLETED and waited == ["777"] and len(submitted) == 1


# --- A12: a step run on the main thread is stopped with the driver ------------------------------


def test_a_main_thread_step_is_stopped_when_the_driver_is_interrupted(tmp_path, monkeypatch):
    children: list = []

    def run_measured(argv, stdout=None, stderr=None, env=None, threads=None, step="", **kw):
        child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
        children.append(child)
        kw["on_child"](child)
        raise KeyboardInterrupt

    monkeypatch.setattr(driver._usage, "run_measured", run_measured)
    layout = driver.Layout(str(tmp_path / "study"))
    step = driver.Step("group_samples", "group_samples", ["-o", layout.grouping_dir])
    state = driver.StepState(layout, resume=False)
    with pytest.raises(KeyboardInterrupt):
        driver.run_step(step, layout, 1, None, [], False, state=state)
    assert children[0].poll() is not None
    assert state.manifest.step("group_samples").status == INTERRUPTED


# --- A13: reserved names ------------------------------------------------------------------------


@pytest.mark.parametrize("name", ["ALL_READS", "ALL_READS_1", "GROUP_G00"])
def test_a_sample_named_like_a_concatenation_is_refused(tmp_path, name):
    with pytest.raises(ValueError, match="uses for the concatenated reads"):
        driver.load_sheet(_sheet(tmp_path, _samples([name])))


@pytest.mark.parametrize("kind", ["sample name", "group"])
def test_an_equals_sign_in_a_label_is_refused(kind):
    with pytest.raises(ValueError, match="holds '='"):
        driver.check_label(kind, "pH=7", "here")


def test_a_group_may_still_be_called_anything_plain():
    driver.check_label("group", "GROUP_A", "here")
    driver.check_label("sample name", "my_ALL_READS", "here")


# --- A14: the lock is never on disk without its content -----------------------------------------


def test_a_lock_just_created_and_not_yet_written_is_not_taken_over(tmp_path):
    out = str(tmp_path / "out")
    os.makedirs(out)
    path = runlock.lock_path(out)
    open(path, "w").close()  # another run's lock between its create and its write

    def owner_writes():
        time.sleep(0.3)
        record = {"pid": os.getpid(), "host": socket.gethostname(), "token": "other"}
        with open(path, "w") as fh:
            fh.write(__import__("json").dumps(record))

    writer = threading.Thread(target=owner_writes)
    writer.start()
    try:
        with pytest.raises(runlock.LockHeld):
            runlock.RunLock(out).acquire()
    finally:
        writer.join()
    assert runlock.read(out)["token"] == "other"


def test_an_old_unreadable_lock_is_still_replaced(tmp_path):
    out = str(tmp_path / "out")
    os.makedirs(out)
    path = runlock.lock_path(out)
    with open(path, "w") as fh:
        fh.write("not json")
    old = time.time() - 60
    os.utime(path, (old, old))
    lock = runlock.RunLock(out)
    assert "unreadable" in lock.acquire()
    assert runlock.read(out)["token"] == lock.token
    lock.release()


def test_the_lock_is_written_whole_and_leaves_no_temporary_file(tmp_path):
    out = str(tmp_path / "out")
    lock = runlock.RunLock(out)
    lock.acquire()
    assert runlock.read(out)["token"] == lock.token
    assert os.listdir(out) == [runlock.LOCK_NAME]
    lock.release()


def test_a_filesystem_without_hard_links_still_gets_a_lock(tmp_path, monkeypatch):
    def no_links(src, dst):
        raise PermissionError("no hard links here")

    monkeypatch.setattr(os, "link", no_links)
    out = str(tmp_path / "out")
    lock = runlock.RunLock(out)
    lock.acquire()
    assert runlock.read(out)["token"] == lock.token
    assert os.listdir(out) == [runlock.LOCK_NAME]
    lock.release()


# --- A15: status and changed options ------------------------------------------------------------


def test_status_says_its_skip_does_not_cover_changed_options(tmp_path, capsys):
    root = tmp_path / "study"
    (root / ".metawrap2" / "run_steps").mkdir(parents=True)
    out = root / "asm.fa"
    out.write_text(">c\nACGT\n")
    manifest = Manifest(status_cmd.manifest_path(str(root)))
    started = manifest.start("assembly", ["metawrap2", "assembly"], [])
    manifest.finish("assembly", started, COMPLETED, outputs=[str(out)])
    assert status_cmd.main([str(root)]) == 0
    assert "would skip unless its options changed" in capsys.readouterr().out
