"""The study driver's concatenated reads, its redo decision, and the read layouts it refuses.

- ALL_READS / GROUP_<label> files are written to a temporary name and renamed, and the sources
  behind each one are recorded beside it, so a half-written file or one built from other samples
  is rebuilt on a resume.
- A failed or interrupted step re-run with other options or inputs is given --force, not --resume.
- A sheet whose samples cannot be assembled is refused before anything runs.
"""

from __future__ import annotations

import os

import pytest

from metawrap2.commands import run as driver
from metawrap2.manifest import FAILED, INTERRUPTED


def _write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)


def _read(path):
    with open(path) as fh:
        return fh.read()


def _study(tmp_path, names, coassemble=True, layout="paired"):
    samples = []
    for name in names:
        r1 = str(tmp_path / "raw" / ("%s_1.fastq" % name))
        r2 = str(tmp_path / "raw" / ("%s_2.fastq" % name)) if layout == "paired" else None
        samples.append(driver.Sample(name=name, r1=r1, r2=r2, layout=layout))
    return driver.Study(samples=samples, coassemble=coassemble, steps=("read_qc", "assembly"))


def _clean_reads(layout, names):
    for name in names:
        for mate, path in enumerate(layout.clean_pair(name), start=1):
            _write(path, "@%s/%d\nACGT\n+\nIIII\n" % (name, mate))


# --- A1: a half-written concatenation -----------------------------------------------------------


def test_a_truncated_all_reads_file_is_rebuilt_on_resume(tmp_path):
    """A file cut short by a kill was newer than its sources, so it counted as current."""
    study = _study(tmp_path, ["A", "B"])
    layout = driver.Layout(str(tmp_path / "study"))
    _clean_reads(layout, ["A", "B"])
    driver.concatenate_for_coassembly(layout, study, dry_run=False)
    all_1 = os.path.join(layout.clean_reads, "ALL_READS_1.fastq")
    whole = _read(all_1)
    # What a kill part-way through the old in-place write left: a prefix, newer than the sources.
    _write(all_1, whole[:6])
    os.remove(driver.sources_record_path(all_1))
    driver.concatenate_for_coassembly(layout, study, dry_run=False)
    assert _read(all_1) == whole


def test_a_kill_during_the_copy_leaves_no_file_under_the_final_name(tmp_path, monkeypatch):
    study = _study(tmp_path, ["A", "B"])
    layout = driver.Layout(str(tmp_path / "study"))
    _clean_reads(layout, ["A", "B"])

    def killed(src, dst, length=0):
        dst.write(b"@A/1\nAC")
        raise KeyboardInterrupt

    monkeypatch.setattr(driver._shutil, "copyfileobj", killed)
    with pytest.raises(KeyboardInterrupt):
        driver.concatenate_for_coassembly(layout, study, dry_run=False)
    assert not os.path.exists(os.path.join(layout.clean_reads, "ALL_READS_1.fastq"))
    assert not [n for n in os.listdir(layout.clean_reads) if ".tmp." in n]


def test_a_concatenation_written_through_a_symlink_does_not_touch_its_target(tmp_path):
    """The old write opened the destination in place, so a symlink there truncated its target."""
    study = _study(tmp_path, ["A", "B"])
    layout = driver.Layout(str(tmp_path / "study"))
    _clean_reads(layout, ["A", "B"])
    target = str(tmp_path / "elsewhere.fastq")
    _write(target, "keep me\n")
    all_1 = os.path.join(layout.clean_reads, "ALL_READS_1.fastq")
    os.symlink(target, all_1)
    driver.concatenate_for_coassembly(layout, study, dry_run=False)
    assert _read(target) == "keep me\n"
    assert not os.path.islink(all_1)


# --- A2 / D1: a change in the samples behind a file ---------------------------------------------


def test_a_regrouped_group_file_is_rebuilt_from_its_new_members(tmp_path, capsys):
    """Labels are positional, so G00 can come back with other members after a regroup."""
    study = _study(tmp_path, ["A", "B", "C", "D"], coassemble=False)
    layout = driver.Layout(str(tmp_path / "study"))
    _clean_reads(layout, ["A", "B", "C", "D"])
    study.groups = {"A": "G00", "B": "G00", "C": "G01", "D": "G01"}
    driver.concatenate_for_groups(layout, study, False)
    study.groups = {"A": "G00", "B": "G00", "C": "G00", "D": "G01"}
    capsys.readouterr()
    driver.concatenate_for_groups(layout, study, False)
    first = layout.group_pair("G00")[0]
    assert [line for line in _read(first).splitlines() if line.startswith("@")] == [
        "@A/1",
        "@B/1",
        "@C/1",
    ]


def test_a_sample_removed_from_a_co_assembly_leaves_all_reads(tmp_path):
    study = _study(tmp_path, ["A", "B", "C"])
    layout = driver.Layout(str(tmp_path / "study"))
    _clean_reads(layout, ["A", "B", "C"])
    driver.concatenate_for_coassembly(layout, study, dry_run=False)
    study.samples = study.samples[:2]
    driver.concatenate_for_coassembly(layout, study, dry_run=False)
    all_1 = os.path.join(layout.clean_reads, "ALL_READS_1.fastq")
    assert "@C/1" not in _read(all_1)


def test_an_unchanged_concatenation_is_still_reused(tmp_path, capsys):
    study = _study(tmp_path, ["A", "B"])
    layout = driver.Layout(str(tmp_path / "study"))
    _clean_reads(layout, ["A", "B"])
    driver.concatenate_for_coassembly(layout, study, dry_run=False)
    capsys.readouterr()
    driver.concatenate_for_coassembly(layout, study, dry_run=False)
    out = capsys.readouterr().out
    assert out.count("is already up to date") == 2


def test_a_source_rewritten_in_place_rebuilds_the_concatenation(tmp_path):
    study = _study(tmp_path, ["A", "B"])
    layout = driver.Layout(str(tmp_path / "study"))
    _clean_reads(layout, ["A", "B"])
    driver.concatenate_for_coassembly(layout, study, dry_run=False)
    _write(layout.clean_pair("B")[0], "@B/1\nGGGGGG\n+\nIIIIII\n")
    driver.concatenate_for_coassembly(layout, study, dry_run=False)
    assert "GGGGGG" in _read(os.path.join(layout.clean_reads, "ALL_READS_1.fastq"))


# --- A3: an unfinished step whose options changed ---------------------------------------------


def _record(state, step, status, argv_key):
    recorded = driver.Step(name=step.name, module=step.module, argv=argv_key)
    started = state.manifest.start(step.name, ["cmd"], step.inputs, key=recorded.resume_key)
    state.manifest.finish(step.name, started, status)


@pytest.mark.parametrize("status", [FAILED, INTERRUPTED])
def test_an_unfinished_step_rerun_with_other_options_gets_force(tmp_path, status):
    layout = driver.Layout(str(tmp_path / "study"))
    state = driver.StepState(layout, resume=True)
    step = driver.Step(name="binning:S1", module="binning", argv=["-l", "2500"])
    _record(state, step, status, ["-l", "1500"])
    assert state.redo_from_scratch(step) is True
    assert driver.step_flags(["--resume"], state.redo_from_scratch(step)) == ["--force"]
    assert "different options" in state.rerun_reason(step)


def test_an_unfinished_step_rerun_with_changed_inputs_gets_force(tmp_path):
    layout = driver.Layout(str(tmp_path / "study"))
    state = driver.StepState(layout, resume=True)
    reads = str(tmp_path / "reads.fastq")
    _write(reads, "@r\nACGT\n+\nIIII\n")
    step = driver.Step(name="assembly:G00", module="assembly", argv=["-1", reads], inputs=[reads])
    _record(state, step, FAILED, ["-1", reads])
    _write(reads, "@r\nACGTACGT\n+\nIIIIIIII\n")
    assert state.redo_from_scratch(step) is True


def test_an_unfinished_step_with_the_same_options_still_resumes(tmp_path):
    layout = driver.Layout(str(tmp_path / "study"))
    state = driver.StepState(layout, resume=True)
    step = driver.Step(name="binning:S1", module="binning", argv=["-l", "1500"])
    _record(state, step, FAILED, ["-l", "1500"])
    assert state.redo_from_scratch(step) is False
    assert driver.step_flags(["--resume"], False) == ["--resume"]


# --- A5 / D5: layouts the assembly step cannot take -------------------------------------------


def test_a_single_end_sample_is_refused_before_anything_runs(tmp_path):
    study = _study(tmp_path, ["A"], layout="single")
    study.samples.append(
        driver.Sample(name="B", r1=str(tmp_path / "B_1.fq"), r2=str(tmp_path / "B_2.fq"))
    )
    problem = driver.unpaired_samples_problem(study)
    assert problem is not None
    assert "single-end sample(s): A" in problem and "Nothing was run" in problem


def test_an_interleaved_sample_without_read_qc_is_refused(tmp_path):
    study = _study(tmp_path, ["I"], layout="interleaved")
    study.steps = ("assembly", "binning")
    problem = driver.unpaired_samples_problem(study)
    assert (
        problem is not None and "interleaved sample(s) with read_qc not in the steps: I" in problem
    )


def test_an_interleaved_sample_with_read_qc_is_accepted(tmp_path):
    """read_qc writes two mates for an interleaved sample, so the assembly gets a pair."""
    study = _study(tmp_path, ["I"], layout="interleaved")
    assert driver.unpaired_samples_problem(study) is None


def test_single_end_samples_are_fine_without_assembly_steps(tmp_path):
    study = _study(tmp_path, ["A"], layout="single")
    study.steps = ("read_qc", "kraken2")
    assert driver.unpaired_samples_problem(study) is None


def test_run_refuses_a_single_end_sheet_up_front(tmp_path, monkeypatch, capsys):
    sheet = tmp_path / "sheet.toml"
    sheet.write_text('[[samples]]\nname = "A"\nr1 = "a.fastq"\nlayout = "single"\n')
    monkeypatch.setattr(driver, "execute", lambda *a, **k: pytest.fail("a step was run"))
    with pytest.raises(SystemExit):
        driver.main([str(sheet), "-o", str(tmp_path / "study"), "--dry-run"])
    captured = capsys.readouterr()
    assert "paired-end reads" in captured.out + captured.err
    assert not os.path.exists(tmp_path / "study")


# --- B7 in the driver: a GPU step spelt `gpu` is still given a card ----------------------------


def test_the_driver_reads_device_gpu_as_cuda():
    step = driver.Step(name="binning:S1", module="binning", argv=["--semibin2", "--device", "GPU"])
    assert driver.step_device(step) == "cuda"
    assert driver.assignable(step)
