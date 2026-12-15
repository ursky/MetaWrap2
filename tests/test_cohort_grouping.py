"""Tests for co-assembly grouping in the `run` and `cohort` drivers.

Grouping has to happen before the plan exists, because `plan_steps` is static: the groups decide
the assembly steps' argv. These tests check that the plan a grouped cohort produces is keyed by
group everywhere after assembly, that each group's reads are concatenated once, and that
`--no-grouping` and a sheet's own `group =` keys both still work.
"""

from __future__ import annotations

import os

import pytest
from _banner import unbanner

from metawrap2.commands import cohort as cohort_cmd
from metawrap2.commands import run as driver

SHEET = """
[settings]
coassemble = false

[[samples]]
name = "A"
r1 = "raw/A_1.fastq.gz"
r2 = "raw/A_2.fastq.gz"

[[samples]]
name = "B"
r1 = "raw/B_1.fastq.gz"
r2 = "raw/B_2.fastq.gz"

[[samples]]
name = "C"
r1 = "raw/C_1.fastq.gz"
r2 = "raw/C_2.fastq.gz"
"""

GROUPED_SHEET = """
[settings]
coassemble = false

[[samples]]
name = "A"
r1 = "raw/A_1.fastq.gz"
r2 = "raw/A_2.fastq.gz"
group = "G00"

[[samples]]
name = "B"
r1 = "raw/B_1.fastq.gz"
r2 = "raw/B_2.fastq.gz"
group = "G00"

[[samples]]
name = "C"
r1 = "raw/C_1.fastq.gz"
r2 = "raw/C_2.fastq.gz"
group = "G01"
"""


def _sheet(tmp_path, body=SHEET):
    path = tmp_path / "samples.toml"
    path.write_text(body)
    return str(path)


def _names(steps):
    return [step.name for step in steps]


def _argv_for(steps, name):
    return next(step.argv for step in steps if step.name == name)


def _grouped_plan(tmp_path, groups=None, body=SHEET):
    study = driver.load_sheet(_sheet(tmp_path, body))
    if groups:
        study.groups = dict(groups)
    layout = driver.Layout(str(tmp_path / "study"))
    return study, layout, driver.plan_steps(study, layout)


# --- the plan a grouped cohort produces ----------------------------------------------------


def test_a_grouped_cohort_plans_one_assembly_per_group(tmp_path):
    _study, layout, steps = _grouped_plan(tmp_path, {"A": "G00", "B": "G00", "C": "G01"})
    assert _names(steps) == [
        "read_qc:A",
        "read_qc:B",
        "read_qc:C",
        "assembly:G00",
        "assembly:G01",
        "coverage",
        "binning:G00",
        "binning:G01",
        "bin_refinement:G00",
        "bin_refinement:G01",
        "dereplicate",
        "quant_bins",
    ]
    # The two-sample group assembles the concatenation; the one-sample group its own clean reads.
    assert _argv_for(steps, "assembly:G00")[:5] == [
        "-1",
        layout.group_pair("G00")[0],
        "-2",
        layout.group_pair("G00")[1],
        "-o",
    ]
    assert layout.group_assembly_dir("G00") in _argv_for(steps, "assembly:G00")
    assert _argv_for(steps, "assembly:G01")[:4] == [
        "-1",
        layout.clean_pair("C")[0],
        "-2",
        layout.clean_pair("C")[1],
    ]


def test_coverage_labels_the_group_assemblies_and_maps_every_sample(tmp_path):
    """Coverage stays per sample on the read side: its columns are samples, not groups."""
    _study, layout, steps = _grouped_plan(tmp_path, {"A": "G00", "B": "G00", "C": "G01"})
    argv = _argv_for(steps, "coverage")
    assert "-a" in argv
    assert argv[argv.index("-a") + 1] == "G00=%s" % layout.group_assembly("G00")
    labels = [argv[i + 1].split("=")[0] for i, word in enumerate(argv) if word == "-a"]
    assert labels == ["G00", "G01"]
    for sample in ("A", "B", "C"):
        assert layout.clean_pair(sample)[0] in argv


def test_binning_and_refinement_and_dereplication_are_keyed_by_group(tmp_path):
    study, layout, steps = _grouped_plan(tmp_path, {"A": "G00", "B": "G00", "C": "G01"})
    comp, cont = driver._quality_thresholds(study)
    binning = _argv_for(steps, "binning:G00")
    assert binning[binning.index("-a") + 1] == layout.group_assembly("G00")
    assert binning[binning.index("--depth") + 1] == layout.coverage_depth("G00")
    refinement = _argv_for(steps, "bin_refinement:G00")
    assert layout.sample_refinement_dir("G00") in refinement
    derep = _argv_for(steps, "dereplicate")
    # One -b per group, not per sample, so one organism recovered twice is collapsed once.
    assert derep.count("-b") == 2
    for group in ("G00", "G01"):
        # Each group's refined set gated on -c/-x, which is what the steps after refinement read
        # (driver.gate_refined_bins); the module's own folder keeps the full set.
        assert layout.sample_passing_bins(group, comp, cont) in derep
        assert layout.sample_refined_bins(group, comp, cont) not in derep


def test_an_ungrouped_cohort_plans_exactly_what_it_planned_before(tmp_path):
    """With no groups every sample is its own group, under its own name and its own paths."""
    _study, layout, steps = _grouped_plan(tmp_path)
    assert _names(steps) == [
        "read_qc:A",
        "read_qc:B",
        "read_qc:C",
        "assembly:A",
        "assembly:B",
        "assembly:C",
        "coverage",
        "binning:A",
        "binning:B",
        "binning:C",
        "bin_refinement:A",
        "bin_refinement:B",
        "bin_refinement:C",
        "dereplicate",
        "quant_bins",
    ]
    assert layout.sample_assembly_dir("A") in _argv_for(steps, "assembly:A")
    assert layout.sample_assembly("A") == layout.group_assembly("A")


def test_a_grouped_cohort_in_run_mode_plans_the_same_steps(tmp_path):
    """`run` on a sheet with `coassemble = false` is the same planner and the same plan.

    `cohort` is `run --no-coassembly`, so a grouped study must plan identically from either entry
    point; the planner is shared and the mode is the only input.
    """
    study = driver.load_sheet(_sheet(tmp_path, GROUPED_SHEET))
    assert study.coassemble is False
    layout = driver.Layout(str(tmp_path / "study"))
    steps = driver.plan_steps(study, layout)
    assert _names(steps) == [
        "read_qc:A",
        "read_qc:B",
        "read_qc:C",
        "assembly:G00",
        "assembly:G01",
        "coverage",
        "binning:G00",
        "binning:G01",
        "bin_refinement:G00",
        "bin_refinement:G01",
        "dereplicate",
        "quant_bins",
    ]
    # And the same argv as the cohort entry point gives for the same groups.
    _cohort_study, cohort_layout, cohort_steps = _grouped_plan(
        tmp_path, {"A": "G00", "B": "G00", "C": "G01"}
    )
    assert cohort_layout.root == layout.root
    assert [step.argv for step in cohort_steps] == [step.argv for step in steps]


# --- the sheet's own groups ----------------------------------------------------------------


def test_a_sheet_can_group_the_samples_itself(tmp_path):
    study = driver.load_sheet(_sheet(tmp_path, GROUPED_SHEET))
    assert study.groups == {"A": "G00", "B": "G00", "C": "G01"}
    assert [label for label, _members in driver.assembly_groups(study)] == ["G00", "G01"]


def test_a_sheet_that_groups_only_some_samples_is_refused(tmp_path):
    body = GROUPED_SHEET.replace('group = "G01"\n', "")
    with pytest.raises(ValueError, match="Every sample needs a group"):
        driver.load_sheet(_sheet(tmp_path, body))


def test_an_empty_group_name_is_refused(tmp_path):
    body = GROUPED_SHEET.replace('group = "G01"', 'group = "  "')
    with pytest.raises(ValueError, match="empty 'group'"):
        driver.load_sheet(_sheet(tmp_path, body))


def test_a_sheet_with_groups_does_not_run_the_grouper(tmp_path, monkeypatch, capsys):
    """The sheet decided, so there is nothing to compute and no tool to run."""
    study = driver.load_sheet(_sheet(tmp_path, GROUPED_SHEET))
    layout = driver.Layout(str(tmp_path / "study"))
    monkeypatch.setattr(
        driver, "run_step", lambda *args, **kwargs: pytest.fail("the grouper must not run")
    )
    driver.compute_groups(study, layout, 4, 8, None, [], False)
    assert study.groups == {"A": "G00", "B": "G00", "C": "G01"}
    assert "the sheet groups the samples itself" in unbanner(capsys.readouterr().out)


# --- the driver's eager grouping -----------------------------------------------------------


def _fake_run_step(recorded, layout, labels):
    """Stand in for the grouping subprocess, writing the groups.tsv it would have written."""

    def run_step(step, _layout, threads, config, global_flags, dry_run, **kwargs):
        recorded.append((step, threads, kwargs.get("memory_gb")))
        if not dry_run:
            os.makedirs(layout.grouping_dir, exist_ok=True)
            with open(layout.groups_table, "w") as fh:
                fh.write("sample\tgroup\n")
                fh.writelines("%s\t%s\n" % (sample, label) for sample, label in labels.items())
        return step, driver.COMPLETED, "log"

    return run_step


def test_the_driver_runs_the_grouper_before_planning_and_reads_its_table(
    tmp_path, monkeypatch, capsys
):
    study = driver.load_sheet(_sheet(tmp_path))
    layout = driver.Layout(str(tmp_path / "study"))
    recorded: list = []
    monkeypatch.setattr(
        driver,
        "run_step",
        _fake_run_step(recorded, layout, {"A": "G00", "B": "G00", "C": "G01"}),
    )
    driver.compute_groups(study, layout, 8, 16, "mw2.toml", ["--force"], False, grouper="linkage")
    step, threads, memory = recorded[0]
    assert step.name == "group_samples" and step.module == "group_samples"
    assert step.argv[:6] == ["-o", layout.grouping_dir, "-m", "16", "--grouper", "linkage"]
    # The raw reads, because read_qc has not run in this directory yet.
    assert step.argv[-6:] == [
        "raw/A_1.fastq.gz",
        "raw/A_2.fastq.gz",
        "raw/B_1.fastq.gz",
        "raw/B_2.fastq.gz",
        "raw/C_1.fastq.gz",
        "raw/C_2.fastq.gz",
    ]
    assert step.outputs == [layout.groups_table]
    assert (threads, memory) == (8, 16)
    assert study.groups == {"A": "G00", "B": "G00", "C": "G01"}
    said = unbanner(capsys.readouterr().out)
    assert "2 group(s) of 2/1 sample(s)" in said
    # The reads it sketched are named, and so is the way to get the measured arrangement.
    assert "sketching the raw reads of 3 sample(s)" in said


def test_the_qced_reads_are_sketched_once_they_exist(tmp_path, monkeypatch):
    study = driver.load_sheet(_sheet(tmp_path))
    layout = driver.Layout(str(tmp_path / "study"))
    os.makedirs(layout.clean_reads)
    for sample in ("A", "B", "C"):
        for path in layout.clean_pair(sample):
            with open(path, "w") as fh:
                fh.write("@r\nACGT\n+\nIIII\n")
    reads, qced = driver.grouping_reads(layout, study)
    assert qced is True
    assert reads[0] == layout.clean_pair("A")[0]


def test_a_dry_run_plans_the_grouper_and_leaves_the_study_ungrouped(tmp_path, monkeypatch, capsys):
    """--dry-run prints the whole plan, including the grouping command it would run."""
    study = driver.load_sheet(_sheet(tmp_path))
    layout = driver.Layout(str(tmp_path / "study"))
    recorded: list = []
    monkeypatch.setattr(driver, "run_step", _fake_run_step(recorded, layout, {}))
    driver.compute_groups(study, layout, 8, 16, None, [], True)
    assert recorded and recorded[0][0].module == "group_samples"
    assert study.groups == {}
    assert not os.path.exists(layout.groups_table)
    assert "one assembly per sample" in unbanner(capsys.readouterr().out)


def test_no_grouping_drops_the_step_and_the_grouper_never_runs(tmp_path, monkeypatch, capsys):
    seen: dict = {}

    def fake_execute(steps, layout, study, *args, **kwargs):
        seen["study"] = study
        seen["names"] = _names(steps)
        return 0

    monkeypatch.setattr(driver, "execute", fake_execute)
    monkeypatch.setattr(driver, "preflight_databases", lambda *args: None)
    monkeypatch.setattr(
        driver, "run_step", lambda *args, **kwargs: pytest.fail("the grouper must not run")
    )
    assert cohort_cmd.main([_sheet(tmp_path), "-o", str(tmp_path / "out"), "--no-grouping"]) == 0
    assert "group_samples" not in seen["study"].steps
    assert seen["study"].groups == {}
    assert seen["names"][3:6] == ["assembly:A", "assembly:B", "assembly:C"]


def _slurm_cohort(tmp_path, monkeypatch, *extra, body=SHEET):
    """Run the Slurm driver up to execution of the downstream plan."""
    from metawrap2 import slurm as _slurm

    seen: dict = {}

    def fake_execute(steps, layout, study, *args, **kwargs):
        seen["study"] = study
        seen["names"] = _names(steps)
        return 0

    said: list = []
    monkeypatch.setattr(driver, "execute", fake_execute)
    monkeypatch.setattr(driver, "preflight_databases", lambda *args: None)
    monkeypatch.setattr(driver, "warning", said.append)
    monkeypatch.setattr(driver, "run_step", lambda *a, **k: pytest.fail("the grouper must not run"))
    monkeypatch.setattr(_slurm, "missing_commands", list)
    argv = [_sheet(tmp_path, body), "-o", str(tmp_path / "study"), "--executor", "slurm", *extra]
    assert cohort_cmd.main(argv) == 0
    return seen, said


def test_the_slurm_executor_uses_a_grouping_table_that_is_already_there(tmp_path, monkeypatch):
    """The two-command form: `group_samples` as its own job, then the study."""
    layout = driver.Layout(str(tmp_path / "study"))
    os.makedirs(layout.grouping_dir)
    with open(layout.groups_table, "w") as fh:
        fh.write("sample\tgroup\nA\tG00\nB\tG00\nC\tG01\n")
    seen, said = _slurm_cohort(tmp_path, monkeypatch)
    assert not [message for message in said if "does not submit" in message]
    assert seen["study"].groups == {"A": "G00", "B": "G00", "C": "G01"}
    assert seen["names"][3:5] == ["assembly:G00", "assembly:G01"]


@pytest.fixture
def grouping_jobs(tmp_path, monkeypatch):
    """Fake the scheduler boundary only. Exercise the script, manifest and group adoption."""
    from metawrap2 import slurm

    monkeypatch.chdir(tmp_path)
    raw = tmp_path / "raw"
    raw.mkdir()

    for sample in "ABC":
        for mate in (1, 2):
            (raw / f"{sample}_{mate}.fastq.gz").write_bytes(b"input")

    jobs = []
    table = tmp_path / "study" / "SAMPLE_GROUPS" / "groups.tsv"

    def submit(command):
        jobs.append(command)
        return str(len(jobs))

    def wait(job_id, *args, **kwargs):
        table.parent.mkdir(exist_ok=True)
        table.write_text("sample\tgroup\nA\tG00\nB\tG00\nC\tG01\n")
        return slurm.SlurmResult(job_id, "COMPLETED", 0)

    monkeypatch.setattr(slurm, "submit_job", submit)
    monkeypatch.setattr(slurm, "wait_for_job", wait)

    return jobs, table, wait


def test_slurm_grouping_before_planning_and_resume(tmp_path, monkeypatch, grouping_jobs):
    jobs, table, _ = grouping_jobs

    config = tmp_path / "config.toml"
    config.write_text("[slurm.modules.group_samples]\nthreads = 3\nmemory_gb = 47\n")

    flags = ("--config", str(config), "--grouper", "budget", "--resume")

    seen, _ = _slurm_cohort(tmp_path, monkeypatch, *flags)

    assert len(jobs) == 1 and table.is_file()
    assert seen["names"][3:5] == ["assembly:G00", "assembly:G01"]

    with open(jobs[0][-1]) as fh:
        script = fh.read()

    assert "--grouper budget" in script and "-m 47" in script and "-t 3" in script

    # An unchanged resume should reuse the completed grouping.
    _slurm_cohort(tmp_path, monkeypatch, *flags)
    assert len(jobs) == 1

    # A different memory ceiling should invalidate the grouping checkpoint.
    _slurm_cohort(tmp_path, monkeypatch, *flags, "-m", "64")
    assert len(jobs) == 2


def test_slurm_grouping_reconnects_even_with_partial_table(tmp_path, monkeypatch, grouping_jobs):
    from metawrap2 import slurm

    jobs, table, wait = grouping_jobs

    def disconnect(*args, **kwargs):
        table.parent.mkdir(exist_ok=True)
        table.write_text("sample\tgroup\nA\tG00\n")
        raise slurm.SlurmError("scheduler unavailable")

    monkeypatch.setattr(slurm, "wait_for_job", disconnect)

    with pytest.raises(SystemExit) as exc:
        _slurm_cohort(tmp_path, monkeypatch)

    assert exc.value.code == 1

    monkeypatch.setattr(slurm, "wait_for_job", wait)

    seen, _ = _slurm_cohort(tmp_path, monkeypatch, "--resume")

    assert len(jobs) == 1
    assert seen["names"][3:5] == ["assembly:G00", "assembly:G01"]


@pytest.mark.parametrize("status", ["FAILED", "COMPLETED"])
def test_slurm_requires_success_and_table(tmp_path, monkeypatch, grouping_jobs, status):
    from metawrap2 import slurm

    def wait(job_id, *args, **kwargs):
        return slurm.SlurmResult(job_id, status, int(status == "FAILED"))

    monkeypatch.setattr(slurm, "wait_for_job", wait)
    monkeypatch.setattr(driver, "plan_steps", lambda *a: pytest.fail("premature plan"))

    with pytest.raises(SystemExit):
        _slurm_cohort(tmp_path, monkeypatch)

    assert len(grouping_jobs[0]) == 1


def test_grouping_is_in_the_cohort_defaults_and_not_in_the_coassembly_defaults(tmp_path):
    cohort = driver.load_sheet(_sheet(tmp_path))
    assert "group_samples" in cohort.steps
    assert "group_samples" in driver.COHORT_STEPS
    assert "group_samples" not in driver.DEFAULT_STEPS
    assert "group_samples" in driver.COHORT_ONLY_STEPS


def test_slurm_grouping_preview(tmp_path, monkeypatch, grouping_jobs, capsys):
    seen, _ = _slurm_cohort(tmp_path, monkeypatch, "--dry-run")

    assert not grouping_jobs[0] and not (tmp_path / "study").exists()
    assert "group_samples" in capsys.readouterr().out
    assert seen["study"].groups == {}


def test_slurm_bypasses_grouping(tmp_path, monkeypatch, grouping_jobs):
    seen, _ = _slurm_cohort(tmp_path, monkeypatch, "--no-grouping")
    assert seen["study"].groups == {}

    seen, _ = _slurm_cohort(tmp_path, monkeypatch, body=GROUPED_SHEET)
    assert seen["names"][3:5] == ["assembly:G00", "assembly:G01"]

    assert not grouping_jobs[0]


def test_a_run_that_assembles_each_sample_separately_groups_them_too(tmp_path):
    """`run --no-coassembly` is the same analysis as `cohort`, so it gets the same defaults."""
    per_sample = driver.Study(samples=[], coassemble=False)
    assert per_sample.default_steps() == driver.COHORT_STEPS
    assert "group_samples" in per_sample.default_steps()
    assert "group_samples" not in driver.Study(samples=[], coassemble=True).default_steps()


def test_the_grouping_step_carries_its_memory_ceiling_into_its_resume_key(tmp_path, monkeypatch):
    """-m is the k-mer ceiling that sizes the groups, so a resume under another one re-groups.

    Every other module's -m is a resource grant, which the driver appends after the step's own
    argv and keeps out of the resume key so a resume with a different -j reuses what it can. That
    would have let a cohort resumed at another ceiling keep a partition chosen for the first one.
    """
    layout = driver.Layout(str(tmp_path / "study"))
    labels = {"A": "G00", "B": "G00", "C": "G01"}
    recorded: list = []
    monkeypatch.setattr(driver, "run_step", _fake_run_step(recorded, layout, labels))
    # A fresh study each time: the first call fills in study.groups, and a study that is already
    # grouped has nothing to compute.
    for memory_gb in (16, 500):
        study = driver.load_sheet(_sheet(tmp_path))
        driver.compute_groups(study, layout, 8, memory_gb, None, [], False)
    first, second = recorded[0][0], recorded[1][0]
    assert first.argv[2:4] == ["-m", "16"] and second.argv[2:4] == ["-m", "500"]
    assert first.resume_key != second.resume_key
    # And the driver's own share is not appended after it, where argparse would prefer it.
    built = first.command(8, None, [], memory_gb=500)
    tail = built[built.index("group_samples") :]
    assert tail.count("-m") == 1 and tail[tail.index("-m") + 1] == "16"


def test_a_mixed_layout_cohort_is_not_grouped_and_says_why(tmp_path, monkeypatch, capsys):
    """One sketching call covers the cohort, so mixed layouts cannot be grouped."""
    body = SHEET.replace(
        '[[samples]]\nname = "C"\nr1 = "raw/C_1.fastq.gz"\nr2 = "raw/C_2.fastq.gz"',
        '[[samples]]\nname = "C"\nr1 = "raw/C.fastq.gz"\nlayout = "single"',
    )
    study = driver.load_sheet(_sheet(tmp_path, body))
    layout = driver.Layout(str(tmp_path / "study"))
    said: list = []
    monkeypatch.setattr(driver, "warning", said.append)
    monkeypatch.setattr(
        driver, "run_step", lambda *args, **kwargs: pytest.fail("the grouper must not run")
    )
    driver.compute_groups(study, layout, 4, 8, None, [], False)
    assert study.groups == {}
    assert said and "mixes paired" in said[0]


def test_a_single_end_cohort_is_grouped_with_its_layout_flag(tmp_path, monkeypatch):
    """One layout covers the cohort, so the flag comes from `Sample.layout_flags`."""
    body = "\n".join(
        ["[settings]\ncoassemble = false"]
        + [
            '\n[[samples]]\nname = "%s"\nr1 = "raw/%s.fastq.gz"\nlayout = "single"' % (s, s)
            for s in ("A", "B", "C")
        ]
    )
    study = driver.load_sheet(_sheet(tmp_path, body))
    layout = driver.Layout(str(tmp_path / "study"))
    recorded: list = []
    monkeypatch.setattr(driver, "run_step", _fake_run_step(recorded, layout, {"A": "G00"}))
    driver.compute_groups(study, layout, 4, 8, None, [], True)
    step, _threads, _memory = recorded[0]
    assert "--single-end" in step.argv
    assert step.argv[-3:] == ["raw/A.fastq.gz", "raw/B.fastq.gz", "raw/C.fastq.gz"]


# --- the per-group reads -------------------------------------------------------------------


def test_each_group_s_reads_are_concatenated_once(tmp_path):
    study = driver.load_sheet(_sheet(tmp_path))
    study.groups = {"A": "G00", "B": "G00", "C": "G01"}
    layout = driver.Layout(str(tmp_path / "study"))
    os.makedirs(layout.clean_reads)
    for sample in ("A", "B", "C"):
        for mate, path in enumerate(layout.clean_pair(sample), start=1):
            with open(path, "w") as fh:
                fh.write("@%s/%d\nACGT\n+\nIIII\n" % (sample, mate))
    driver.concatenate_for_groups(layout, study, False)
    first, second = layout.group_pair("G00")
    with open(first) as fh:
        assert fh.read() == "@A/1\nACGT\n+\nIIII\n@B/1\nACGT\n+\nIIII\n"
    with open(second) as fh:
        assert fh.read() == "@A/2\nACGT\n+\nIIII\n@B/2\nACGT\n+\nIIII\n"
    # Nothing is written for the one-sample group: it is assembled from its own reads.
    assert not os.path.exists(layout.group_pair("G01")[0])


def test_a_concatenation_that_is_already_current_is_not_rebuilt(tmp_path, capsys):
    study = driver.load_sheet(_sheet(tmp_path))
    study.groups = {"A": "G00", "B": "G00", "C": "G01"}
    layout = driver.Layout(str(tmp_path / "study"))
    os.makedirs(layout.clean_reads)
    for sample in ("A", "B"):
        for path in layout.clean_pair(sample):
            with open(path, "w") as fh:
                fh.write("@r\nACGT\n+\nIIII\n")
    driver.concatenate_for_groups(layout, study, False)
    capsys.readouterr()
    driver.concatenate_for_groups(layout, study, False)
    assert "is already up to date" in unbanner(capsys.readouterr().out)


def test_the_assembly_stage_concatenates_a_grouped_cohort(tmp_path, monkeypatch):
    """`_before_group` builds a group's reads before the assembly stage, as it does ALL_READS."""
    calls: list = []
    monkeypatch.setattr(
        driver, "concatenate_for_groups", lambda layout, study, dry: calls.append("groups")
    )
    monkeypatch.setattr(driver, "announcement", lambda *args, **kwargs: None)
    study = driver.load_sheet(_sheet(tmp_path))
    study.groups = {"A": "G00", "B": "G00", "C": "G01"}
    layout = driver.Layout(str(tmp_path / "study"))
    driver._before_group(
        driver.Step(name="assembly:G00", module="assembly", argv=[]), layout, study, False
    )
    assert calls == ["groups"]
    # A binning step does not rebuild the reads, and an ungrouped study has nothing to build.
    driver._before_group(
        driver.Step(name="binning:G00", module="binning", argv=[]), layout, study, False
    )
    study.groups = {}
    driver._before_group(
        driver.Step(name="assembly:A", module="assembly", argv=[]), layout, study, False
    )
    assert calls == ["groups"]


def test_the_strategy_record_counts_the_assemblies(tmp_path):
    """A catalogue from five grouped assemblies is not comparable with one from fifty."""
    study = driver.load_sheet(_sheet(tmp_path))
    assert driver.strategy_record(study)["assemblies"] == 3
    study.groups = {"A": "G00", "B": "G00", "C": "G01"}
    assert driver.strategy_record(study)["assemblies"] == 2


def test_the_shipped_grouper_is_the_arm_the_benchmark_marks_as_default():
    """The code and benchmarks/configurations.toml must name the same default grouper.

    Otherwise the results table ranks the alternatives against a configuration that does not run,
    which has happened before (`refinement_completeness`).
    """
    from metawrap2.benchmark import load_configurations
    from metawrap2.modules import group_samples

    shipped = [v for v in load_configurations()["sample_grouping"].variants if v.default]
    assert len(shipped) == 1, "exactly one sample_grouping variant may be the default"
    args = list(shipped[0].args)
    assert args[args.index("--grouper") + 1] == group_samples.DEFAULT_GROUPER
    assert shipped[0].name == group_samples.DEFAULT_GROUPER


def test_grouper_none_without_groups_in_the_sheet_says_what_to_do(tmp_path, monkeypatch, capsys):
    """`--grouper none` means "use the groups I gave you", so an ungrouped sheet is an error."""
    study = driver.load_sheet(_sheet(tmp_path))
    layout = driver.Layout(str(tmp_path / "study"))
    monkeypatch.setattr(
        driver, "run_step", lambda *args, **kwargs: pytest.fail("the grouper must not run")
    )
    with pytest.raises(SystemExit):
        driver.compute_groups(study, layout, 4, 8, None, [], False, grouper="none")
    said = unbanner(capsys.readouterr().out)
    assert "`group = ` key" in said and "--no-grouping" in said
