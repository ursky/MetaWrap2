"""``coverage --cleanup``: the catalogue-wide depth table goes, and nothing else does.

The flag buys one file here, and that is the point of it: one name and one meaning in every
module. The table is contigs by samples over every assembly in the cohort, hundreds of MB on a
large one, and `split_depth_table` has written each assembly's slice by the time it is removed.

Everything else this module writes is either a declared output of the step (the slices, and the
per-assembly BAMs of ``--split-bams``, which the cohort binning steps read with ``--bams``) or is
already discarded by default with a narrower flag deciding it (``--keep-bams``,
``--keep-catalogue``). The tests below are what keeps that true.
"""

from __future__ import annotations

import os

import pytest

from metawrap2 import cleanup, command
from metawrap2.commands import run as driver
from metawrap2.modules import coverage


@pytest.fixture(autouse=True)
def _a_real_run():
    """A real run unless a test says otherwise; conftest puts the runner back afterwards."""
    command.runner.configure(dry_run=False, resume=False, force=False)


def _write(path: str, size: int = 4096) -> str:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as handle:
        handle.write(b"x" * size)
    return path


def test_cleanup_is_off_unless_it_is_asked_for():
    argv = ["-a", "asm.fa", "-o", "out", "r_1.fastq", "r_2.fastq"]
    assert coverage._parse_args(argv).cleanup is False
    assert coverage._parse_args(argv + ["--cleanup"]).cleanup is True


def test_the_flag_is_worded_by_the_shared_helper(capsys):
    """So the sentence a user reads is the same here as in the four modules that had it first."""
    with pytest.raises(SystemExit):
        coverage._parse_args(["--help"])
    help_text = " ".join(capsys.readouterr().out.split())
    assert cleanup.FLAG in help_text
    assert "with --dry-run the sizes are printed and nothing is deleted" in help_text
    assert coverage.CATALOGUE_DEPTH in help_text, "the help has to name what goes"


def test_the_catalogue_table_is_the_only_target(tmp_path):
    out = str(tmp_path / "cov")
    targets = coverage.cleanup_targets(out)
    assert targets == [os.path.join(out, coverage.CATALOGUE_DEPTH)]


def test_the_slices_the_binners_read_are_not_targets(tmp_path):
    """They are the step's outputs, and `binning --depth` is given them by name."""
    out = str(tmp_path / "cov")
    _write(os.path.join(out, coverage.CATALOGUE_DEPTH))
    slices = [_write(os.path.join(out, coverage.DEPTH_DIR, "%s.txt" % s)) for s in ("A", "B")]
    split_bams = _write(os.path.join(out, coverage.BAMS_DIR, "A", "A.bam"))
    sketches = _write(os.path.join(out, coverage.WORK_DIR, coverage.SKETCH_DIR, "A.paired.bcsp"))
    cleanup.Cleaner(out).remove(coverage.cleanup_targets(out), "the catalogue-wide depth table")
    assert not os.path.exists(os.path.join(out, coverage.CATALOGUE_DEPTH))
    for kept in slices + [split_bams, sketches]:
        assert os.path.exists(kept), "%s is not an intermediate" % kept


def test_no_target_is_a_file_another_step_declares(tmp_path):
    """Checked against the driver's own plan for a cohort, where this module runs.

    The cohort plan declares the per-assembly slices as this step's outputs and the next steps'
    inputs, and the split BAMs too when a BAM-reading binner is selected. A target that is one of
    them, holds one of them or sits inside one of them would break the binning step that follows.
    """
    study = driver.Study(
        samples=[
            driver.Sample(name="A", r1="a_1.fq", r2="a_2.fq"),
            driver.Sample(name="B", r1="b_1.fq", r2="b_2.fq"),
        ],
        coassemble=False,
        steps=driver.COHORT_STEPS,
        groups={"A": "G", "B": "G"},
    )
    layout = driver.Layout(str(tmp_path / "study"))
    steps = driver.plan_steps(study, layout)
    declared = sorted({path for step in steps for path in step.inputs + step.outputs})
    assert declared, "the plan declares nothing, so this test would pass on nothing"
    coverage_steps = [step for step in steps if step.module == "coverage"]
    assert coverage_steps, "the cohort plan has to include the coverage step"
    for step in coverage_steps:
        out = driver._option_value(step.argv, "-o", "--output")
        for target in coverage.cleanup_targets(out):
            for path in declared:
                target, path = os.path.abspath(target), os.path.abspath(path)
                assert target != path, "%s is declared by a step" % target
                assert not path.startswith(target + os.sep), "%s would take %s" % (target, path)
                assert not target.startswith(path + os.sep), "%s is inside %s" % (target, path)


def test_an_assembly_or_a_read_file_given_on_the_command_line_is_refused(tmp_path, capsys):
    """A user who points -o at the directory holding their inputs still keeps them."""
    out = str(tmp_path / "cov")
    given = _write(os.path.join(out, coverage.CATALOGUE_DEPTH))
    cleaner = cleanup.Cleaner(out, keep=[given])
    cleaner.remove(coverage.cleanup_targets(out), "the catalogue-wide depth table")
    assert os.path.exists(given)
    assert "given on the command line" in capsys.readouterr().out


def test_the_marker_of_the_stage_that_built_the_table_is_cleared_with_it(tmp_path, monkeypatch):
    """Otherwise a --resume skips the depth stage and splits a table that is not there."""
    out = str(tmp_path / "cov")
    _write(os.path.join(out, coverage.CATALOGUE_DEPTH))
    from metawrap2 import checkpoint

    ckpt = checkpoint.Checkpoint(out, resume=True)
    ckpt.done("depth_table")
    assert not ckpt.todo("depth_table")
    args = coverage._parse_args(
        ["-a", "A=%s" % (tmp_path / "a.fa"), "-o", out, "--cleanup", str(tmp_path / "r.fq")]
    )
    coverage._cleanup_catalogue_table(args, [coverage.Assembly("A", str(tmp_path / "a.fa"))], ckpt)
    assert not os.path.exists(os.path.join(out, coverage.CATALOGUE_DEPTH))
    assert ckpt.todo("depth_table"), "the stage has to run again, since its output is gone"


def test_the_fairy_route_clears_its_own_marker(tmp_path):
    from metawrap2 import checkpoint

    out = str(tmp_path / "cov")
    _write(os.path.join(out, coverage.CATALOGUE_DEPTH))
    ckpt = checkpoint.Checkpoint(out, resume=True)
    ckpt.done("fairy_depth_table")
    args = coverage._parse_args(
        [
            "-a",
            "A=%s" % (tmp_path / "a.fa"),
            "-o",
            out,
            "--coverage",
            "fairy",
            "--cleanup",
            str(tmp_path / "r.fq"),
        ]
    )
    coverage._cleanup_catalogue_table(args, [coverage.Assembly("A", str(tmp_path / "a.fa"))], ckpt)
    assert ckpt.todo("fairy_depth_table")


def test_a_dry_run_removes_nothing_and_says_what_it_would_have(tmp_path, capsys):
    out = str(tmp_path / "cov")
    table = _write(os.path.join(out, coverage.CATALOGUE_DEPTH), size=8192)
    command.runner.configure(dry_run=True)
    cleanup.Cleaner(out).remove(coverage.cleanup_targets(out), "the catalogue-wide depth table")
    assert os.path.exists(table)
    printed = capsys.readouterr().out
    assert "would remove" in printed and "1 file(s)" in printed


def test_a_table_already_gone_is_not_a_failure(tmp_path):
    """A second --cleanup, or a run that never wrote one, has nothing to do."""
    out = str(tmp_path / "cov")
    os.makedirs(out)
    assert cleanup.Cleaner(out).remove(coverage.cleanup_targets(out), "the table") == 0
