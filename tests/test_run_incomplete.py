"""RUN_INCOMPLETE: a run that stops early says so at the top of its output folder.

A run stopped by an error, the disk ceiling or a signal leaves a partial tree, and a tool that
globs ``metawrap_*_bins`` cannot tell it from a run that recovered nothing. The marker is written
when the run starts, rewritten with the step and the reason if it stops early, and removed when it
finishes. bin_refinement is the module under test; the marker is written by the shared
``start_run``/``finish_run``, so every module gets it.
"""

from __future__ import annotations

import os
import signal

import pytest
import test_consolidator as helpers

from metawrap2 import checkm, cli, limits
from metawrap2.modules import _common

MARKER = _common.INCOMPLETE_MARKER


@pytest.fixture
def fake_checkm(scored_dirs):
    return scored_dirs


scored_dirs = helpers.scored_dirs


def _argv(root, extra=()):
    dirs = helpers._inputs(root)
    out = root / "refined"
    argv = ["bin_refinement", "-o", str(out), "-t", "1", "-m", "8", "-x", "10", "--skip-gunc"]
    return argv + ["-A", dirs[0], "-B", dirs[1], *extra], str(out)


def _marker(out):
    with open(os.path.join(out, MARKER)) as fh:
        return fh.read()


def test_a_finished_run_leaves_no_marker(tmp_path, fake_checkm):
    argv, out = _argv(tmp_path, ["-c", "50"])
    assert cli.main(argv) == 0
    assert not os.path.exists(os.path.join(out, MARKER))
    assert os.path.isdir(os.path.join(out, "metawrap_50_10_bins"))


def _short_of_the_request(bins_dir, **kwargs):
    """Score every bin at 60% complete, below a -c 90 request."""
    path = helpers._fake_run_checkm(bins_dir, **kwargs)
    with open(path) as fh:
        rows = [r for r in fh.read().split("\n") if r]
    with open(path, "w") as fh:
        for i, row in enumerate(rows):
            cells = row.split("\t")
            if i and len(cells) > 2:
                cells[1] = "60.0"
            fh.write("\t".join(cells) + "\n")
    return path


def test_a_gated_run_that_meets_nothing_finishes_with_an_empty_set(
    tmp_path, fake_checkm, monkeypatch, capsys
):
    # -c and -x are a gate under --consolidator strict-refiner, so nothing meeting them is an
    # answer: the final set is written empty and the run succeeds, so that one sample with no
    # genome at the request does not stop a study.
    monkeypatch.setattr(helpers.bin_refinement._checkm, "run_checkm", _short_of_the_request)
    monkeypatch.setattr(checkm, "run_checkm", _short_of_the_request)
    argv, out = _argv(tmp_path, ["-c", "90", "--consolidator", "strict-refiner"])
    assert cli.main(argv) == 0
    assert not os.path.exists(os.path.join(out, MARKER))
    final = os.path.join(out, "metawrap_90_10_bins")
    assert os.path.isdir(final) and not os.listdir(final)
    with open(final + ".stats.tsv") as fh:
        assert len(fh.read().splitlines()) == 1
    captured = capsys.readouterr()
    assert "writing an empty final bin set" in " ".join((captured.out + captured.err).split())


def test_an_error_leaves_the_step_and_the_reason_and_exits_non_zero(
    tmp_path, fake_checkm, monkeypatch, capsys
):
    # The finalize re-score fails, so the run stops in its finalize step.
    real = helpers.bin_refinement._checkm.run_checkm_cached

    def fails_on_the_final_set(bins_dir, *args, **kwargs):
        if os.path.basename(str(bins_dir)) == "binsO":
            _common.error("CheckM failed on the final set")
        return real(bins_dir, *args, **kwargs)

    monkeypatch.setattr(helpers.bin_refinement._checkm, "run_checkm_cached", fails_on_the_final_set)
    argv, out = _argv(tmp_path, ["-c", "50", "--consolidator", "strict-refiner"])
    with pytest.raises(SystemExit) as stopped:
        cli.main(argv)
    assert stopped.value.code == 1
    text = _marker(out)
    assert "metawrap2 bin_refinement stopped before finishing (failed)" in text
    assert "Step: finalize" in text and "Last finished step: consolidate" in text
    assert "Reason: CheckM failed on the final set" in text
    assert "--resume" in text
    err = capsys.readouterr().err
    assert "metawrap2 bin_refinement: error: CheckM failed on the final set" in err


def test_a_disk_stop_is_reported_and_a_resume_removes_the_marker(
    tmp_path, monkeypatch, fake_checkm, capsys
):
    real = checkm.run_checkm

    def disk_fills(bins_dir, **kwargs):
        monitor = limits.DiskMonitor([], limits.resolve())
        monitor.tripped = limits.DiskState(
            path=str(tmp_path), total_bytes=1000, used_bytes=950, ceiling_bytes=700
        )
        monkeypatch.setattr(_common, "_active_disk_monitor", monitor)
        raise KeyboardInterrupt

    monkeypatch.setattr(checkm, "run_checkm", disk_fills)
    argv, out = _argv(tmp_path, ["-c", "50"])
    assert cli.main(argv) == 130
    text = _marker(out)
    assert "stopped before finishing (interrupted)" in text
    assert "Step: checkm" in text
    assert "Reason: the disk ceiling was reached:" in text and "95% full" in text
    assert "Stopped before finishing" in capsys.readouterr().err
    assert not os.path.exists(os.path.join(out, "metawrap_50_10_bins"))

    monkeypatch.setattr(checkm, "run_checkm", real)
    assert cli.main(["--resume"] + argv) == 0
    assert not os.path.exists(os.path.join(out, MARKER))
    assert os.path.isdir(os.path.join(out, "metawrap_50_10_bins"))


def test_a_signal_leaves_the_marker_with_the_step_and_the_signal(
    tmp_path, monkeypatch, fake_checkm
):
    """A scheduler's SIGTERM unwinds like Ctrl-C, so the marker is rewritten with the reason."""

    def stopped_by_sigterm(bins_dir, **kwargs):
        os.kill(os.getpid(), signal.SIGTERM)

    monkeypatch.setattr(checkm, "run_checkm", stopped_by_sigterm)
    argv, out = _argv(tmp_path, ["-c", "50"])
    assert cli.main(argv) == 128 + int(signal.SIGTERM)
    text = _marker(out)
    assert "stopped before finishing (interrupted)" in text
    assert "Step: checkm" in text
    assert "Reason: stopped by SIGTERM" in text
    assert not os.path.exists(os.path.join(out, "metawrap_50_10_bins"))


def test_the_output_tree_of_a_finished_run_does_not_contradict_the_marker(tmp_path, fake_checkm):
    """What is left on disk agrees with the marker, so a checker needs only the marker.

    The working bin sets are moved under work_files when the run finishes, so their absence from
    the output root is not an abort signature. Binning_refiner's ``Refined_*`` directory exists
    only while it is being written.
    """
    argv, out = _argv(tmp_path, ["-c", "50"])
    assert cli.main(argv) == 0
    assert not os.path.exists(os.path.join(out, MARKER))
    assert os.path.isdir(os.path.join(out, "metawrap_50_10_bins"))
    assert not [name for name in os.listdir(out) if name.startswith("Refined_")]
    work = os.path.join(out, "work_files")
    assert [name for name in os.listdir(work) if name.startswith("bins")]
    assert not [name for name in os.listdir(out) if name.startswith("bins")]


def test_the_marker_alone_does_not_count_as_an_earlier_run(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    (out / MARKER).write_text("metawrap2 x started\n")
    assert not _common._has_prior_output(str(out))
