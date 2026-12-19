"""Stage markers that record the options a stage ran with, and per-process scratch directories."""

from __future__ import annotations

import argparse
import json
import os

import pytest

from metawrap2 import command, scratch
from metawrap2.checkpoint import Checkpoint, params_fingerprint, stage_options


@pytest.fixture(autouse=True)
def _reset_runner():
    command.runner.configure(resume=False, force=False, dry_run=False)
    scratch.forget_created()
    yield
    command.runner.configure(resume=False, force=False, dry_run=False)
    scratch.forget_created()


def test_stage_options_picks_the_named_options():
    args = argparse.Namespace(min_len=1500, threads=8, binsplit="")
    assert stage_options(args, "min_len", "binsplit", "absent", device="cuda") == {
        "min_len": 1500,
        "binsplit": "",
        "absent": None,
        "device": "cuda",
    }


def test_a_stage_with_changed_options_runs_again_on_resume(tmp_path, capsys):
    first = Checkpoint(str(tmp_path), resume=True)
    assert first.todo("metabat2", params={"min_len": 1500})
    first.done("metabat2")
    again = Checkpoint(str(tmp_path), resume=True)
    assert again.todo("metabat2", params={"min_len": 1500}) is False
    assert again.todo("metabat2", params={"min_len": 2500}) is True
    assert again.changed_parameters("metabat2")
    assert "options differ" in capsys.readouterr().out


def test_a_marker_written_before_stages_kept_options_counts_as_matching(tmp_path):
    """Old markers hold no digest. Taking that as a change would re-run every finished stage."""
    steps = tmp_path / ".metawrap2" / "steps"
    steps.mkdir(parents=True)
    (steps / "metabat2.done").write_text(json.dumps({"status": "done", "dry_run": False}))
    (steps / "maxbin2.done").write_text("done\n")
    ckpt = Checkpoint(str(tmp_path), resume=True)
    assert ckpt.todo("metabat2", params={"min_len": 2500}) is False
    assert ckpt.todo("maxbin2", params={"min_len": 2500}) is False
    assert ckpt.changed("metabat2", {"min_len": 2500}) is False


def test_changed_tells_a_finished_stage_with_other_options(tmp_path):
    ckpt = Checkpoint(str(tmp_path), resume=True)
    ckpt.todo("finalize", params={"c": 70})
    ckpt.done("finalize")
    assert ckpt.changed("finalize", {"c": 70}) is False
    assert ckpt.changed("finalize", {"c": 90}) is True
    assert ckpt.changed("never_ran", {"c": 90}) is False
    marker = json.loads((tmp_path / ".metawrap2" / "steps" / "finalize.done").read_text())
    assert marker["params"] == params_fingerprint({"c": 70})


# --- A4: scratch under a shared root ------------------------------------------------------------


class _Settings:
    def __init__(self, root=""):
        self.scratch_dir = root


def test_two_steps_under_a_shared_scratch_root_get_different_directories(tmp_path, monkeypatch):
    root = str(tmp_path / "scratch")
    a = scratch.scratch_dir(_Settings(root), str(tmp_path / "assembly_A"), "metaspades")
    b = scratch.scratch_dir(_Settings(root), str(tmp_path / "assembly_B"), "metaspades")
    assert a != b
    assert os.path.dirname(os.path.dirname(a)) == root


def test_one_step_finishing_leaves_another_steps_scratch_alone(tmp_path, monkeypatch):
    """Both steps used <root>/metaspades, and the first cleanup removed the other's live files."""
    root = str(tmp_path / "scratch")
    monkeypatch.setattr(os, "getpid", lambda: 1111)
    theirs = scratch.scratch_dir(_Settings(root), str(tmp_path / "study"), "metaspades")
    with open(os.path.join(theirs, "live.fq"), "w") as fh:
        fh.write("x")
    scratch.forget_created()  # that one belongs to another process
    monkeypatch.setattr(os, "getpid", lambda: 2222)
    mine = scratch.scratch_dir(_Settings(root), str(tmp_path / "study"), "metaspades")
    removed = scratch.cleanup()
    assert mine in removed and not os.path.exists(mine)
    assert os.path.isfile(os.path.join(theirs, "live.fq"))
    assert os.path.isdir(root)


def test_the_environment_variable_root_is_also_made_per_process(tmp_path, monkeypatch):
    monkeypatch.setenv("METAWRAP2_SCRATCH", str(tmp_path / "env_scratch"))
    path = scratch.scratch_dir(_Settings(), str(tmp_path / "out"), "megahit")
    assert os.path.basename(os.path.dirname(path)).startswith("mw2-out-")
    assert path.endswith("-%d%smegahit" % (os.getpid(), os.sep))
