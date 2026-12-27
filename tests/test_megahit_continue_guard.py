"""``--continue`` is passed only when MEGAHIT can actually resume the directory.

MEGAHIT 1.2.9 in continue mode reloads ``options.json``, skips the steps ``checkpoints.txt`` logs as
done (numbered 0, 1, 2, ... in the order they run, one ``N<TAB>done`` line each) and reads their
files back from the temporary directory the options name. When those files are gone it exits in
seconds, and again on every later attempt, so one interruption used to make an assembly fail
permanently. Up to 2.1.12 the guard looked for ``opts.txt`` and read the step numbers as k values,
so no real MEGAHIT directory was ever resumed.
"""

import json
import os

import pytest

from metawrap2 import command
from metawrap2.modules.assembly import (
    MEGAHIT_CONTINUE,
    MEGAHIT_CONTINUE_MARKER,
    MEGAHIT_LEFTOVERS,
    MEGAHIT_PAIRED,
    megahit_restart,
    megahit_resumable,
)


@pytest.fixture(autouse=True)
def _plain_run(monkeypatch):
    monkeypatch.setattr(command.runner, "force", False)
    monkeypatch.setattr(command.runner, "dry_run", False)


def _attempt(tmp_path, *, options=True, steps=4, temp_files=True, finished=False):
    """A MEGAHIT directory as 1.2.9 leaves it after *steps* completed steps."""
    out = tmp_path / "megahit"
    (out / "intermediate_contigs").mkdir(parents=True)
    temp = tmp_path / "scratch" / "megahit_tmp_abc"
    temp.mkdir(parents=True)
    if temp_files:
        (temp / "reads.lib").write_text("pe a_1.fq a_2.fq\n")
        (temp / "reads.lib.bin").write_bytes(b"\0" * 8)
    if options:
        (out / "options.json").write_text(json.dumps({"temp_dir": str(temp), "k_list": [21, 29]}))
    (out / "checkpoints.txt").write_text("".join("%d\tdone\n" % i for i in range(steps)))
    if finished:
        (out / "final.contigs.fa").write_text(">k29_1\nACGT\n")
        (out / "done").write_text("")
    return str(out)


def test_a_directory_that_does_not_exist_is_not_resumable(tmp_path):
    assert megahit_resumable(str(tmp_path / "nothing")) is False


def test_an_interrupted_run_with_its_temporary_files_is_resumable(tmp_path):
    assert megahit_resumable(_attempt(tmp_path)) is True


def test_a_run_whose_temporary_files_were_removed_is_not_resumable(tmp_path):
    # MetaWrap2 removes its scratch on an error or a signal; continue mode would then die on it
    assert megahit_resumable(_attempt(tmp_path, temp_files=False)) is False


def test_a_directory_with_no_saved_options_is_not_resumable(tmp_path):
    assert megahit_resumable(_attempt(tmp_path, options=False)) is False


def test_only_the_read_library_done_is_not_worth_resuming(tmp_path):
    assert megahit_resumable(_attempt(tmp_path, steps=0)) is False
    assert megahit_resumable(_attempt(tmp_path / "b", steps=1)) is False
    assert megahit_resumable(_attempt(tmp_path / "c", steps=2)) is True


def test_a_finished_assembly_resumes_without_its_temporary_files(tmp_path):
    out = _attempt(tmp_path, steps=9, temp_files=False, finished=True)
    assert megahit_resumable(out) is True


def test_unparseable_options_are_not_resumable(tmp_path):
    out = _attempt(tmp_path)
    with open(os.path.join(out, "options.json"), "w") as handle:
        handle.write("not json")
    assert megahit_resumable(out) is False


def test_the_flag_is_not_in_the_base_command(tmp_path):
    assert "--continue" not in MEGAHIT_PAIRED
    assert MEGAHIT_CONTINUE.strip() == "--continue"


def test_both_megahit_calls_resume_the_same_way(tmp_path):
    """Both MEGAHIT calls go through the same guard; the leftover one used to have none."""
    out = _attempt(tmp_path)
    assert megahit_restart(MEGAHIT_LEFTOVERS, out).endswith(MEGAHIT_CONTINUE)
    os.remove(os.path.join(out, MEGAHIT_CONTINUE_MARKER))
    assert megahit_restart(MEGAHIT_PAIRED, out).endswith(MEGAHIT_CONTINUE)


def test_a_directory_continue_cannot_use_is_cleared_rather_than_left_to_fail(tmp_path):
    out = _attempt(tmp_path, temp_files=False)
    assert megahit_restart(MEGAHIT_LEFTOVERS, out) == MEGAHIT_LEFTOVERS
    assert not os.path.isdir(out)


def test_a_continue_that_logged_no_new_step_is_not_tried_again(tmp_path):
    out = _attempt(tmp_path, steps=4)
    assert megahit_restart(MEGAHIT_PAIRED, out).endswith(MEGAHIT_CONTINUE)
    # that attempt failed without logging step 4: the next call clears and starts over
    assert megahit_resumable(out) is False
    assert megahit_restart(MEGAHIT_PAIRED, out) == MEGAHIT_PAIRED
    assert not os.path.isdir(out)


def test_a_continue_that_made_progress_may_be_resumed_again(tmp_path):
    out = _attempt(tmp_path, steps=4)
    megahit_restart(MEGAHIT_PAIRED, out)
    with open(os.path.join(out, "checkpoints.txt"), "a") as handle:
        handle.write("4\tdone\n")
    assert megahit_resumable(out) is True


def test_force_clears_a_resumable_directory(tmp_path, monkeypatch):
    out = _attempt(tmp_path)
    monkeypatch.setattr(command.runner, "force", True)
    assert megahit_restart(MEGAHIT_PAIRED, out) == MEGAHIT_PAIRED
    assert not os.path.isdir(out)


def test_a_dry_run_neither_clears_nor_marks(tmp_path, monkeypatch):
    out = _attempt(tmp_path)
    monkeypatch.setattr(command.runner, "dry_run", True)
    assert megahit_restart(MEGAHIT_PAIRED, out).endswith(MEGAHIT_CONTINUE)
    assert not os.path.exists(os.path.join(out, MEGAHIT_CONTINUE_MARKER))
    monkeypatch.setattr(command.runner, "force", True)
    assert megahit_restart(MEGAHIT_PAIRED, out) == MEGAHIT_PAIRED
    assert os.path.isdir(out)
