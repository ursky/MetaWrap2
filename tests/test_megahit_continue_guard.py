"""``--continue`` is passed only when MEGAHIT can actually resume the directory.

MEGAHIT in continue mode reads `checkpoints.txt` and the per-k contigs those checkpoints name. An
attempt killed between writing a checkpoint and finishing its contigs leaves a directory continue
mode cannot use: it exits in seconds on `Cannot open .../intermediate_contigs/...`, and it does so
again on every later attempt, so one interruption used to make an assembly fail permanently. The
mechanism is MEGAHIT's own; the field report that first pointed at it was later withdrawn, having
reproduced its failures with MetaWrap2 out of the loop.
"""

import os

from metawrap2.modules.assembly import (
    MEGAHIT_CONTINUE,
    MEGAHIT_LEFTOVERS,
    MEGAHIT_PAIRED,
    megahit_restart,
    megahit_resumable,
)


def _attempt(tmp_path, *, opts=True, checkpoints=("k79",), contigs=("k79",)):
    out = tmp_path / "megahit"
    (out / "intermediate_contigs").mkdir(parents=True)
    if opts:
        (out / "opts.txt").write_text("-k 21,29,39\n")
    if checkpoints is not None:
        (out / "checkpoints.txt").write_text("".join("%s done\n" % k for k in checkpoints))
    for k in contigs:
        (out / "intermediate_contigs" / ("%s.contigs.fa" % k)).write_text(">c\nACGT\n")
    return str(out)


def test_a_directory_that_does_not_exist_is_not_resumable(tmp_path):
    assert megahit_resumable(str(tmp_path / "nothing")) is False


def test_a_complete_checkpoint_with_its_contigs_is_resumable(tmp_path):
    assert megahit_resumable(_attempt(tmp_path)) is True


def test_a_checkpoint_whose_contigs_were_never_finished_is_not_resumable(tmp_path):
    # the failure the guard exists for: the checkpoint says k79, the contigs are not there
    assert megahit_resumable(_attempt(tmp_path, contigs=())) is False


def test_a_directory_with_no_checkpoints_file_is_not_resumable(tmp_path):
    assert megahit_resumable(_attempt(tmp_path, checkpoints=None)) is False


def test_an_empty_checkpoints_file_is_not_resumable(tmp_path):
    assert megahit_resumable(_attempt(tmp_path, checkpoints=())) is False


def test_a_directory_with_no_saved_options_is_not_resumable(tmp_path):
    assert megahit_resumable(_attempt(tmp_path, opts=False)) is False


def test_several_checkpoints_need_every_one_of_their_contigs(tmp_path):
    whole = _attempt(tmp_path / "a", checkpoints=("k79", "k99"), contigs=("k79", "k99"))
    partial = _attempt(tmp_path / "b", checkpoints=("k79", "k99"), contigs=("k79",))
    assert megahit_resumable(whole) is True
    assert megahit_resumable(partial) is False


def test_the_flag_is_not_in_the_base_command(tmp_path):
    assert "--continue" not in MEGAHIT_PAIRED
    assert MEGAHIT_CONTINUE.strip() == "--continue"
    assert "--continue" in (MEGAHIT_PAIRED + MEGAHIT_CONTINUE)


def test_a_finished_assembly_is_resumable_when_its_checkpoints_are_intact(tmp_path):
    out = _attempt(tmp_path)
    open(os.path.join(out, "final.contigs.fa"), "w").close()
    assert megahit_resumable(out) is True


def test_the_hybrid_leftover_assembly_resumes_the_same_way_as_the_paired_one(tmp_path):
    """Both MEGAHIT calls go through the same guard; the leftover one used to have none."""
    out = _attempt(tmp_path)
    assert megahit_restart(MEGAHIT_LEFTOVERS, out).endswith(MEGAHIT_CONTINUE)
    assert megahit_restart(MEGAHIT_PAIRED, out).endswith(MEGAHIT_CONTINUE)


def test_a_leftover_directory_continue_cannot_use_is_cleared_rather_than_left_to_fail(tmp_path):
    out = _attempt(tmp_path, contigs=())
    assert megahit_restart(MEGAHIT_LEFTOVERS, out) == MEGAHIT_LEFTOVERS
    assert not os.path.isdir(out)
