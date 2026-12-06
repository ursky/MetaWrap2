"""minimap2's index batch size is set from the assembly, because a split index is a wrong answer.

minimap2 loads at most ``-I`` bases into one index part and maps the reads against one part at a
time, emitting an alignment pass per part. A read's best hit can then be in a part it was never
compared against, so a contig's depth is computed against part of the reference. Nothing in
minimap2's output says the index was split, and MetaWrap2 uses these alignments only to estimate
coverage, so the failure is silent and lands in the depth table.
"""

import os

from metawrap2.aligners import (
    ALIGNERS,
    MINIMAP2_DEFAULT_BATCH_BP,
    minimap2_batch_bp,
    with_index_batch,
)


def _assembly(tmp_path, size):
    """A file of *size* bytes standing in for an assembly, without writing that many bytes."""
    path = tmp_path / "assembly.fa"
    with open(path, "wb") as handle:
        handle.truncate(size)
    assert os.path.getsize(path) == size
    return str(path)


def test_an_assembly_under_the_default_needs_no_batch_size(tmp_path):
    assert minimap2_batch_bp(_assembly(tmp_path, 4_000_000)) is None


def test_an_assembly_at_the_default_needs_no_batch_size(tmp_path):
    assert minimap2_batch_bp(_assembly(tmp_path, MINIMAP2_DEFAULT_BATCH_BP)) is None


def test_an_assembly_over_the_default_is_rounded_up_to_a_whole_gigabase(tmp_path):
    # 8.4 Gbp of sequence: 9G covers it, and 8G would leave part of the assembly in a second part.
    assert minimap2_batch_bp(_assembly(tmp_path, 8_400_000_000)) == 9_000_000_000


def test_a_missing_assembly_asks_for_no_batch_size(tmp_path):
    assert minimap2_batch_bp(str(tmp_path / "gone.fa")) is None


def test_the_index_command_gains_the_flag_before_the_output(tmp_path):
    cmd, batch = with_index_batch(
        ALIGNERS["minimap2"]["index_cmd"], "minimap2", _assembly(tmp_path, 12_000_000_000)
    )
    assert batch == 12_000_000_000
    assert cmd == "minimap2 -x sr -I 12G -d {index} {assembly}"


def test_a_small_assembly_leaves_the_command_alone(tmp_path):
    cmd, batch = with_index_batch(
        ALIGNERS["minimap2"]["index_cmd"], "minimap2", _assembly(tmp_path, 1_000_000)
    )
    assert batch is None
    assert cmd == ALIGNERS["minimap2"]["index_cmd"]


def test_the_flag_is_not_added_twice(tmp_path):
    once, _ = with_index_batch(
        ALIGNERS["minimap2"]["index_cmd"], "minimap2", _assembly(tmp_path, 12_000_000_000)
    )
    twice, batch = with_index_batch(once, "minimap2", _assembly(tmp_path, 12_000_000_000))
    assert twice == once
    assert batch is None


def test_the_other_aligners_index_whole_references_and_are_left_alone(tmp_path):
    big = _assembly(tmp_path, 12_000_000_000)
    for name in ("bwa", "bwa-mem2"):
        cmd, batch = with_index_batch(ALIGNERS[name]["index_cmd"], name, big)
        assert (cmd, batch) == (ALIGNERS[name]["index_cmd"], None)
