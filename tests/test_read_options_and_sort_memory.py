"""`-1`/`-2` work wherever reads are taken, and `-m` means something in every module.

`assembly` takes one sample as `-1 x_1.fq -2 x_2.fq` while `binning` and `coverage` take every
sample's files positionally. Passing the assembly spelling to the others used to be eaten by
argparse as negative-number-like positional tokens: the run reached input validation and reported
four unreadable "read files", two of which were `-1` and `-2`. Three users read that as a problem
with their data.
"""

import pytest

from metawrap2.modules._common import SORT_MEMORY_CEILING_MB, sort_memory_per_thread
from metawrap2.modules.binning import _parse_args as binning_args
from metawrap2.modules.coverage import _parse_args as coverage_args

COVERAGE = ["-o", "out", "-a", "asm=assembly.fa"]
BINNING = ["-a", "assembly.fa", "-o", "out"]


@pytest.mark.parametrize(
    "parse,base",
    [(coverage_args, COVERAGE), (binning_args, BINNING)],
    ids=["coverage", "binning"],
)
def test_a_pair_given_as_minus_one_and_two_becomes_the_read_list(parse, base):
    args = parse(base + ["-1", "s_1.fq", "-2", "s_2.fq"])
    assert args.reads == ["s_1.fq", "s_2.fq"]


@pytest.mark.parametrize(
    "parse,base",
    [(coverage_args, COVERAGE), (binning_args, BINNING)],
    ids=["coverage", "binning"],
)
def test_the_flags_repeat_for_several_samples_and_mix_with_positional_reads(parse, base):
    args = parse(
        base + ["x_1.fq", "x_2.fq", "-1", "a_1.fq", "-2", "a_2.fq", "-1", "b_1.fq", "-2", "b_2.fq"]
    )
    assert args.reads == ["x_1.fq", "x_2.fq", "a_1.fq", "b_1.fq", "a_2.fq", "b_2.fq"]


@pytest.mark.parametrize(
    "parse,base",
    [(coverage_args, COVERAGE), (binning_args, BINNING)],
    ids=["coverage", "binning"],
)
def test_an_unpaired_minus_one_is_refused_before_anything_runs(parse, base, capsys):
    with pytest.raises(SystemExit):
        parse(base + ["-1", "s_1.fq"])
    assert "each -1 needs the matching -2" in capsys.readouterr().err


@pytest.mark.parametrize(
    "parse,base",
    [(coverage_args, COVERAGE), (binning_args, BINNING)],
    ids=["coverage", "binning"],
)
def test_a_flag_read_as_a_read_file_says_so_by_name(parse, base, capsys):
    with pytest.raises(SystemExit):
        parse(base + ["--not-an-option", "s_1.fq"])
    err = capsys.readouterr().err
    assert "not an option" in err or "unrecognized arguments" in err


def test_coverage_takes_a_memory_budget_like_every_other_module():
    args = coverage_args(COVERAGE + ["s_1.fq", "s_2.fq", "-m", "40"])
    assert args.memory == 40


def test_the_sort_buffer_follows_the_budget_between_the_floor_and_the_ceiling():
    # samtools' own default is 768M per thread, which eight sort threads turn into about 6 GB
    # whatever -m said, so an unset budget keeps samtools' default and a set one is honoured.
    assert sort_memory_per_thread(None, 8) == "768M"
    assert sort_memory_per_thread(40, 8) == "1280M"
    assert sort_memory_per_thread(1, 8) == "256M"
    assert sort_memory_per_thread(40, 0) == "768M"


def test_a_large_budget_does_not_make_the_sort_hold_a_whole_sample():
    # samtools holds records until -m x threads fills, so a quarter of a large server's budget let
    # one deep sample's sort reach hundreds of GB. The sorted BAM is the same at any buffer size.
    assert sort_memory_per_thread(160, 8) == "%dM" % SORT_MEMORY_CEILING_MB
    assert sort_memory_per_thread(1200, 8) == "%dM" % SORT_MEMORY_CEILING_MB
