"""One upstream flag should not cost a user the whole module.

Every assembler command in `assembly` is a fixed template, so a flag the module does not expose
used to leave a fork-or-bypass choice: calling the assembler directly loses the contig renaming,
the length filter, the graph step and the cost record. `--megahit-args` and `--metaspades-args` are
the escape hatch, and what they may not do is move the output or change the budgets the rest of the
run assumes.
"""

import pytest

from metawrap2.modules.assembly import (
    MEGAHIT_PAIRED,
    METASPADES,
    RESERVED_ASSEMBLER_ARGS,
    with_assembler_args,
)


def test_nothing_is_appended_by_default():
    assert with_assembler_args(MEGAHIT_PAIRED, None) == MEGAHIT_PAIRED
    assert with_assembler_args(MEGAHIT_PAIRED, "") == MEGAHIT_PAIRED
    assert with_assembler_args(MEGAHIT_PAIRED, "   ") == MEGAHIT_PAIRED


def test_extra_flags_land_at_the_end_of_the_command():
    out = with_assembler_args(MEGAHIT_PAIRED, "--no-local --min-count 3")
    assert out == MEGAHIT_PAIRED + " --no-local --min-count 3"
    assert out.startswith("megahit ")


def test_the_other_assembler_takes_its_own():
    assert with_assembler_args(METASPADES, "--only-assembler") == METASPADES + " --only-assembler"


@pytest.mark.parametrize("flag", ["-o", "--out-dir", "-t", "-m", "--tmp-dir", "-1", "-2"])
def test_an_argument_the_module_sets_itself_is_refused(flag):
    with pytest.raises(SystemExit):
        with_assembler_args(MEGAHIT_PAIRED, "%s /somewhere/else" % flag)


def test_the_refusal_also_catches_the_equals_spelling():
    with pytest.raises(SystemExit):
        with_assembler_args(MEGAHIT_PAIRED, "--tmp-dir=/somewhere/else")


def test_a_flag_whose_name_merely_starts_like_a_reserved_one_is_allowed():
    # --min-count is not -m; a prefix test rather than an exact one would have refused it
    out = with_assembler_args(MEGAHIT_PAIRED, "--min-count 3")
    assert out.endswith("--min-count 3")


def test_the_reserved_list_covers_everything_the_templates_set():
    for template in (MEGAHIT_PAIRED, METASPADES):
        for token in template.split():
            if token.startswith("-") and not token.startswith("--continue"):
                assert token in RESERVED_ASSEMBLER_ARGS, token
