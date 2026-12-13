"""Reading a reassembly ``.stats`` file in `scripts/choose_best_bin.py`.

The header is told from a bin by its completeness cell, through the one helper every ``.stats``
reader uses, so a bin whose own name holds a column word is still a candidate.
"""

import pytest

from metawrap2.scripts import choose_best_bin

HEADER = "bin\tcompleteness\tcontamination\tGC\tlineage\tN50\tsize\n"


def _row(name, completeness=90.0, contamination=2.0, n50=5000):
    return "%s\t%s\t%s\t0.42\troot\t%d\t1000000\n" % (name, completeness, contamination, n50)


def test_the_header_is_skipped():
    versions = choose_best_bin.parse_stats([HEADER, _row("bin.1.orig")])
    assert [v.full_name for v in versions] == ["bin.1.orig"]


def test_a_bin_whose_name_holds_a_column_word_is_still_a_candidate():
    """The check searched the whole line for "contamination", so a bin named that way was
    dropped from the choice with no message."""
    rows = [
        HEADER,
        _row("bin.contamination_hits.strict"),
        _row("bin.completeness_check.orig"),
        _row("bin.3.orig"),
    ]
    versions = choose_best_bin.parse_stats(rows)
    assert [v.full_name for v in versions] == [
        "bin.contamination_hits.strict",
        "bin.completeness_check.orig",
        "bin.3.orig",
    ]


def test_a_stats_table_with_its_columns_reordered_is_not_read_as_a_bin():
    """A first cell naming the bin column marks a header too, so an unexpected column order
    gives no ValueError-shaped surprise."""
    reordered = "bin_id\tN50\tcompleteness\tcontamination\tGC\tlineage\tsize\n"
    assert choose_best_bin.parse_stats([reordered]) == []


def test_a_row_that_cannot_be_read_is_not_a_candidate():
    assert choose_best_bin.parse_stats([HEADER, "bin.1.orig\tn/a\tn/a\t\t\t\t\n"]) == []


def test_a_row_too_short_to_hold_an_n50_is_skipped():
    assert choose_best_bin.parse_stats([HEADER, "bin.1.orig\t90\t2\n"]) == []


def test_the_best_version_of_each_bin_is_chosen_by_score_then_n50():
    rows = [
        HEADER,
        _row("bin.1.orig", completeness=70.0, contamination=1.0),
        _row("bin.1.strict", completeness=90.0, contamination=1.0),
        _row("bin.1.permissive", completeness=90.0, contamination=1.0, n50=9000),
    ]
    chosen = choose_best_bin.choose_best(choose_best_bin.parse_stats(rows), 50.0, 10.0)
    assert chosen["bin.1"].full_name == "bin.1.permissive"


@pytest.mark.parametrize(
    "completeness,contamination",
    [(70.0, 10.0), (70.0, 2.0), (90.0, 10.0)],
)
def test_a_version_scored_exactly_on_a_threshold_is_kept_by_every_reader(
    completeness, contamination
):
    """A bin at exactly -c or -x is kept here and by `refinement.passes`, which once dropped it.

    Until 2.1.11 this script was inclusive and `refinement.passes` was strict, so the same bin was
    delivered in `metawrap_70_10_bins` and absent from `passing_70_10_bins`. Both are inclusive
    now, which is what `-c` and `-x` are documented to mean, and this asserts the two agree rather
    than recording that they do not.
    """
    from metawrap2 import refinement

    rows = [HEADER, _row("bin.1.orig", completeness=completeness, contamination=contamination)]
    chosen = choose_best_bin.choose_best(choose_best_bin.parse_stats(rows), 70.0, 10.0)
    assert "bin.1" in chosen, "this script's bounds are inclusive"
    assert refinement.passes(completeness, contamination, 70.0, 10.0) is True


def test_a_bin_just_under_a_threshold_is_still_refused():
    """The inclusive bound moved by one scored value, not by a margin."""
    from metawrap2 import refinement

    assert refinement.passes(69.99, 10.0, 70.0, 10.0) is False
    assert refinement.passes(70.0, 10.01, 70.0, 10.0) is False


def test_mimag_stays_strict_where_the_standard_is_strict():
    """MIMAG calls a high-quality draft more than 90% complete and less than 5% contaminated.

    `refinement.passes` reads this software's own thresholds inclusively; `mimag.assess` reports a
    published standard, so a genome at exactly 90.0 or 5.0 is not high quality by it.
    """
    from metawrap2 import mimag, refinement

    assert mimag.HIGH_MIN_COMPLETENESS == 90.0
    assert mimag.HIGH_MAX_CONTAMINATION == 5.0

    evidence = mimag.RnaEvidence(rrna_5s=True, rrna_16s=True, rrna_23s=True, trna_types=20)
    on_the_bound = mimag.assess("bin.1", 90.0, 5.0, evidence)
    inside = mimag.assess("bin.2", 90.1, 4.9, evidence)

    assert refinement.passes(90.0, 5.0, 90.0, 5.0) is True, "this software's own bounds include it"
    assert on_the_bound.tag is not mimag.MimagTag.HIGH, "MIMAG excludes a genome on the bound"
    assert inside.tag is mimag.MimagTag.HIGH
