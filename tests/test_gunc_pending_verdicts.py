"""An unscored bin says so, and the stats table is never half-written.

Every clean-MAG count MetaWrap2 reports is a per-bin join of a CheckM estimate with a GUNC
verdict. A reader that tests the verdict column for ``no`` counts a blank cell as a pass, so a
table whose GUNC column exists but is not filled in yet reports every unscored bin as clean. One
campaign read 491 of 491 bins clean that way while GUNC was still running, where the finished run
had 18 failures.
"""

import os

import pytest

from metawrap2.gunc import Verdict, annotate_stats
from metawrap2.utils import FLAG_PENDING, flag_text, parse_flag, write_rows_atomic

HEADER = ["bin", "completeness", "contamination"]


def _stats(tmp_path, names):
    path = tmp_path / "metawrap_70_10_bins.stats.tsv"
    rows = [HEADER] + [[name, "95.0", "1.0"] for name in names]
    path.write_text("\n".join("\t".join(row) for row in rows) + "\n")
    return str(path)


def _table(path):
    with open(path) as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle if line.strip()]
    return rows[0], {row[0]: dict(zip(rows[0], row)) for row in rows[1:]}


def test_a_bin_without_a_verdict_is_pending_not_blank(tmp_path):
    path = _stats(tmp_path, ["bin.1", "bin.2"])
    annotated = annotate_stats(path, {"bin.1": Verdict(css=0.01, passed=True, level="species")})
    assert annotated == 1
    header, rows = _table(path)
    assert "gunc_pass" in header
    assert rows["bin.1"]["gunc_pass"] == "yes"
    assert rows["bin.2"]["gunc_pass"] == FLAG_PENDING
    assert rows["bin.2"]["gunc_css"] == ""


def test_pending_reads_back_as_nothing_stated_and_never_as_a_pass(tmp_path):
    path = _stats(tmp_path, ["bin.1"])
    annotate_stats(path, {})
    _header, rows = _table(path)
    cell = rows["bin.1"]["gunc_pass"]
    assert cell == FLAG_PENDING
    assert parse_flag(cell, path=path, column="gunc_pass", row="bin.1") is None


def test_a_failure_is_still_written_as_no(tmp_path):
    path = _stats(tmp_path, ["bin.1"])
    annotate_stats(path, {"bin.1": Verdict(css=0.9, passed=False, level="genus")})
    _header, rows = _table(path)
    assert rows["bin.1"]["gunc_pass"] == "no"


def test_a_second_pass_overwrites_pending_with_the_verdict(tmp_path):
    path = _stats(tmp_path, ["bin.1", "bin.2"])
    annotate_stats(path, {"bin.1": Verdict(css=0.01, passed=True, level="species")})
    annotate_stats(
        path,
        {
            "bin.1": Verdict(css=0.01, passed=True, level="species"),
            "bin.2": Verdict(css=0.02, passed=True, level="species"),
        },
    )
    header, rows = _table(path)
    assert header.count("gunc_pass") == 1
    assert [rows[b]["gunc_pass"] for b in ("bin.1", "bin.2")] == ["yes", "yes"]


def test_a_table_with_only_one_of_the_two_columns_is_annotated_rather_than_crashing(tmp_path):
    """The columns are placed one at a time. Testing only for gunc_css and then indexing
    gunc_pass raised KeyError on a table carrying one of them."""
    path = tmp_path / "metawrap_70_10_bins.stats.tsv"
    rows = [HEADER + ["gunc_css"], ["bin.1", "95.0", "1.0", "0.9"]]
    write_rows_atomic(str(path), rows)
    assert (
        annotate_stats(str(path), {"bin.1": Verdict(css=0.01, passed=True, level="species")}) == 1
    )
    header, table = _table(str(path))
    assert header.count("gunc_css") == 1 and header.count("gunc_pass") == 1
    assert table["bin.1"]["gunc_css"] == "0.0100" and table["bin.1"]["gunc_pass"] == "yes"


def test_flag_text_only_says_pending_when_asked():
    assert flag_text(None) == ""
    assert flag_text(None, pending=True) == FLAG_PENDING
    assert flag_text(True, pending=True) == "yes"
    assert flag_text(False, pending=True) == "no"


def test_the_table_is_replaced_rather_than_truncated_in_place(tmp_path):
    path = tmp_path / "t.tsv"
    write_rows_atomic(str(path), [["a", "b"], ["1", "2"]])
    before = os.stat(path).st_ino
    write_rows_atomic(str(path), [["a", "b"], ["3", "4"]])
    assert path.read_text() == "a\tb\n3\t4\n"
    assert os.stat(path).st_ino != before  # a new file moved over the old one, never a truncation


def test_a_failed_write_leaves_the_old_table_and_no_litter(tmp_path):
    path = tmp_path / "t.tsv"
    write_rows_atomic(str(path), [["a", "b"], ["1", "2"]])

    def rows():
        yield ["a", "b"]
        raise RuntimeError("scorer died mid-table")

    with pytest.raises(RuntimeError):
        write_rows_atomic(str(path), rows())
    assert path.read_text() == "a\tb\n1\t2\n"
    assert [p for p in os.listdir(tmp_path) if p.startswith(".tmp-")] == []


def _report(tmp_path, rows, with_pass=True):
    path = tmp_path / "GUNC.progenomes_2.1.maxCSS_level.tsv"
    header = ["genome", "taxonomic_level", "clade_separation_score"] + (
        ["pass.GUNC"] if with_pass else []
    )
    path.write_text("\n".join("\t".join(row) for row in [header] + rows) + "\n")
    return str(path)


def test_a_bin_gunc_could_not_assess_is_neither_a_pass_nor_a_fail(tmp_path):
    """``pass.GUNC=nan`` is GUNC saying it could not assess the bin.

    It is None whatever the score: falling back to the CSS cut-off made a low-scoring unassessed
    bin a pass and a nan-scoring one a chimera.
    """
    from metawrap2.gunc import chimeric, parse_report, unassessed

    verdicts = parse_report(
        _report(
            tmp_path,
            [
                ["bin.1", "species", "0.02", "True"],
                ["bin.2", "species", "0.91", "False"],
                ["bin.3", "kingdom", "0.01", "nan"],
                ["bin.4", "kingdom", "nan", "nan"],
            ],
        )
    )
    assert {name: v.passed for name, v in verdicts.items()} == {
        "bin.1": True,
        "bin.2": False,
        "bin.3": None,
        "bin.4": None,
    }
    assert verdicts["bin.4"].css is None
    assert chimeric(verdicts) == ["bin.2"]
    assert unassessed(verdicts) == ["bin.3", "bin.4"]

    stats = _stats(tmp_path, ["bin.1", "bin.2", "bin.3", "bin.4"])
    annotate_stats(stats, verdicts)
    _header, rows = _table(stats)
    assert [rows[name]["gunc_pass"] for name in ("bin.1", "bin.2", "bin.3", "bin.4")] == [
        "yes",
        "no",
        "",
        "",
    ]
    assert rows["bin.4"]["gunc_css"] == ""
    assert rows["bin.3"]["gunc_css"] == "0.0100"


def test_without_a_verdict_column_the_score_decides_and_nan_is_unassessed(tmp_path):
    from metawrap2.gunc import parse_report

    verdicts = parse_report(
        _report(
            tmp_path,
            [["bin.1", "species", "0.02"], ["bin.2", "species", "0.91"], ["bin.3", "k", "nan"]],
            with_pass=False,
        )
    )
    assert [verdicts[name].passed for name in ("bin.1", "bin.2", "bin.3")] == [True, False, None]
