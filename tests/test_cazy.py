"""CAZyme calls from dbCAN: the agreement between its three methods, and the units it reports in.

Checked:

* dbCAN runs three methods; the number agreeing on each call is kept;
* dbCAN-sub reports subfamilies where the others report families, and a subfamily counts as
  agreement with its family;
* a CBM binds a carbohydrate without necessarily acting on one, so it is not counted as catalytic.

The fixtures are real dbCAN 5.2.9 output - see tests/fixtures/cazy/SOURCE.md.
"""

from __future__ import annotations

import os

import pytest

from metawrap2 import cazy
from metawrap2.utils import TableValueError

FIXTURES = os.path.join(os.path.dirname(__file__), "fixtures", "cazy")
OVERVIEW = os.path.join(FIXTURES, "overview.tsv")
MULTIDOMAIN = os.path.join(FIXTURES, "overview_multidomain.tsv")


# ── parsing real output ──────────────────────────────────────────────────────────────────────


def test_a_real_bins_calls_are_parsed():
    calls = cazy.parse_overview(OVERVIEW, "bin_006")
    assert len(calls) == 65
    assert all(call.genome == "bin_006" for call in calls)
    # 29 of 65 calls are supported by two or more methods.
    assert sum(1 for call in calls if call.is_confident) == 29
    # A CBM-only protein is never catalytic.
    cbm_only = [call for call in calls if call.classes and set(call.classes) == {"CBM"}]
    assert cbm_only, "the fixture has CBM-only proteins"
    assert all(not call.is_catalytic for call in cbm_only)
    # This bin: 24 glycoside hydrolases in 13 base families, 6 of them confident. The 18 distinct
    # names include five GH13 subfamilies beside GH13 itself; the count is at base-family level.
    by_class = {s.cazy_class: s for s in cazy.summarise_classes(calls, "bin_006")}
    assert (by_class["GH"].genes, by_class["GH"].families) == (24, 13)
    assert by_class["GH"].confident_genes == 6


def test_coordinates_are_stripped_but_the_family_is_kept():
    """A subfamily call counts as agreement with its family, and coordinates never block a match."""
    calls = {call.gene: call for call in cazy.parse_overview(OVERVIEW, "bin_006")}
    call = calls["k141_11967_length_9582_cov_7.0000_3"]
    # dbCAN wrote GT119(45-389) and GT119_e82(39-389); coordinates differ per method, so they are
    # stripped before comparing.
    assert "GT119" in call.families
    assert call.families_agreed == ("GT119",)
    assert all("(" not in family for family in call.families)
    # A dbCAN-sub suffix such as `_e82` still agrees with the family.
    assert cazy._agreed(("GH13",), ("GH13",), ("GH13_e82",)) == ("GH13",)


def test_a_gene_with_no_ec_on_either_domain_has_no_ec():
    """A multi-domain gene with no EC on any domain (dbCAN writes `-|-`) gets an empty `ec`.

    dbCAN joins per-domain fields with `|` and writes `-` for an unannotated domain; 2 of the 11
    rows in the fixture are like this. Whole `-` members are dropped, so the trailing dash of a
    partial EC number (`3.2.1.-`) is kept.
    """
    calls = {c.gene: c for c in cazy.parse_overview(MULTIDOMAIN, "bin_001")}
    assert calls["k141_10594_length_49463_cov_14.0000_27"].ec == ""
    assert calls["k141_10594_length_49463_cov_14.0000_17"].ec == "3.2.1.-:2"
    assert sum(1 for c in calls.values() if c.ec) == 4


def test_a_missing_tool_count_column_is_refused(tmp_path):
    """The tool count decides whether a call is confident, so its column is required.

    Absent, every call in a genome would read as 0 tools and none as confident.
    """
    overview = tmp_path / "overview.tsv"
    header = "\t".join([cazy.OVERVIEW_COLUMNS["gene"], cazy.OVERVIEW_COLUMNS["hmm"]])
    overview.write_text(header + "\ngene_1\tGH5\n")
    with pytest.raises(KeyError):
        cazy.parse_overview(str(overview), "genome")


def test_a_tool_count_that_is_not_a_number_is_refused(tmp_path):
    columns = list(cazy.OVERVIEW_COLUMNS.values())
    row = {
        cazy.OVERVIEW_COLUMNS["gene"]: "gene_1",
        cazy.OVERVIEW_COLUMNS["hmm"]: "GH5",
        cazy.OVERVIEW_COLUMNS["tools"]: "three",
    }
    overview = tmp_path / "overview.tsv"
    overview.write_text(
        "\t".join(columns)
        + "\n"
        + "\t".join(row.get(column, cazy.EMPTY) for column in columns)
        + "\n"
    )
    with pytest.raises(TableValueError):
        cazy.parse_overview(str(overview), "genome")


def test_distinct_families_are_counted_at_base_family_level(tmp_path):
    """One family counts once whether or not dbCAN-sub's subfamily suffix survived the consensus.

    A gene with ``GH13`` agreed by two methods contributed ``GH13`` and a gene with only
    dbCAN-sub's ``GH13_e82`` contributed ``GH13_e82``, so the class reported two families where
    there is one, and the count moved with how many methods --cazy-methods ran.
    """
    agreed = cazy.CazymeCall(
        genome="g",
        gene="gene_a",
        families=("GH13",),
        families_agreed=("GH13",),
        recommended="GH13",
        diamond=("GH13",),
        hmm=("GH13",),
        subfamily=(),
        tools=2,
        ec="",
        substrate="",
    )
    subfamily_only = cazy.CazymeCall(
        genome="g",
        gene="gene_b",
        families=("GH13_e82",),
        families_agreed=(),
        recommended="",
        diamond=(),
        hmm=(),
        subfamily=("GH13_e82",),
        tools=1,
        ec="",
        substrate="",
    )

    (summary,) = cazy.summarise_classes([agreed, subfamily_only], "g")
    assert summary.cazy_class == "GH"
    assert summary.genes == 2
    assert summary.families == 1


def test_an_overview_missing_a_method_column_is_refused(tmp_path):
    """A renamed method column is an error; it used to give empty families on every row."""
    overview = tmp_path / "overview.tsv"
    header = [column.replace("dbCAN_sub", "dbCAN-sub") for column in cazy.OVERVIEW_COLUMNS.values()]
    overview.write_text("\t".join(header) + "\n")
    with pytest.raises(KeyError) as caught:
        cazy.parse_overview(str(overview), "genome")
    assert "dbCAN_sub" in str(caught.value)


def test_a_completely_empty_overview_is_not_read_as_a_genome_without_cazymes(tmp_path):
    """A zero-byte overview.tsv is an error. dbCAN writes a header even with no calls."""
    overview = tmp_path / "overview.tsv"
    overview.write_text("")
    with pytest.raises(KeyError):
        cazy.parse_overview(str(overview), "genome")


def test_two_methods_naming_different_families_are_not_confident(tmp_path):
    """`confident` and `methods_agreeing` count agreement on a family, not methods with any call.

    dbCAN's `#ofTools` is 2 for a gene where DIAMOND says GH5 and the HMMs say GT2. 2.1.11 read
    that as two agreeing methods and marked the gene confident with no agreed family.
    """
    columns = list(cazy.OVERVIEW_COLUMNS.values())
    rows = [
        {"gene": "split", "diamond": "GH5", "hmm": "GT2(1-200)", "tools": "2"},
        {"gene": "agreed", "diamond": "GH5", "hmm": "GH5(1-200)", "sub": "GH5_e3", "tools": "3"},
    ]
    overview = tmp_path / "overview.tsv"
    lines = ["\t".join(columns)]
    for row in rows:
        lines.append("\t".join(row.get(key, cazy.EMPTY) for key in cazy.OVERVIEW_COLUMNS))
    overview.write_text("\n".join(lines) + "\n")
    calls = {call.gene: call for call in cazy.parse_overview(str(overview), "g")}

    split = cazy.cazyme_row(calls["split"])
    assert (split["methods_agreeing"], split["dbcan_tools"], split["confident"]) == ("1", "2", "no")
    assert split["cazy_families_agreed"] == ""
    agreed = cazy.cazyme_row(calls["agreed"])
    assert (agreed["methods_agreeing"], agreed["dbcan_tools"], agreed["confident"]) == (
        "3",
        "3",
        "yes",
    )
    summary = {s.cazy_class: s for s in cazy.summarise_classes(list(calls.values()), "g")}
    assert summary["GH"].confident_genes == 1
    assert summary["GT"].confident_genes == 0


def test_methods_agreeing_matches_tools_on_the_real_fixtures():
    """On real dbCAN output with no disagreeing row, the new count gives the 2.1.11 numbers."""
    for path in (OVERVIEW, MULTIDOMAIN):
        for call in cazy.parse_overview(path, "g"):
            assert call.is_confident == (call.tools >= cazy.MIN_TOOLS)
