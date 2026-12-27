"""Tests for the per-genome table that joins quality, taxonomy and coverage.

The two failures checked most: a genome lost because two files spell its name differently, and an
unmeasured cell written as a zero.
"""

from __future__ import annotations

import os
import shutil
from collections import Counter
from pathlib import Path

import pytest

from metawrap2 import magtable as M
from metawrap2.utils import TableValueError

FIXTURES = os.path.join(os.path.dirname(__file__), "fixtures", "report")
#: Every module output directory in the fixture run. See fixtures/report/SOURCE.md.
ALL_PARTS = ("REFINEMENT", "CLASSIFY", "QUANT")


def _run(tmp_path, *parts: str) -> list:
    """A run directory holding only *parts* of the fixture run, so inputs can be taken away."""
    root = tmp_path / "run"
    root.mkdir(exist_ok=True)
    for part in parts:
        shutil.copytree(os.path.join(FIXTURES, part), root / part, dirs_exist_ok=True)
    return [str(root)]


def _table(tmp_path, *parts: str) -> M.Table:
    return M.build(M.discover(_run(tmp_path, *(parts or ALL_PARTS))))


def _by_genome(table: M.Table) -> dict:
    return {row[0]: dict(zip(table.columns, row)) for row in table.rows}


#: What `checkm.write_stats` writes above the rows.
STATS_HEADER = "bin\tcompleteness\tcontamination\tGC\tlineage\tN50\tsize\n"


def _study(tmp_path, bins_per_sample: dict, gunc: dict | None = None) -> list:
    """A per-sample study, laid out as ``metawrap2 run`` writes one.

    One ``BIN_REFINEMENT/<sample>/`` per sample, each with its own consolidated bin set and
    ``work_files/gunc/`` report. Every sample numbers its bins from ``bin_001``.
    """
    root = tmp_path / "study" / "BIN_REFINEMENT"
    for sample, count in bins_per_sample.items():
        directory = root / sample
        directory.mkdir(parents=True)
        with open(directory / "metawrap_70_10_bins.stats.tsv", "w") as fh:
            fh.write(STATS_HEADER)
            fh.writelines(
                "bin_%03d\t95.0\t1.0\t0.41\tClostridiales\t40000\t2500000\n" % number
                for number in range(1, count + 1)
            )
        verdicts = (gunc or {}).get(sample)
        if verdicts is not None:
            report = directory / "work_files" / "gunc"
            report.mkdir(parents=True)
            with open(report / "GUNC.progenomes_2.1.maxCSS_level.tsv", "w") as fh:
                fh.write("genome\ttaxonomic_level\tclade_separation_score\tpass.GUNC\n")
                fh.writelines(
                    "%s\tspecies\t%.2f\t%s\n" % (name, css, "True" if css <= 0.45 else "False")
                    for name, css in verdicts.items()
                )
    return [str(tmp_path / "study")]


# ── the join ─────────────────────────────────────────────────────────────────────────────────


def test_a_genome_is_joined_across_three_spellings_of_its_name(tmp_path):
    """``bin_001`` in the stats table, ``bin_001.fasta`` in taxonomy, ``bin_001.fa`` in GUNC.

    One genome named three ways must join into one row.
    """
    row = _by_genome(_table(tmp_path))["bin_001"]
    assert row["completeness"] == "98.65"  # from the stats table
    assert row["taxonomy"].startswith("Bacillota;")  # from bin_taxonomy.tsv
    assert row["gunc_pass"] == "yes"  # from GUNC's own report
    assert row["abundance.sampleA"] == "143.178035"  # from the abundance matrix


def test_a_bin_named_with_a_dot_is_not_collapsed_to_bin(tmp_path):
    """``bin.2`` is a whole genome's name; ``os.path.splitext`` would make it ``bin``.

    MetaWrap1-era bin sets are named this way; splitext would merge the whole set into one row.
    """
    rows = _by_genome(_table(tmp_path))
    assert "bin.2" in rows
    assert "bin" not in rows
    assert rows["bin.2"]["taxonomy"].startswith("Bacteroidota;")


def test_a_genome_only_in_the_abundance_matrix_still_gets_a_row(tmp_path):
    """A genome present in any input gets a row.

    ``bin_004`` was quantified but never scored or classified, as happens when quantification
    covered the pre-refinement set.
    """
    row = _by_genome(_table(tmp_path))["bin_004"]
    assert row["abundance.sampleB"] == "4.200000"
    assert row["completeness"] == M.BLANK


def test_the_consolidated_bin_set_is_preferred_over_a_binners_raw_table(tmp_path):
    """The consolidated stats table is chosen from the four in a bin_refinement directory.

    Alphabetical order would pick CONCOCT's. The decoy in the fixture names genomes no other
    input mentions.
    """
    inputs = M.discover(_run(tmp_path, "REFINEMENT"))
    (bin_set,) = inputs.bin_sets
    assert os.path.basename(bin_set.stats or "") == "metawrap_70_10_bins.stats.tsv"
    assert "concoct_42" not in _by_genome(M.build(inputs))


def test_the_unbinned_catch_all_is_not_a_genome(tmp_path):
    """concoct_bins/unbinned.fasta (leftover contigs, not a MAG) gets no row."""
    stats = os.path.join(FIXTURES, "REFINEMENT", "concoct_bins.stats.tsv")
    assert "unbinned" not in M.read_stats(stats)
    assert "concoct_42" in M.read_stats(stats)


# ── blank is not zero ────────────────────────────────────────────────────────────────────────


def test_a_measured_zero_survives_as_a_zero(tmp_path):
    """A measured contamination of 0 is written as 0."""
    row = _by_genome(_table(tmp_path))["bin.2"]
    assert row["contamination"] == "0.0"
    assert row["abundance.sampleA"] == "0.0"


def test_an_unscored_genome_has_blank_scores_and_no_tier(tmp_path):
    """A row CheckM wrote but could not score gets blank score cells, not zeros."""
    row = _by_genome(_table(tmp_path))["bin_003"]
    assert row["completeness"] == M.BLANK
    assert row["contamination"] == M.BLANK
    assert row["quality_tier"] == M.BLANK
    assert row["mimag_tag"] == M.BLANK


def test_an_uncounted_contig_count_is_blank_rather_than_zero(tmp_path):
    """A genome absent from the membership table has a blank contig count, not zero."""
    rows = _by_genome(_table(tmp_path))
    assert rows["bin_001"]["contigs"] == "2"
    assert rows["bin_003"]["contigs"] == M.BLANK


def test_a_bin_gunc_did_not_score_is_blank_rather_than_failed(tmp_path):
    """A bin GUNC did not score gets a blank gunc_pass, neither yes nor no."""
    rows = _by_genome(_table(tmp_path))
    assert rows["bin.2"]["gunc_pass"] == "no"  # GUNC did score this one, and it failed
    assert rows["bin_003"]["gunc_pass"] == M.BLANK
    assert rows["bin_003"]["gunc_css"] == M.BLANK


def test_a_classified_but_unplaced_genome_is_blank_not_missing(tmp_path):
    """classify_bins writes a row with no lineage for a bin it could not place.

    This differs from a bin never classified; the two are told apart by which inputs the table
    reports as absent.
    """
    table = _table(tmp_path)
    assert _by_genome(table)["bin_003"]["taxonomy"] == M.BLANK
    assert "taxonomy" not in table.absent  # the file was there; the cell was empty


# ── the gunc_pass vocabulary ─────────────────────────────────────────────────────────────────


def _scored_table(path, cells: dict) -> str:
    """A ``.stats.tsv`` with the two GUNC columns appended, writing *cells* as gunc_pass verdicts.

    Written the way another tool or a user's script would write it, which is why the cells are not
    always ``yes``/``no``.
    """
    with open(path, "w") as fh:
        fh.write(STATS_HEADER.rstrip("\n") + "\tgunc_css\tgunc_pass\n")
        fh.writelines(
            "%s\t95.0\t1.0\t0.40\tClostridiales\t40000\t2500000\t0.1000\t%s\n" % (name, cell)
            for name, cell in cells.items()
        )
    return str(path)


@pytest.mark.parametrize(
    "cell", ["yes", "Yes", "YES", "y", "true", "True", "TRUE", "t", "pass", "PASS", "passed", "1"]
)
def test_every_accepted_spelling_of_a_pass_reads_as_yes(tmp_path, cell):
    path = _scored_table(tmp_path / "bins.stats.tsv", {"bin_001": cell})
    assert M.read_stats(path)["bin_001"]["gunc_pass"] == "yes"


@pytest.mark.parametrize(
    "cell", ["no", "No", "NO", "n", "false", "False", "FALSE", "f", "fail", "FAIL", "failed", "0"]
)
def test_every_accepted_spelling_of_a_failure_reads_as_no(tmp_path, cell):
    path = _scored_table(tmp_path / "bins.stats.tsv", {"bin_001": cell})
    assert M.read_stats(path)["bin_001"]["gunc_pass"] == "no"


def test_one_table_may_mix_spellings(tmp_path):
    """Rows merged from two sources can disagree on spelling and still count."""
    path = _scored_table(
        tmp_path / "bins.stats.tsv",
        {"bin_001": "True", "bin_002": "no", "bin_003": "1", "bin_004": "FAIL"},
    )
    rows = M.read_stats(path)
    assert [rows[name]["gunc_pass"] for name in sorted(rows)] == ["yes", "no", "yes", "no"]


def test_a_cell_that_states_nothing_is_not_assessed_rather_than_failed(tmp_path):
    """An empty cell, and the missing-value words, are neither a pass nor a fail."""
    path = _scored_table(
        tmp_path / "bins.stats.tsv", {"bin_001": "", "bin_002": "nan", "bin_003": "NA"}
    )
    rows = M.read_stats(path)
    assert [rows[name]["gunc_pass"] for name in sorted(rows)] == [M.BLANK] * 3


def test_an_unreadable_cell_is_refused_and_names_the_file_column_bin_and_token(tmp_path):
    """A token outside the vocabulary stops the read; guessing it would move the counts."""
    path = _scored_table(tmp_path / "bins.stats.tsv", {"bin_001": "yes", "bin_002": "chimeric"})
    with pytest.raises(TableValueError) as refused:
        M.read_stats(path)
    message = str(refused.value)
    assert "gunc_pass" in message
    assert "chimeric" in message
    assert "bin_002" in message
    assert path in message


def test_a_foreign_spelling_does_not_reach_the_mag_table(tmp_path):
    """mag_table.tsv holds yes/no even when the stats table it read said True/False."""
    directory = tmp_path / "study" / "BIN_REFINEMENT"
    directory.mkdir(parents=True)
    _scored_table(
        directory / "metawrap_70_10_bins.stats.tsv", {"bin_001": "True", "bin_002": "False"}
    )
    rows = _by_genome(M.build(M.discover([str(tmp_path / "study")])))
    assert rows["bin_001"]["gunc_pass"] == "yes"
    assert rows["bin_002"]["gunc_pass"] == "no"


# ── every input is optional ──────────────────────────────────────────────────────────────────


def test_a_run_that_skipped_classification_and_quantification_still_gets_a_table(tmp_path):
    """Every input is optional: a missing one leaves its columns blank and is named in ``absent``.

    This separates "not classified" from "classified as nothing".
    """
    table = _table(tmp_path, "REFINEMENT")
    assert [row[0] for row in table.rows] == ["bin_001", "bin.2", "bin_003"]
    assert table.abundance_samples == []
    assert sorted(table.absent) == ["abundance", "taxonomy"]
    assert all(row[table.columns.index("taxonomy")] == M.BLANK for row in table.rows)


def test_a_run_with_only_an_abundance_matrix_is_still_a_table(tmp_path):
    """With only quantification, there is still one row per quantified genome."""
    table = _table(tmp_path, "QUANT")
    assert [row[0] for row in table.rows] == ["bin.2", "bin_001", "bin_004"]
    assert sorted(table.absent) == ["contigs", "gunc", "stats", "taxonomy"]


def test_no_inputs_at_all_is_an_empty_table_rather_than_an_error(tmp_path):
    """Building from a run with none of the inputs is not an error."""
    table = M.build(M.discover([str(tmp_path)]))
    assert table.rows == []
    assert sorted(table.absent) == sorted(M.INPUT_KINDS)


def test_an_older_runs_suffixes_are_still_found(tmp_path):
    """The older ``.stats`` and ``.tab`` suffixes are still read.

    This repo's reference run uses them.
    """
    root = tmp_path / "old"
    (root / "REFINE").mkdir(parents=True)
    (root / "REFINE" / "metawrap_50_10_bins.stats").write_text(
        "bin\tcompleteness\tcontamination\tGC\tlineage\tN50\tsize\n"
        "bin.1\t91.0\t2.0\t0.40\tClostridiales\t50000\t2000000\n"
    )
    (root / "CLASSIFY").mkdir()
    (root / "CLASSIFY" / "bin_taxonomy.tab").write_text("bin.1.fa\tBacillota\n")
    table = M.build(M.discover([str(root)]))
    assert _by_genome(table)["bin.1"]["taxonomy"] == "Bacillota"


# ── the tier column and the file that is written ─────────────────────────────────────────────


def test_each_genome_gets_one_tier_rather_than_every_tier_it_clears(tmp_path):
    """Each genome gets one tier, unlike the benchmark's non-exclusive counts.

    Otherwise one genome would appear in several bars of the chart.
    """
    assert M.quality_tier(98.65, 1.21) == "near_complete"
    assert M.quality_tier(75.4, 0.0) == "high_quality"
    assert M.quality_tier(20.0, 1.0) == M.BELOW_TIERS
    assert M.quality_tier(99.0, None) == M.BLANK


def test_the_tier_chart_counts_every_genome_including_the_unmeasured_ones(tmp_path):
    """Unscored genomes are counted under NOT_MEASURED, not dropped."""
    table = _table(tmp_path)
    counts = M.tier_counts(table)
    assert sum(count for _label, count in counts) == len(table.rows)
    assert dict(counts)[M.NOT_MEASURED] == 2  # bin_003 was not scored, bin_004 not even seen


def test_the_written_tsv_is_the_table_with_its_header(tmp_path):
    """The written TSV has one header, one row per genome, and keeps blank cells."""
    table = _table(tmp_path)
    path = M.write(table, str(tmp_path / "out" / M.TABLE_NAME))
    lines = Path(path).read_text().splitlines()
    assert lines[0].split("\t") == table.columns
    assert len(lines) == len(table.rows) + 1
    # Blank cells must survive writing; a writer that skipped empty trailing cells would shorten
    # the row.
    assert lines[3].split("\t") == table.rows[2]
    assert lines[3].endswith("\t\t")


# ── a study is more than one bin set ─────────────────────────────────────────────────────────


def test_every_samples_bin_set_is_in_the_table_not_just_the_first(tmp_path):
    """Every sample's bin set in a per-sample study is read, not only the first.

    `find_stats` once returned one path, and a 62-genome study was reported as 24.
    """
    table = M.build(M.discover(_study(tmp_path, {"sample_6": 24, "sample_7": 15, "sample_13": 23})))
    assert table.bin_sets == 3
    assert len(table.rows) == 62
    counts = Counter(row[0] for row in table.rows)
    assert counts == {"sample_6": 24, "sample_13": 23, "sample_7": 15}


def test_more_than_one_bin_set_carries_a_sample_column_in_front_of_the_genome(tmp_path):
    """The sample column, from the directory holding the stats table, comes before the genome."""
    table = M.build(M.discover(_study(tmp_path, {"sample_6": 2, "sample_7": 2})))
    assert table.columns[:2] == [M.SAMPLE_COLUMN, "genome"]
    assert sorted({row[0] for row in table.rows}) == ["sample_6", "sample_7"]


def test_a_single_bin_set_gets_no_sample_column(tmp_path):
    """A single-bin-set run has no sample column."""
    table = M.build(M.discover(_study(tmp_path, {"sample_6": 3})))
    assert table.bin_sets == 1
    assert M.SAMPLE_COLUMN not in table.columns
    assert table.columns[0] == "genome"


def test_two_samples_each_with_a_bin_001_are_two_rows_not_one(tmp_path):
    """Rows are keyed on sample and name, since every sample numbers its bins from bin_001."""
    table = M.build(M.discover(_study(tmp_path, {"sample_6": 1, "sample_7": 1})))
    assert [(row[0], row[1]) for row in table.rows] == [
        ("sample_6", "bin_001"),
        ("sample_7", "bin_001"),
    ]


def test_each_bin_set_is_paired_with_its_own_gunc_report(tmp_path):
    """Each sample's genomes are joined to that sample's GUNC report.

    A single report joined onto every sample gave 23 wrong chimerism calls and an extra genome on
    the reference study. Here sample_6's bin_001 passes and sample_7's fails, so a crossed join
    gives the wrong value.
    """
    study = _study(
        tmp_path,
        {"sample_6": 1, "sample_7": 1},
        gunc={"sample_6": {"bin_001": 0.02}, "sample_7": {"bin_001": 0.91}},
    )
    table = M.build(M.discover(study))
    rows = {(row[0], row[1]): dict(zip(table.columns, row)) for row in table.rows}
    assert rows[("sample_6", "bin_001")]["gunc_pass"] == "yes"
    assert rows[("sample_7", "bin_001")]["gunc_pass"] == "no"


def test_a_sample_whose_gunc_did_not_run_is_blank_rather_than_the_neighbours_verdict(tmp_path):
    """A sample without a GUNC report gets blank GUNC cells, not another sample's values."""
    study = _study(tmp_path, {"sample_6": 1, "sample_7": 1}, gunc={"sample_6": {"bin_001": 0.02}})
    table = M.build(M.discover(study))
    at = table.columns.index("gunc_pass")
    by_sample = {row[0]: row[at] for row in table.rows}
    assert by_sample["sample_6"] == "yes"
    assert by_sample["sample_7"] == M.BLANK


def test_the_intermediate_tables_in_work_files_are_not_bin_sets(tmp_path):
    """Only the consolidated set is read, not the intermediate sets bin_refinement leaves.

    bin_refinement leaves seven per sample (binsA, binsAB, binsO.to_score, ...); reading them
    would count every genome several times.
    """
    study = _study(tmp_path, {"sample_6": 2})
    work = tmp_path / "study" / "BIN_REFINEMENT" / "sample_6" / "work_files"
    work.mkdir(exist_ok=True)
    for stem in ("binsA", "binsAB", "binsO.to_score"):
        with open(work / ("%s.stats.tsv" % stem), "w") as fh:
            fh.write(STATS_HEADER + "bin_001\t50.0\t9.0\t0.40\troot\t1000\t900000\n")
    table = M.build(M.discover(study))
    assert table.bin_sets == 1
    assert len(table.rows) == 2


def test_a_study_wide_table_matching_no_bin_is_recorded_rather_than_guessed(tmp_path):
    """A cohort's taxonomy is keyed on dereplicated names, which match no sample's bin_001.

    The cells stay blank and the bin set is named in `unjoined`, so it can be told apart from an
    input that was never written.
    """
    study = _study(tmp_path, {"sample_6": 2, "sample_7": 2})
    classify = tmp_path / "study" / "CLASSIFY"
    classify.mkdir()
    (classify / "bin_taxonomy.tsv").write_text("derep_cluster_1.fasta\tBacillota;Clostridia\n")
    table = M.build(M.discover(study))
    assert ("taxonomy", "sample_6") in table.unjoined
    assert ("taxonomy", "sample_7") in table.unjoined
    assert "taxonomy" not in table.absent  # the file is there; it is the join that is not
    at = table.columns.index("taxonomy")
    assert all(row[at] == M.BLANK for row in table.rows if row[0])


def test_a_genome_named_only_by_a_study_wide_table_has_a_blank_sample(tmp_path):
    """A genome from an unknown bin set still gets a row, with the sample left blank."""
    study = _study(tmp_path, {"sample_6": 1, "sample_7": 1})
    classify = tmp_path / "study" / "CLASSIFY"
    classify.mkdir()
    (classify / "bin_taxonomy.tsv").write_text("derep_1.fasta\tBacillota\n")
    table = M.build(M.discover(study))
    extra = [row for row in table.rows if row[1] == "derep_1"]
    assert len(extra) == 1
    assert extra[0][0] == M.BLANK


def test_a_blank_header_cell_does_not_shift_the_sample_columns(tmp_path):
    """Each sample is read from the column it was found at, not from its place in the name list.

    A blank header cell was dropped from the sample list and then the body was indexed by that
    list's positions, so every later sample took the value of the column to its left. The consumer
    is the report, so the symptom was a wrong abundance number in the PDF with nothing saying so.
    """
    table = tmp_path / "bin_abundance_table.tsv"
    table.write_text(
        "Genomic bins\tsampleA\t\tsampleB\n" "bin.1\t1.0\t99.0\t2.0\n" "bin.2\t3.0\t99.0\t4.0\n"
    )
    samples, values = M.read_abundance(str(table))
    assert samples == ["sampleA", "sampleB"]
    assert values["bin.1"] == {"sampleA": "1.0", "sampleB": "2.0"}
    assert values["bin.2"] == {"sampleA": "3.0", "sampleB": "4.0"}


def test_a_table_with_no_blank_header_cells_is_unchanged(tmp_path):
    table = tmp_path / "bin_abundance_table.tsv"
    table.write_text("Genomic bins\ts1\ts2\n" "bin.1\t1.0\t2.0\n")
    samples, values = M.read_abundance(str(table))
    assert samples == ["s1", "s2"]
    assert values["bin.1"] == {"s1": "1.0", "s2": "2.0"}


def test_a_row_that_stops_short_reads_blank_rather_than_raising(tmp_path):
    table = tmp_path / "bin_abundance_table.tsv"
    table.write_text("Genomic bins\ts1\ts2\n" "bin.1\t1.0\n")
    _samples, values = M.read_abundance(str(table))
    assert values["bin.1"] == {"s1": "1.0", "s2": M.BLANK}


# ── bin_taxonomy.tsv arrives in two alphabets ────────────────────────────────────────────────


def _taxonomy(tmp_path, text):
    path = Path(tmp_path) / "bin_taxonomy.tsv"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return str(path)


def test_a_gtdbtk_lineage_is_read_in_the_same_alphabet_as_a_taxator_one(tmp_path):
    """classify_bins has two classifiers and they write the same column two ways.

    GTDB-Tk writes seven prefixed ranks under a user_genome header, taxator-tk bare NCBI names
    against bin.1.fa style names. Both have to end up meaning the same thing.
    """
    gtdb = _taxonomy(
        tmp_path / "a",
        "user_genome\tclassification\n"
        "bin.1\td__Bacteria;p__Bacillota;c__Clostridia;o__Eubacteriales;"
        "f__Oscillospiraceae;g__Faecalibacterium;s__Faecalibacterium prausnitzii\n",
    )
    assert M.read_taxonomy(gtdb) == {
        "bin.1": (
            "Bacteria;Bacillota;Clostridia;Eubacteriales;Oscillospiraceae;"
            "Faecalibacterium;Faecalibacterium prausnitzii"
        )
    }
    taxator = _taxonomy(tmp_path / "b", "bin.1.fa\tBacteria;Bacillota;Clostridia;Eubacteriales\n")
    assert M.read_taxonomy(taxator) == {"bin.1": "Bacteria;Bacillota;Clostridia;Eubacteriales"}


def test_a_rank_gtdbtk_could_not_place_is_dropped_and_not_written_as_a_bare_prefix(tmp_path):
    """``g__`` with nothing after it is GTDB-Tk saying "not placed", not a genus."""
    path = _taxonomy(
        tmp_path,
        "bin.2\td__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;"
        "f__Tannerellaceae;g__;s__\n",
    )
    assert M.read_taxonomy(path) == {
        "bin.2": "Bacteria;Bacteroidota;Bacteroidia;Bacteroidales;Tannerellaceae"
    }


def test_a_gtdbtk_row_placed_at_no_rank_at_all_is_blank(tmp_path):
    path = _taxonomy(tmp_path, "bin.3\td__;p__;c__;o__;f__;g__;s__\n")
    assert M.read_taxonomy(path) == {"bin.3": M.BLANK}


def test_a_bin_with_no_lineage_stays_blank_in_either_alphabet(tmp_path):
    assert M.read_taxonomy(_taxonomy(tmp_path / "a", "bin.4\t\n")) == {"bin.4": M.BLANK}
    assert M.read_taxonomy(_taxonomy(tmp_path / "b", "bin.5\n")) == {"bin.5": M.BLANK}


def test_a_bare_name_lineage_is_left_exactly_as_the_classifier_wrote_it(tmp_path):
    """Only a prefixed lineage is rewritten, so an NCBI name holding __ is not mangled."""
    assert M.gtdb_lineage("Bacillota;Clostridia") is None
    path = _taxonomy(tmp_path, "bin.6\tCandidatus Saccharibacteria;TM7x\n")
    assert M.read_taxonomy(path) == {"bin.6": "Candidatus Saccharibacteria;TM7x"}


# ── study-wide tables over several bin sets ─────────────────────────────────────────────────


def _study_tables(tmp_path, names, *, bins_folder: str | None = None) -> None:
    """A study-wide taxonomy and abundance table keyed on bare *names*.

    With *bins_folder*, each table's ``run_config.json`` records it as the folder the module read,
    as `classify_bins` and `quant_bins` do.
    """
    study = tmp_path / "study"
    for directory, body in (
        ("CLASSIFY", "".join("%s\tBacillota;sample_6_%s\n" % (n, n) for n in names)),
        (
            "QUANT_BINS",
            "Genomic bins\ts1\n" + "".join("%s\t%d.0\n" % (n, i + 3) for i, n in enumerate(names)),
        ),
    ):
        folder = study / directory
        folder.mkdir()
        name = "bin_taxonomy.tsv" if directory == "CLASSIFY" else "bin_abundance_table.tsv"
        (folder / name).write_text(body)
        if bins_folder:
            (folder / "run_config.json").write_text('{"parameters": {"bins": "%s"}}' % bins_folder)


def test_a_bare_name_two_bin_sets_share_is_joined_to_neither(tmp_path):
    """Without dereplicate, quant_bins and classify_bins read one sample's bins.

    Every sample numbers from bin_001, so a bare-name join gave sample_7's bin_001 sample_6's
    lineage and abundance. Shared names stay blank and the bin sets are named in `unjoined`;
    a name one bin set alone uses still joins.
    """
    study = _study(tmp_path, {"sample_6": 2, "sample_7": 3})
    _study_tables(tmp_path, ["bin_001", "bin_002", "bin_003"])
    table = M.build(M.discover(study))
    rows = {(row[0], row[1]): dict(zip(table.columns, row)) for row in table.rows}
    for sample in ("sample_6", "sample_7"):
        for name in ("bin_001", "bin_002"):
            assert rows[(sample, name)]["taxonomy"] == M.BLANK
            assert rows[(sample, name)]["abundance.s1"] == M.BLANK
        assert ("taxonomy", sample) in table.unjoined
        assert ("abundance", sample) in table.unjoined
    assert rows[("sample_7", "bin_003")]["taxonomy"] == "Bacillota;sample_6_bin_003"
    assert ("taxonomy", "bin_001") in table.ambiguous
    assert len(table.rows) == 5


def test_a_table_whose_run_config_names_its_bin_set_joins_to_that_set_only(tmp_path):
    study = _study(tmp_path, {"sample_6": 2, "sample_7": 2})
    _study_tables(
        tmp_path,
        ["bin_001", "bin_002"],
        bins_folder="/elsewhere/study/BIN_REFINEMENT/sample_6/passing_70_10_bins",
    )
    table = M.build(M.discover(study))
    rows = {(row[0], row[1]): dict(zip(table.columns, row)) for row in table.rows}
    assert rows[("sample_6", "bin_001")]["taxonomy"] == "Bacillota;sample_6_bin_001"
    assert rows[("sample_6", "bin_002")]["abundance.s1"] == "4.0"
    assert rows[("sample_7", "bin_001")]["taxonomy"] == M.BLANK
    assert rows[("sample_7", "bin_001")]["abundance.s1"] == M.BLANK
    assert ("taxonomy", "sample_7") in table.unjoined
    assert ("taxonomy", "sample_6") not in table.unjoined
    assert table.ambiguous == ()


def test_a_key_qualified_by_the_bin_set_is_joined(tmp_path):
    study = _study(tmp_path, {"sample_6": 1, "sample_7": 1})
    classify = tmp_path / "study" / "CLASSIFY"
    classify.mkdir()
    (classify / "bin_taxonomy.tsv").write_text(
        "sample_6__bin_001\tBacillota\nsample_7__bin_001\tBacteroidota\n"
    )
    table = M.build(M.discover(study))
    at = table.columns.index("taxonomy")
    assert {row[0]: row[at] for row in table.rows} == {
        "sample_6": "Bacillota",
        "sample_7": "Bacteroidota",
    }
    assert table.unjoined == []


# ── reassembly ───────────────────────────────────────────────────────────────────────────────


def _reassembled(tmp_path, recorded: str | None) -> list:
    study = tmp_path / "study"
    refinement = study / "BIN_REFINEMENT"
    refinement.mkdir(parents=True)
    (refinement / "metawrap_70_10_bins.stats.tsv").write_text(
        STATS_HEADER + "bin_001\t80.0\t4.0\t0.41\troot\t40000\t2000000\n"
    )
    reassembly = study / "BIN_REASSEMBLY"
    reassembly.mkdir()
    (reassembly / "original_bins.stats.tsv").write_text(
        STATS_HEADER + "bin_001.orig\t80.0\t4.0\t0.41\troot\t40000\t2000000\n"
    )
    (reassembly / "reassembled_bins.stats.tsv").write_text(
        STATS_HEADER + "bin_001.strict\t96.0\t1.0\t0.41\troot\t90000\t2100000\n"
    )
    if recorded:
        (reassembly / "run_config.json").write_text('{"parameters": {"bins": "%s"}}' % recorded)
    classify = study / "CLASSIFY"
    classify.mkdir()
    (classify / "bin_taxonomy.tsv").write_text("bin_001.strict\tBacillota\n")
    return [str(study)]


@pytest.mark.parametrize(
    "recorded",
    [None, "/elsewhere/study/BIN_REFINEMENT/passing_70_10_bins"],
    ids=["layout", "record"],
)
def test_a_reassembled_set_replaces_the_refined_set_it_was_built_from(tmp_path, recorded):
    """The study delivers the reassembled bins, so the table reports their quality.

    Reporting the refined set showed bin_001 at 80/4 and bin_001.strict as a row with no quality.
    """
    study = _reassembled(tmp_path, recorded)
    stats = M.find_stats(study)
    assert [os.path.basename(path) for path in stats] == ["reassembled_bins.stats.tsv"]
    table = M.build(M.discover(study))
    rows = _by_genome(table)
    assert list(rows) == ["bin_001.strict"]
    assert rows["bin_001.strict"]["completeness"] == "96.0"
    assert rows["bin_001.strict"]["taxonomy"] == "Bacillota"
    assert dict(M.tier_counts(table))["near_complete"] == 1


# ── GUNC could not assess ────────────────────────────────────────────────────────────────────


def test_an_unassessed_gunc_bin_is_blank_in_the_table(tmp_path):
    """A GUNC row of nan is neither a pass nor a fail, from the report or from an old stats table."""
    root = tmp_path / "run"
    root.mkdir()
    (root / "metawrap_70_10_bins.stats.tsv").write_text(
        "bin\tcompleteness\tcontamination\tgunc_css\tgunc_pass\n"
        "bin_001\t95.0\t1.0\tnan\tno\n"
        "bin_002\t95.0\t1.0\t0.0100\tyes\n"
        "bin_003\t95.0\t1.0\t\t\n"
    )
    gunc = root / "work_files" / "gunc"
    gunc.mkdir(parents=True)
    (gunc / "GUNC.progenomes_2.1.maxCSS_level.tsv").write_text(
        "genome\ttaxonomic_level\tclade_separation_score\tpass.GUNC\n"
        "bin_003\tkingdom\tnan\tnan\n"
    )
    rows = _by_genome(M.build(M.discover([str(root)])))
    assert (rows["bin_001"]["gunc_pass"], rows["bin_001"]["gunc_css"]) == (M.BLANK, M.BLANK)
    assert rows["bin_002"]["gunc_pass"] == "yes"
    assert (rows["bin_003"]["gunc_pass"], rows["bin_003"]["gunc_css"]) == (M.BLANK, M.BLANK)


# ── the gated set ────────────────────────────────────────────────────────────────────────────


def test_the_drivers_gated_set_is_listed_instead_of_the_ungated_refined_set(tmp_path):
    """``metawrap2 run`` hands ``passing_70_10_bins`` on, so that is the set the table lists.

    The default consolidator applies no completeness gate, and listing ``metawrap_70_10_bins``
    counted a 55% bin that no later step used. The gated copy has no contig table of its own, so
    the refined set's is used for its bins.
    """
    root = tmp_path / "study" / "BIN_REFINEMENT"
    root.mkdir(parents=True)
    (root / "metawrap_70_10_bins.stats.tsv").write_text(
        STATS_HEADER
        + "bin_001\t95.0\t1.0\t0.41\troot\t40000\t2500000\n"
        + "bin_002\t55.0\t2.0\t0.41\troot\t40000\t2500000\n"
    )
    (root / "metawrap_70_10_bins.contigs.tsv").write_text("c1\tbin_001\nc2\tbin_001\nc3\tbin_002\n")
    (root / "passing_70_10_bins.stats.tsv").write_text(
        STATS_HEADER + "bin_001\t95.0\t1.0\t0.41\troot\t40000\t2500000\n"
    )
    study = [str(tmp_path / "study")]
    stats = M.find_stats(study)
    assert [os.path.basename(path) for path in stats] == ["passing_70_10_bins.stats.tsv"]
    rows = _by_genome(M.build(M.discover(study)))
    assert list(rows) == ["bin_001"]
    assert rows["bin_001"]["contigs"] == "2"
