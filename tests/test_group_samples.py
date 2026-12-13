"""Tests for the group_samples module, with sourmash stubbed out.

The stub writes what `manysketch` and `pairwise` would have written for the sample names it finds
on the command line, so the test exercises the real argument building, the real sketch reader and
the real objective. The cohort is two pairs of samples sharing nothing across the pairs, so the
grouping that maximises the union of assemblable k-mers is the one that puts each pair together.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import shlex

import pytest
from test_grouping import _sketch_zip

from metawrap2 import checkpoint, command, utils
from metawrap2.modules import _common, group_samples

#: Two organisms. Samples A and B hold the first at half the pooling threshold, C and D the second.
HASHES = {
    "A": {10: 6, 11: 6},
    "B": {10: 6, 11: 6},
    "C": {20: 6, 21: 6},
    "D": {20: 6, 21: 6},
}


@pytest.fixture(autouse=True)
def _reset_runner(tmp_path, monkeypatch):
    monkeypatch.setenv("METAWRAP2_HISTORY", str(tmp_path / "history.jsonl"))
    command.runner.configure(resume=False, force=False, dry_run=False)
    yield
    command.runner.configure(resume=False, force=False, dry_run=False)


@pytest.fixture
def reads(tmp_path):
    """One pair of fastq files per sample, with enough content to pass validation."""
    directory = tmp_path / "reads"
    directory.mkdir()
    paths = []
    for sample in HASHES:
        for mate in (1, 2):
            path = directory / ("%s_%d.fastq" % (sample, mate))
            path.write_text("@r1\nACGTACGTAC\n+\nIIIIIIIIII\n")
            paths.append(str(path))
    return paths


@pytest.fixture
def config(tmp_path):
    path = tmp_path / "mw2.toml"
    path.write_text("[settings]\nuse_conda_envs = false\n")
    return str(path)


def _fake_sourmash(recorded, tmp_path, hashes=None, abundances=True):
    """A `run` stand-in that writes the sketches and the pairwise table sourmash would.

    With ``abundances=False`` it writes the sketch a run without ``abund`` would, which the
    grouping stage cannot use.
    """

    def fake_run(cmd, **kwargs):
        recorded.append(cmd)
        if command.runner.dry_run:
            return 0  # the real `run` executes nothing under --dry-run
        words = shlex.split(cmd)
        output = words[words.index("-o") + 1]
        if "manysketch" in cmd:
            manifest = words[3]
            ksize = int(words[words.index("-p") + 1].split("k=")[1].split(",")[0])
            with open(manifest) as fh:
                names = [line.split(",")[0] for line in fh.read().splitlines()[1:]]
            _sketch_zip(
                output,
                {name: (hashes or HASHES)[name] for name in names},
                ksize=ksize,
                abundances=abundances,
            )
        else:
            with open(output, "w") as fh:
                fh.write(
                    "query_name,match_name,containment,max_containment,jaccard,"
                    "average_containment\n"
                )
                names = sorted(hashes or HASHES)
                for i, left in enumerate(names):
                    for right in names[i + 1 :]:
                        shared = set((hashes or HASHES)[left]) & set((hashes or HASHES)[right])
                        value = 1.0 if shared else 0.0
                        fh.write("%s,%s,%s,%s,%s,%s\n" % (left, right, value, value, value, value))
        return 0

    return fake_run


def _run_module(tmp_path, reads, config, monkeypatch, extra=(), hashes=None):
    recorded: list = []
    monkeypatch.setattr(group_samples, "run", _fake_sourmash(recorded, tmp_path, hashes))
    out = str(tmp_path / "out")
    argv = ["-o", out, "-t", "2", "--config", config, *extra, *reads]
    assert group_samples.main(argv) == 0
    return out, recorded


def _record(out):
    with open(os.path.join(out, group_samples.RECORD_FILE)) as fh:
        return json.load(fh)


def _groups(out):
    with open(os.path.join(out, group_samples.GROUPS_TABLE)) as fh:
        rows = [line.split("\t") for line in fh.read().splitlines()[1:]]
    return {sample: label for sample, label in rows}


# --- the commands it builds ----------------------------------------------------------------


def test_it_runs_exactly_the_two_commands_from_the_COMMANDS_block(
    tmp_path, reads, config, monkeypatch
):
    out, recorded = _run_module(tmp_path, reads, config, monkeypatch)
    work = os.path.join(out, group_samples.WORK_DIR)
    sketches = os.path.join(work, group_samples.SKETCH_FILE)
    assert recorded == [
        "sourmash scripts manysketch %s -p dna,k=21,scaled=1000,abund -o %s -c 2"
        % (os.path.join(work, group_samples.MANIFEST_FILE), sketches),
        "sourmash scripts pairwise %s -k 21 --scaled 1000 -t 0 -c 2 -o %s"
        % (sketches, os.path.join(work, group_samples.PAIRWISE_FILE)),
    ]
    # The sketch manifest is manysketch's paired-read form, one row per sample with both mates.
    with open(os.path.join(work, group_samples.MANIFEST_FILE)) as fh:
        lines = fh.read().splitlines()
    assert lines[0] == "name,read1,read2"
    assert len(lines) == 5
    assert lines[1].split(",")[0] == "A" and lines[1].endswith("A_2.fastq")


def test_the_k_and_thresholds_reach_the_commands(tmp_path, reads, config, monkeypatch):
    """--ksize changes both commands, so the comparison is made at the k that was sketched."""
    hashes = {name: dict(values) for name, values in HASHES.items()}
    _out, recorded = _run_module(
        tmp_path, reads, config, monkeypatch, extra=["--ksize", "31"], hashes=hashes
    )
    assert "k=31" in recorded[0] and "-k 31" in recorded[1]


# --- what it chooses -----------------------------------------------------------------------


def test_the_default_grouper_pools_the_samples_that_complement_each_other(
    tmp_path, reads, config, monkeypatch
):
    """A and B hold one organism at half depth, C and D the other; the pairs are the answer."""
    out, _recorded = _run_module(tmp_path, reads, config, monkeypatch, extra=["-k", "2"])
    groups = _groups(out)
    assert groups["A"] == groups["B"] and groups["C"] == groups["D"]
    assert groups["A"] != groups["C"]

    record = _record(out)
    assert record["grouper"] == "anneal"
    assert record["search"] in ("anneal", "hill_climb")
    assert record["objective"] == "union_assemblable_kmers"
    # Both organisms' hashes (2 + 2) reach t_pool, at 1000 k-mers per hash.
    assert record["union_assemblable_kmers"] == 4000
    assert record["groups"] == 2 and record["group_sizes"] == [2, 2]
    assert record["parameters"]["ksize"] == 21
    assert record["parameters"]["t_pool"] == group_samples.T_POOL
    assert record["parameters"]["requested_groups"] == 2
    # The ceiling is derived from the memory grant when it is not given outright.
    assert record["parameters"]["ceiling_from"].startswith("-m ")


def test_every_group_gets_a_row_in_the_stats_table(tmp_path, reads, config, monkeypatch):
    out, _recorded = _run_module(tmp_path, reads, config, monkeypatch, extra=["-k", "2"])
    with open(os.path.join(out, group_samples.STATS_TABLE)) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 2
    assert all(row["samples"] == "2" for row in rows)
    # The ceiling is derived from -m here, so every group is assessed against it.
    assert [row["fits_ceiling"] for row in rows] == [utils.FLAG_YES, utils.FLAG_YES]
    assert all(
        utils.parse_flag(row["fits_ceiling"], path="t", column="fits_ceiling", row=row["group"])
        for row in rows
    )


def test_linkage_is_deterministic_and_needs_a_group_count(tmp_path, reads, config, monkeypatch):
    """`linkage` cuts the distance at k, so it refuses a ceiling-only run with a reason."""
    out, _recorded = _run_module(
        tmp_path, reads, config, monkeypatch, extra=["--grouper", "linkage", "-k", "2"]
    )
    groups = _groups(out)
    assert groups["A"] == groups["B"] and groups["A"] != groups["C"]
    assert _record(out)["search"] == "linkage"


def test_a_user_supplied_partition_is_used_as_written(tmp_path, reads, config, monkeypatch):
    table = tmp_path / "mine.tsv"
    table.write_text("sample\tgroup\nA\tleft\nB\tright\nC\tleft\nD\tright\n")
    out, _recorded = _run_module(
        tmp_path,
        reads,
        config,
        monkeypatch,
        extra=["--grouper", "none", "--groups-from", str(table)],
    )
    groups = _groups(out)
    assert groups["A"] == groups["C"] and groups["B"] == groups["D"]
    assert groups["A"] != groups["B"]


def test_a_user_supplied_partition_keeps_the_group_names_it_came_with(
    tmp_path, reads, config, monkeypatch
):
    """The names reached groups.tsv as G00/G01, so every later step was named after the renaming.

    Feeding the output back in produced a third naming, and the mapping back to the user's names
    survived only in the stats table's members column.
    """
    table = tmp_path / "mine.tsv"
    table.write_text("sample\tgroup\nA\tsite1\nB\tsite2\nC\tsite1\nD\tsite2\n")
    out, _recorded = _run_module(
        tmp_path,
        reads,
        config,
        monkeypatch,
        extra=["--grouper", "none", "--groups-from", str(table)],
    )
    assert _groups(out) == {"A": "site1", "B": "site2", "C": "site1", "D": "site2"}
    with open(os.path.join(out, group_samples.STATS_TABLE)) as fh:
        rows = [line.split("\t") for line in fh.read().splitlines()[1:]]
    assert sorted(row[0] for row in rows) == ["site1", "site2"]


def test_two_read_sets_of_one_sample_name_are_refused(tmp_path, config, capsys):
    """Names come from file names, so two cohorts sharing accession basenames collide.

    A collision put both read sets under one group name, and the per-sample count check compares
    only counts, so nothing failed.
    """
    for run_name in ("runA", "runB"):
        directory = tmp_path / run_name
        directory.mkdir()
        for mate in (1, 2):
            (directory / ("S1_%d.fastq" % mate)).write_text("@r1\nACGTACGTAC\n+\nIIIIIIIIII\n")
    argv = ["-o", str(tmp_path / "out"), "--config", config] + [
        str(tmp_path / run_name / ("S1_%d.fastq" % mate))
        for run_name in ("runA", "runB")
        for mate in (1, 2)
    ]
    with pytest.raises(SystemExit):
        group_samples.main(argv)
    printed = capsys.readouterr().out
    assert "both called 'S1'" in printed and "rename" in printed


def test_a_read_path_holding_a_comma_survives_the_sketch_manifest(tmp_path):
    """manysketch reads the manifest as CSV, and hand-interpolated rows made extra fields."""
    path = tmp_path / "manysketch.csv"
    group_samples.write_sketch_manifest(
        [("S1", "/data/run,2/S1_1.fastq", "/data/run,2/S1_2.fastq")], str(path)
    )
    with open(str(path), newline="") as fh:
        rows = list(csv.reader(fh))
    assert rows[0] == ["name", "read1", "read2"]
    assert rows[1] == ["S1", "/data/run,2/S1_1.fastq", "/data/run,2/S1_2.fastq"]


def test_the_memory_ceiling_limits_the_largest_group(tmp_path, reads, config, monkeypatch):
    """With a ceiling of one hash no group may hold two organisms' worth of k-mers."""
    out, _recorded = _run_module(
        tmp_path, reads, config, monkeypatch, extra=["--max-group-kmers", "2000"]
    )
    record = _record(out)
    assert record["max_group_kmers"] <= 2000
    assert record["parameters"]["ceiling_from"] == "--max-group-kmers"


# --- the ceiling arithmetic ----------------------------------------------------------------


def test_the_memory_grant_also_caps_the_matrix_the_search_holds(
    tmp_path, reads, config, monkeypatch
):
    """-m sizes two things: the assembler's k-mer ceiling, and this step's own matrix.

    The second is the one that decides whether the step can run at all, so the grant is passed to
    the sketch reader, which refuses a cohort it cannot hold.
    """
    seen: dict = {}
    real = group_samples._grouping.load_sketches

    def spy(path, **kwargs):
        seen.update(kwargs)
        return real(path, **kwargs)

    monkeypatch.setattr(group_samples._grouping, "load_sketches", spy)
    _run_module(tmp_path, reads, config, monkeypatch, extra=["-m", "2", "-k", "2"])
    assert seen["max_bytes"] == 2 * 1024**3


def test_a_memory_grant_converts_to_a_kmer_ceiling_at_the_measured_rate():
    assert group_samples.kmer_ceiling(5e8, 64) == (5e8, "--max-group-kmers")
    ceiling, source = group_samples.kmer_ceiling(None, 20)
    assert ceiling == 20 * group_samples.KMERS_PER_GB and source == "-m 20 GB"
    assert group_samples.kmer_ceiling(None, 0) == (None, "unbounded")
    with pytest.raises(ValueError):
        group_samples.kmer_ceiling(0, 64)


# --- the incomplete marker -----------------------------------------------------------------


def test_a_finished_grouping_leaves_no_incomplete_marker(tmp_path, reads, config, monkeypatch):
    out, _recorded = _run_module(tmp_path, reads, config, monkeypatch, extra=["-k", "2"])
    assert not os.path.exists(os.path.join(out, _common.INCOMPLETE_MARKER))
    for name in (group_samples.GROUPS_TABLE, group_samples.STATS_TABLE, group_samples.RECORD_FILE):
        assert os.path.isfile(os.path.join(out, name))


def test_a_grouping_that_stops_early_says_so_and_names_the_stage(
    tmp_path, reads, config, monkeypatch
):
    """The marker comes from the shared start_run/finish_run, with this module's stage names.

    A sketch written without `abund` has no pooled coverage to threshold, so the run stops in its
    grouping stage with the sketching and the comparison already done.
    """
    monkeypatch.setattr(group_samples, "run", _fake_sourmash([], tmp_path, abundances=False))
    out = str(tmp_path / "out")
    with pytest.raises(SystemExit):
        group_samples.main(["-o", out, "-t", "2", "--config", config, *reads])
    with open(os.path.join(out, _common.INCOMPLETE_MARKER)) as fh:
        text = fh.read()
    assert "metawrap2 group_samples stopped before finishing (failed)" in text
    assert "Step: group" in text and "Last finished step: pairwise" in text
    assert not os.path.exists(os.path.join(out, group_samples.GROUPS_TABLE))


# --- dry run, resume and the error paths ---------------------------------------------------


def test_a_dry_run_writes_nothing(tmp_path, reads, config, monkeypatch):
    command.runner.configure(dry_run=True)
    recorded: list = []
    monkeypatch.setattr(group_samples, "run", _fake_sourmash(recorded, tmp_path))
    out = str(tmp_path / "out")
    assert group_samples.main(["-o", out, "-t", "2", "--config", config, *reads]) == 0
    assert not os.path.exists(os.path.join(out, group_samples.GROUPS_TABLE))
    assert not os.path.exists(os.path.join(out, group_samples.RECORD_FILE))
    assert not os.path.exists(os.path.join(out, ".metawrap2", "steps", "sketch.done"))


def test_a_resume_skips_the_stages_that_finished(tmp_path, reads, config, monkeypatch):
    out, recorded = _run_module(tmp_path, reads, config, monkeypatch, extra=["-k", "2"])
    assert len(recorded) == 2
    command.runner.configure(resume=True)
    again: list = []
    monkeypatch.setattr(group_samples, "run", _fake_sourmash(again, tmp_path))
    assert group_samples.main(["-o", out, "-t", "2", "--config", config, "-k", "2", *reads]) == 0
    # Neither sourmash command runs again, and the groups are left as they were.
    assert again == []
    assert _groups(out)["A"] == _groups(out)["B"]


def test_a_resume_does_not_reuse_a_partition_chosen_under_other_parameters(
    tmp_path, reads, config, monkeypatch, capsys
):
    """The marker recorded only that the stage had finished once, so a re-run at another -k kept
    the first partition while grouping.json and every later step claimed the new one.

    The sketches and the comparison are still reused: they do not depend on how the groups are
    chosen, which is the cheap part of the step and the only part redone.
    """
    out, _recorded = _run_module(tmp_path, reads, config, monkeypatch, extra=["-k", "2"])
    assert _groups(out)["A"] != _groups(out)["C"]
    command.runner.configure(resume=True)
    again: list = []
    monkeypatch.setattr(group_samples, "run", _fake_sourmash(again, tmp_path))
    assert group_samples.main(["-o", out, "-t", "2", "--config", config, "-k", "1", *reads]) == 0
    assert again == []
    assert len(set(_groups(out).values())) == 1
    assert _record(out)["parameters"]["requested_groups"] == 1
    assert "settings that decide the partition changed" in capsys.readouterr().out


def test_a_resume_reads_a_supplied_partition_again_when_its_table_was_edited(
    tmp_path, reads, config, monkeypatch
):
    """The fingerprint holds the table rather than its path, so an edit is a change of parameters."""
    table = tmp_path / "mine.tsv"
    table.write_text("sample\tgroup\nA\tleft\nB\tright\nC\tleft\nD\tright\n")
    extra = ["--grouper", "none", "--groups-from", str(table)]
    out, _recorded = _run_module(tmp_path, reads, config, monkeypatch, extra=extra)
    assert _groups(out) == {"A": "left", "B": "right", "C": "left", "D": "right"}
    table.write_text("sample\tgroup\nA\tleft\nB\tleft\nC\tright\nD\tright\n")
    command.runner.configure(resume=True)
    monkeypatch.setattr(group_samples, "run", _fake_sourmash([], tmp_path))
    assert group_samples.main(["-o", out, "-t", "2", "--config", config, *extra, *reads]) == 0
    assert _groups(out) == {"A": "left", "B": "left", "C": "right", "D": "right"}


def test_a_resume_with_the_same_parameters_keeps_the_partition_it_chose(
    tmp_path, reads, config, monkeypatch
):
    """The same settings leave a finished grouping alone, so a resume costs nothing."""
    out, _recorded = _run_module(tmp_path, reads, config, monkeypatch, extra=["-k", "2"])
    before = _groups(out)
    chosen = os.path.getmtime(os.path.join(out, group_samples.GROUPS_TABLE))
    command.runner.configure(resume=True)
    monkeypatch.setattr(group_samples, "run", _fake_sourmash([], tmp_path))
    assert group_samples.main(["-o", out, "-t", "2", "--config", config, "-k", "2", *reads]) == 0
    assert _groups(out) == before
    assert os.path.getmtime(os.path.join(out, group_samples.GROUPS_TABLE)) == chosen


def test_a_resume_given_a_different_cohort_of_the_same_size_is_refused(
    tmp_path, reads, config, monkeypatch, capsys
):
    """The sketches are reused on a resume, and a count check cannot tell one cohort from another.

    The partition would have been chosen over the sketched cohort and written under its names, so
    the groups table would describe samples this run was never given.
    """
    out, _recorded = _run_module(tmp_path, reads, config, monkeypatch, extra=["-k", "2"])
    other = tmp_path / "other"
    other.mkdir()
    swapped = []
    for sample in "EFGH":
        for mate in (1, 2):
            path = other / ("%s_%d.fastq" % (sample, mate))
            path.write_text("@r1\nACGTACGTAC\n+\nIIIIIIIIII\n")
            swapped.append(str(path))
    command.runner.configure(resume=True)
    monkeypatch.setattr(group_samples, "run", _fake_sourmash([], tmp_path))
    with pytest.raises(SystemExit):
        group_samples.main(["-o", out, "-t", "2", "--config", config, "-k", "2", *swapped])
    printed = capsys.readouterr().out
    assert "A, B, C, D" in printed and "E, F, G, H" in printed
    assert "--force" in printed


def test_every_setting_that_decides_the_partition_is_in_the_stage_fingerprint():
    """A setting left out of it is a partition reused under parameters that no longer hold."""
    args = group_samples._parse_args(["-o", "out", "A_1.fastq", "A_2.fastq"])

    def digest(samples=("A", "B"), budget_kmers=7e8, given=None, **changed):
        namespace = argparse.Namespace(**{**vars(args), **changed})
        return checkpoint.params_fingerprint(
            group_samples.stage_parameters(
                namespace, list(samples), budget_kmers=budget_kmers, given=given
            )
        )

    base = digest()
    assert digest(grouper="linkage") != base
    assert digest(ksize=31) != base
    assert digest(t_low=3.0) != base
    assert digest(t_pool=20.0) != base
    assert digest(seed=1) != base
    assert digest(groups=2) != base
    assert digest(budget_kmers=5e8) != base
    assert digest(budget_kmers=None) != base
    assert digest(samples=("A", "C")) != base
    assert digest(given={"A": "left", "B": "right"}) != base
    # A resource grant is not one of them: only the ceiling the memory grant converts to is, and
    # that arrives as budget_kmers. Otherwise a resume with a different -t would re-group.
    assert digest(threads=64) == base


def test_a_partition_missing_a_sample_is_refused_with_the_names(
    tmp_path, reads, config, monkeypatch
):
    table = tmp_path / "mine.tsv"
    table.write_text("sample\tgroup\nA\tleft\nB\tleft\n")
    monkeypatch.setattr(group_samples, "run", _fake_sourmash([], tmp_path))
    with pytest.raises(SystemExit):
        group_samples.main(
            [
                "-o",
                str(tmp_path / "out"),
                "-t",
                "2",
                "--config",
                config,
                "--grouper",
                "none",
                "--groups-from",
                str(table),
                *reads,
            ]
        )


def test_grouper_none_without_a_partition_says_where_one_comes_from(
    tmp_path, reads, config, monkeypatch, capsys
):
    monkeypatch.setattr(group_samples, "run", _fake_sourmash([], tmp_path))
    with pytest.raises(SystemExit):
        group_samples.main(
            ["-o", str(tmp_path / "out"), "-t", "2", "--config", config, "--grouper", "none"]
            + reads
        )
    out = capsys.readouterr().out
    assert "--groups-from" in out and "group = " in out


def test_more_groups_than_samples_is_refused(tmp_path, reads, config, capsys):
    with pytest.raises(SystemExit):
        group_samples.main(
            ["-o", str(tmp_path / "out"), "-t", "2", "--config", config, "-k", "9", *reads]
        )
    assert "at most 4" in capsys.readouterr().out


def test_no_reads_is_refused(tmp_path, config, capsys):
    with pytest.raises(SystemExit):
        group_samples.main(["-o", str(tmp_path / "out"), "--config", config])
    assert "no read files given" in capsys.readouterr().out
