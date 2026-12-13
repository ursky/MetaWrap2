"""The `filter_reads` module: the k-mer depth filter as a module of its own.

The filter used to be reachable only as `assembly --filter-reads`, and all three of the defects
that kept it from ever running were in that one caller. It is a module here, so it can be run on a
read set directly, and `assembly` calls the same code through `metawrap2.readfilter`.

What these tests pin: the command the module builds (one `--in` per sample pair, each arriving as
its own argv entry), the input it refuses, and the run record and step state every module writes.
"""

from __future__ import annotations

import gzip
import json
import os
import shlex

import pytest
from _banner import unbanner

from metawrap2 import command, readfilter
from metawrap2.modules import filter_reads

FASTQ = "@r\nACGTACGTAC\n+\nIIIIIIIIII\n"


@pytest.fixture(autouse=True)
def _own_history(tmp_path, monkeypatch):
    """Keep the run record out of ``~/.metawrap2/history.jsonl``."""
    monkeypatch.setenv("METAWRAP2_HISTORY", str(tmp_path / "history.jsonl"))


def _pair(tmp_path, sample="a"):
    r1 = tmp_path / ("%s_1.fastq" % sample)
    r2 = tmp_path / ("%s_2.fastq" % sample)
    for path in (r1, r2):
        path.write_text(FASTQ)
    return str(r1), str(r2)


def _fake_filter(monkeypatch, kept=406, total=1000):
    """Stand in for mw2norm: record the command, write the pair and the report it would write."""
    calls = []

    def fake_run(cmd, env=None, tool=None, **kwargs):
        calls.append(cmd)
        argv = shlex.split(cmd) if isinstance(cmd, str) else list(cmd)
        for flag in ("--out-1", "--out-2"):
            with gzip.open(argv[argv.index(flag) + 1], "wt") as fh:
                fh.write(FASTQ)
        samples = [argv[i + 1] for i, tok in enumerate(argv) if tok == "--in"]
        with open(argv[argv.index("--stats") + 1], "w") as fh:
            json.dump(
                {
                    "pairs_in": total,
                    "pairs_kept": kept,
                    "per_sample": [
                        {
                            "sample": os.path.basename(pair.split(",")[0]),
                            "pairs_in": total // len(samples),
                            "pairs_kept": kept // len(samples),
                            "scale": 0.5,
                        }
                        for pair in samples
                    ],
                },
                fh,
            )
        return 0

    monkeypatch.setattr(readfilter, "run", fake_run)
    # The module checks the binary is installed before building anything, since a missing one
    # otherwise surfaces as a command-not-found. Only mw2norm is faked onto PATH here.
    monkeypatch.setattr(
        readfilter.shutil,
        "which",
        lambda name: "/usr/local/bin/mw2norm" if name == readfilter.TOOL else None,
    )
    return calls


def _argv_of(calls):
    assert len(calls) == 1, calls
    return shlex.split(calls[0])


# --- the command -----------------------------------------------------------------------------


def test_the_pair_reaches_mw2norm_as_two_argv_tokens(tmp_path, monkeypatch):
    """mw2norm matches argv entry by entry, and `command.run` splits the string with shlex.

    The flag and its value were once substituted as one template field, which `fill_command`
    quotes into a single shell word, so the filter saw "--in r1,r2" as one unknown argument and
    exited 2 before reading a byte. Asserted on the argv, since the command string looks right
    either way.
    """
    r1, r2 = _pair(tmp_path)
    calls = _fake_filter(monkeypatch)
    assert filter_reads.main(["-1", r1, "-2", r2, "-o", str(tmp_path / "out")]) == 0
    argv = _argv_of(calls)
    assert argv[0] == "mw2norm"
    assert argv[1] == "--in"
    assert argv[2] == "%s,%s" % (r1, r2)
    for flag in ("--out-1", "--out-2", "--k", "--target", "--per-sample-cap", "--memory-gb"):
        assert flag in argv
        assert not argv[argv.index(flag) + 1].startswith("--")


def test_every_sample_pair_is_its_own_in_argument(tmp_path, monkeypatch):
    """One invocation for the whole set: a pair is dropped because the group covers its k-mers."""
    a1, a2 = _pair(tmp_path, "a")
    b1, b2 = _pair(tmp_path, "b")
    calls = _fake_filter(monkeypatch)
    assert (
        filter_reads.main(["-1", a1, "-2", a2, "-1", b1, "-2", b2, "-o", str(tmp_path / "out")])
        == 0
    )
    argv = _argv_of(calls)
    assert [argv[i + 1] for i, tok in enumerate(argv) if tok == "--in"] == [
        "%s,%s" % (a1, a2),
        "%s,%s" % (b1, b2),
    ]


def test_a_read_path_holding_a_space_arrives_as_one_argument(tmp_path, monkeypatch):
    r1 = tmp_path / "a sample_1.fastq"
    r2 = tmp_path / "a sample_2.fastq"
    for path in (r1, r2):
        path.write_text(FASTQ)
    calls = _fake_filter(monkeypatch)
    assert filter_reads.main(["-1", str(r1), "-2", str(r2), "-o", str(tmp_path / "out")]) == 0
    argv = _argv_of(calls)
    assert argv[argv.index("--in") + 1] == "%s,%s" % (r1, r2)


def test_the_defaults_are_the_measured_operating_point(tmp_path, monkeypatch):
    """k=20 towards 20x with a 2x per-sample cap is what the benchmark recommends."""
    r1, r2 = _pair(tmp_path)
    calls = _fake_filter(monkeypatch)
    assert filter_reads.main(["-1", r1, "-2", r2, "-o", str(tmp_path / "out")]) == 0
    argv = _argv_of(calls)
    assert argv[argv.index("--k") + 1] == "20"
    assert argv[argv.index("--target") + 1] == "20.0"
    assert argv[argv.index("--per-sample-cap") + 1] == "2.0"


def test_the_sketch_budget_follows_the_run_unless_asked_for(tmp_path, monkeypatch):
    r1, r2 = _pair(tmp_path)
    calls = _fake_filter(monkeypatch)
    assert filter_reads.main(["-1", r1, "-2", r2, "-o", str(tmp_path / "budget"), "-m", "96"]) == 0
    argv = _argv_of(calls)
    assert argv[argv.index("--memory-gb") + 1] == "96.0"

    calls.clear()
    assert (
        filter_reads.main(
            ["-1", r1, "-2", r2, "-o", str(tmp_path / "asked"), "-m", "96", "--filter-memory", "12"]
        )
        == 0
    )
    argv = _argv_of(calls)
    assert argv[argv.index("--memory-gb") + 1] == "12.0"


# --- what it writes --------------------------------------------------------------------------


def test_the_pair_the_report_and_the_run_record_are_in_the_output_directory(tmp_path, monkeypatch):
    r1, r2 = _pair(tmp_path)
    _fake_filter(monkeypatch)
    out = tmp_path / "out"
    assert filter_reads.main(["-1", r1, "-2", r2, "-o", str(out)]) == 0
    for name in (readfilter.OUT_1, readfilter.OUT_2, readfilter.STATS):
        assert (out / name).is_file(), name
    assert (out / "provenance.txt").is_file()
    config = json.loads((out / "run_config.json").read_text())
    assert config["module"] == "filter_reads"
    assert config["parameters"]["reads_1"] == [r1]


def test_the_kept_share_and_the_per_sample_counts_are_reported(tmp_path, monkeypatch, capsys):
    a1, a2 = _pair(tmp_path, "a")
    b1, b2 = _pair(tmp_path, "b")
    _fake_filter(monkeypatch, kept=400, total=1000)
    assert (
        filter_reads.main(["-1", a1, "-2", a2, "-1", b1, "-2", b2, "-o", str(tmp_path / "out")])
        == 0
    )
    printed = unbanner(capsys.readouterr().out)
    assert "kept 40.0% of the read pairs" in printed
    assert "a_1.fastq: kept 200 of 500 pairs (40.0%)" in printed


def test_a_finished_filter_is_skipped_on_resume(tmp_path, monkeypatch, capsys):
    """The step state is under .metawrap2/, as in every module, so --resume costs nothing."""
    r1, r2 = _pair(tmp_path)
    calls = _fake_filter(monkeypatch)
    out = tmp_path / "out"
    assert filter_reads.main(["-1", r1, "-2", r2, "-o", str(out)]) == 0
    assert (out / ".metawrap2" / "steps" / "filter.done").is_file()

    command.runner.configure(resume=True)
    capsys.readouterr()
    assert filter_reads.main(["-1", r1, "-2", r2, "-o", str(out)]) == 0
    assert len(calls) == 1
    assert "skipping the read filter" in unbanner(capsys.readouterr().out)


def test_a_resume_at_a_different_k_filters_again(tmp_path, monkeypatch):
    """The marker records the settings the pair was filtered at, as every parametrised stage does.

    Without that, a resume reused reads the run's own record does not describe.
    """
    r1, r2 = _pair(tmp_path)
    calls = _fake_filter(monkeypatch)
    out = str(tmp_path / "out")
    assert filter_reads.main(["-1", r1, "-2", r2, "-o", out]) == 0
    command.runner.configure(resume=True)
    assert filter_reads.main(["-1", r1, "-2", r2, "-o", out, "--filter-k", "25"]) == 0
    assert len(calls) == 2
    assert _argv_of(calls[1:])[_argv_of(calls[1:]).index("--k") + 1] == "25"


def test_a_dry_run_prints_the_command_and_filters_nothing(tmp_path, capsys):
    """The plan has to print on a machine that has no mw2norm, and leave no filtered reads."""
    r1, r2 = _pair(tmp_path)
    out = tmp_path / "out"
    command.runner.configure(dry_run=True)
    assert filter_reads.main(["-1", r1, "-2", r2, "-o", str(out)]) == 0
    printed = capsys.readouterr()
    assert "mw2norm --in %s,%s" % (r1, r2) in printed.err
    assert not (out / readfilter.OUT_1).exists()
    assert not (out / readfilter.OUT_2).exists()


# --- what it refuses -------------------------------------------------------------------------


def test_long_reads_are_refused_with_the_reason(tmp_path, capsys):
    """The filter counts k-mers over a pair and writes a pair back, so -L has nothing to do.

    Declared and refused by name: argparse would otherwise report an unrecognised argument, and
    `assembly` takes -L, so that command line is the one a user arrives with.
    """
    long_reads = tmp_path / "lr.fastq"
    long_reads.write_text(FASTQ)
    with pytest.raises(SystemExit):
        filter_reads.main(["-L", str(long_reads), "-o", str(tmp_path / "out")])
    said = unbanner(capsys.readouterr().out)
    assert "cannot filter long reads" in said
    assert "metawrap2 assembly -L" in said


def test_a_mate_without_its_pair_is_refused_with_the_count_of_each(tmp_path, capsys):
    r1, _r2 = _pair(tmp_path)
    with pytest.raises(SystemExit):
        filter_reads.main(["-1", r1, "-o", str(tmp_path / "out")])
    said = unbanner(capsys.readouterr().out)
    assert "-1 was given 1 time(s) and -2 0 time(s)" in said


def test_no_reads_at_all_is_refused(tmp_path, capsys):
    with pytest.raises(SystemExit):
        filter_reads.main(["-o", str(tmp_path / "out")])
    assert "nothing to filter" in unbanner(capsys.readouterr().out)


def test_a_missing_mw2norm_is_named_with_the_build_command(tmp_path, monkeypatch, capsys):
    """mw2norm is in no default MetaWrap2 env, so this is the failure every new user can hit."""
    r1, r2 = _pair(tmp_path)
    monkeypatch.setattr(readfilter.shutil, "which", lambda name: None)
    monkeypatch.setattr(readfilter, "conda_env_exists", lambda env: False)
    with pytest.raises(SystemExit):
        filter_reads.main(["-1", r1, "-2", r2, "-o", str(tmp_path / "out")])
    said = unbanner(capsys.readouterr().out)
    assert "mw2norm" in said
    assert "metawrap2 install-env norm" in said


# --- mw2norm's report ------------------------------------------------------------------------


def test_the_kept_share_is_read_from_the_report(tmp_path):
    stats = tmp_path / readfilter.STATS
    stats.write_text(json.dumps({"pairs_in": 1000, "pairs_kept": 406}))
    assert readfilter.kept_share(str(stats)) == "40.6%"


@pytest.mark.parametrize("payload", ["", "{}", '{"pairs_in": 0, "pairs_kept": 0}', "not json"])
def test_an_unreadable_report_does_not_fail_the_run(tmp_path, payload):
    """The reads are written before the report, so a bad report must not lose a finished filter."""
    stats = tmp_path / readfilter.STATS
    stats.write_text(payload)
    assert readfilter.kept_share(str(stats)) is None
    assert readfilter.per_sample_lines(str(stats)) == []


def test_a_missing_report_does_not_fail_the_run(tmp_path):
    assert readfilter.kept_share(str(tmp_path / "absent.json")) is None
    assert readfilter.per_sample_lines(str(tmp_path / "absent.json")) == []


def test_a_sample_the_report_states_nothing_about_is_left_out(tmp_path):
    """Each sample is scaled on its own, so a row without counts cannot be filled in from the rest."""
    stats = tmp_path / readfilter.STATS
    stats.write_text(
        json.dumps(
            {
                "pairs_in": 10,
                "pairs_kept": 5,
                "per_sample": [
                    {"sample": "a_1.fastq", "pairs_in": 10, "pairs_kept": 5},
                    {"sample": "b_1.fastq"},
                    "not a row",
                ],
            }
        )
    )
    assert readfilter.per_sample_lines(str(stats)) == ["a_1.fastq: kept 5 of 10 pairs (50.0%)"]
