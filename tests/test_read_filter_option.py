"""The optional read filter on the assembly module: off by default, and raw reads stay raw.

26_read_filtering of the benchmark set measures what thinning reads before a co-assembly costs and
buys. Two properties have to hold however the flag is wired, and both are what these tests pin.

The filter is off unless asked for, because the measurements that justify it are co-assemblies of
1 to 20 samples and one 18-sample group lost 21 of 118 clean MAGs.

And the filtered reads are the assembler's alone. Thinning flattens the differential-coverage
signal a binner separates genomes by, so `coverage` has to align the raw reads; if this module
rewrote the paths it records for the run, a later step would read the thinned pair and the binners
would be fed exactly the signal the filter removed.
"""

import json
import os

import pytest

from metawrap2.modules import assembly


@pytest.fixture
def reads(tmp_path):
    r1 = tmp_path / "r1.fastq"
    r2 = tmp_path / "r2.fastq"
    for path in (r1, r2):
        path.write_text("@a\nACGT\n+\nIIII\n")
    return str(r1), str(r2)


def _args(argv):
    return assembly._parse_args(argv)


def test_the_filter_is_off_by_default(reads):
    r1, r2 = reads
    args = _args(["-1", r1, "-2", r2, "-o", "out"])
    assert args.filter_reads is False


def test_the_filter_defaults_match_the_measured_operating_point(reads):
    """k=20 towards 20x with a 2x per-sample cap is the point the benchmark recommends."""
    r1, r2 = reads
    args = _args(["-1", r1, "-2", r2, "-o", "out"])
    assert args.filter_target == 20.0
    assert args.filter_k == 20
    assert args.filter_per_sample_cap == 2.0


def test_the_withdrawn_flags_are_gone(reads):
    """The shipped mw2norm takes neither, so offering them would have lied about the run."""
    r1, r2 = reads
    args = _args(["-1", r1, "-2", r2, "-o", "out"])
    assert not hasattr(args, "filter_alpha")
    assert not hasattr(args, "filter_redundant_quantile")


def test_the_flag_turns_it_on_and_options_carry(reads):
    r1, r2 = reads
    args = _args(
        [
            "-1",
            r1,
            "-2",
            r2,
            "-o",
            "out",
            "--filter-reads",
            "--filter-target",
            "30",
            "--filter-memory",
            "48",
        ]
    )
    assert args.filter_reads is True
    assert (args.filter_target, args.filter_memory) == (30.0, 48.0)


def test_the_command_names_every_sample_pair_once(tmp_path, reads, monkeypatch):
    """One invocation per group: the decision is group-wide and cannot be made per sample."""
    r1, r2 = reads
    args = _args(
        ["-1", r1, "-2", r2, "-o", str(tmp_path / "out"), "--filter-reads", "-t", "8", "-m", "64"]
    )
    seen = {}
    monkeypatch.setattr(assembly, "run", lambda cmd, **kw: seen.setdefault("cmd", cmd))
    monkeypatch.setattr(assembly, "dry_run", lambda: True)
    out1, out2 = assembly._filter_reads(args, None, str(tmp_path / "flt"), None)
    cmd = seen["cmd"]
    assert cmd.count("--in ") == 1
    assert "%s,%s" % (r1, r2) in cmd
    assert "--target 20" in cmd and "--k 20" in cmd
    assert "--alpha" not in cmd and "--redundant-quantile" not in cmd
    assert out1.endswith("filtered_1.fastq.gz") and out2.endswith("filtered_2.fastq.gz")


def test_the_sketch_budget_follows_the_run_when_not_given(tmp_path, reads, monkeypatch):
    r1, r2 = reads
    args = _args(["-1", r1, "-2", r2, "-o", str(tmp_path / "out"), "--filter-reads", "-m", "96"])
    seen = {}
    monkeypatch.setattr(assembly, "run", lambda cmd, **kw: seen.setdefault("cmd", cmd))
    monkeypatch.setattr(assembly, "dry_run", lambda: True)
    assembly._filter_reads(args, None, str(tmp_path / "flt"), None)
    assert "--memory-gb 96" in seen["cmd"]


def test_the_kept_share_is_read_from_the_report(tmp_path):
    stats = tmp_path / "filter_stats.json"
    stats.write_text(json.dumps({"pairs_in": 1000, "pairs_kept": 406}))
    assert assembly._filter_summary(str(stats)) == "40.6%"


@pytest.mark.parametrize("payload", ["", "{}", '{"pairs_in": 0, "pairs_kept": 0}', "not json"])
def test_an_unreadable_report_does_not_fail_the_run(tmp_path, payload):
    """The reads are written before the report, so a bad report must not lose a finished filter."""
    stats = tmp_path / "filter_stats.json"
    stats.write_text(payload)
    assert assembly._filter_summary(str(stats)) is None


def test_a_missing_report_does_not_fail_the_run(tmp_path):
    assert assembly._filter_summary(str(tmp_path / "absent.json")) is None


def test_the_filtered_pair_goes_under_the_output_directory(tmp_path, reads, monkeypatch):
    r1, r2 = reads
    out = tmp_path / "asm"
    args = _args(["-1", r1, "-2", r2, "-o", str(out), "--filter-reads"])
    monkeypatch.setattr(assembly, "run", lambda cmd, **kw: None)
    monkeypatch.setattr(assembly, "dry_run", lambda: True)
    o1, o2 = assembly._filter_reads(args, None, str(out / "filtered_reads"), None)
    for path in (o1, o2):
        assert os.path.commonpath([str(out), path]) == str(out)


def test_a_missing_mw2norm_is_named_rather_than_left_to_the_shell(tmp_path, reads, monkeypatch):
    """mw2norm is in no MetaWrap2 env, so the one failure every user can hit must say so."""
    r1, r2 = reads
    out = tmp_path / "asm"
    args = _args(["-1", r1, "-2", r2, "-o", str(out), "--filter-reads"])
    monkeypatch.setattr(assembly, "dry_run", lambda: False)
    monkeypatch.setattr(assembly, "conda_env_exists", lambda env: False)
    monkeypatch.setattr(assembly.shutil, "which", lambda name: None)
    said = []
    monkeypatch.setattr(
        assembly, "error", lambda msg: said.append(msg) or (_ for _ in ()).throw(SystemExit(1))
    )
    with pytest.raises(SystemExit):
        assembly._filter_reads(args, None, str(out / "filtered_reads"), None)
    assert "mw2norm" in said[0]
    assert "install-env" in said[0]


def test_a_dry_run_does_not_need_mw2norm_installed(tmp_path, reads, monkeypatch):
    """A printed plan has to stay printable on a machine that does not have the filter."""
    r1, r2 = reads
    out = tmp_path / "asm"
    args = _args(["-1", r1, "-2", r2, "-o", str(out), "--filter-reads"])
    monkeypatch.setattr(assembly, "dry_run", lambda: True)
    monkeypatch.setattr(assembly.shutil, "which", lambda name: None)
    monkeypatch.setattr(assembly, "run", lambda cmd, **kw: None)
    o1, o2 = assembly._filter_reads(args, None, str(out / "filtered_reads"), None)
    assert o1.endswith("filtered_1.fastq.gz")
    assert o2.endswith("filtered_2.fastq.gz")


def test_the_filter_is_refused_on_a_long_read_only_run(tmp_path, monkeypatch):
    """A long-read run has no pair to thin, and the command was built with the unset mates."""
    lr = tmp_path / "lr.fq"
    lr.write_text("@r\nACGT\n+\nIIII\n")
    said = []
    monkeypatch.setattr(
        assembly,
        "error",
        lambda msg: said.append(msg) or (_ for _ in ()).throw(SystemExit(1)),
    )
    with pytest.raises(SystemExit):
        assembly.main(["--long-reads", str(lr), "-o", str(tmp_path / "out"), "--filter-reads"])
    assert "--filter-reads needs paired short reads" in said[0]
