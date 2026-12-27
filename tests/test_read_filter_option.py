"""`assembly --filter-reads`: off by default here, and the raw reads stay raw.

26_read_filtering of the benchmark set measures what thinning reads before a co-assembly costs and
buys. Two properties have to hold however the flag is wired, and both are what these tests pin.

The filter is off unless asked for on `assembly` itself, because the measurements that justify it
are co-assemblies of 1 to 20 samples and one 18-sample group lost 16.7 of 118 clean MAGs. The `run`
and `cohort` drivers switch it on for the assemblies they plan, which is why `--no-filter-reads`
exists.

And the filtered reads are the assembler's alone. Thinning flattens the differential-coverage
signal a binner separates genomes by, so `coverage` has to align the raw reads; if the module
rewrote the paths it records for the run, a later step would read the thinned pair and the binners
would be fed exactly the signal the filter removed.

The filter itself is tested in tests/test_filter_reads_module.py, against the `filter_reads`
module and `metawrap2.readfilter`, which `assembly` calls.
"""

import gzip
import json
import os
import shlex

import pytest

from metawrap2 import command, readfilter
from metawrap2.commands import run as driver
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


def _dry_filter(monkeypatch):
    """Record the command a dry run of the filter would print, and run nothing."""
    seen = {}
    monkeypatch.setattr(readfilter, "run", lambda cmd, **kw: seen.setdefault("cmd", cmd))
    command.runner.configure(dry_run=True)
    return seen


# --- the flag --------------------------------------------------------------------------------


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


def test_no_filter_reads_turns_the_drivers_default_off_again(reads):
    """`run` and `cohort` pass --filter-reads, then the sheet's own options; the last one wins."""
    r1, r2 = reads
    base = ["-1", r1, "-2", r2, "-o", "out"]
    assert _args(base + ["--filter-reads", "--no-filter-reads"]).filter_reads is False
    assert _args(base + ["--no-filter-reads", "--filter-reads"]).filter_reads is True
    assert _args(base + ["--no-filter-reads"]).filter_reads is False


def test_a_k_the_filter_cannot_count_on_is_refused_before_it_runs(reads, capsys):
    """mw2norm counts in a 64-bit word, so k is at most 32; it exits 2 on anything else."""
    r1, r2 = reads
    for value in ("33", "3"):
        with pytest.raises(SystemExit):
            _args(["-1", r1, "-2", r2, "-o", "out", "--filter-reads", "--filter-k", value])
        assert "--filter-k" in capsys.readouterr().err


# --- the command assembly builds -------------------------------------------------------------


def test_the_command_names_every_sample_pair_once(tmp_path, reads, monkeypatch):
    """One invocation per group: the decision is group-wide and cannot be made per sample."""
    r1, r2 = reads
    args = _args(
        ["-1", r1, "-2", r2, "-o", str(tmp_path / "out"), "--filter-reads", "-t", "8", "-m", "64"]
    )
    seen = _dry_filter(monkeypatch)
    out1, out2 = assembly._filter_reads(args, None, str(tmp_path / "flt"), None)
    cmd = seen["cmd"]
    assert cmd.count("--in ") == 1
    assert "%s,%s" % (r1, r2) in cmd
    assert "--target 20" in cmd and "--k 20" in cmd
    assert "--alpha" not in cmd and "--redundant-quantile" not in cmd
    assert out1.endswith("filtered_1.fastq.gz") and out2.endswith("filtered_2.fastq.gz")


def test_the_pair_reaches_mw2norm_as_a_flag_and_a_value(tmp_path, reads, monkeypatch):
    """`command.run` splits the string with shlex, and mw2norm matches argv entry by entry.

    The flag and its value were substituted as one field, which fill_command quoted into a single
    shell word, so mw2norm saw "--in r1,r2" as one unknown argument and exited before reading a
    byte. Asserted on the argv, since the command string looks right either way.
    """
    r1, r2 = reads
    args = _args(["-1", r1, "-2", r2, "-o", str(tmp_path / "out"), "--filter-reads", "-m", "64"])
    seen = _dry_filter(monkeypatch)
    assembly._filter_reads(args, None, str(tmp_path / "flt"), None)
    argv = shlex.split(seen["cmd"])
    assert argv[0] == "mw2norm"
    assert argv[1] == "--in"
    assert argv[2] == "%s,%s" % (r1, r2)
    # Every other flag is its own entry too, with its value next to it.
    for flag in ("--out-1", "--out-2", "--k", "--target", "--per-sample-cap", "--memory-gb"):
        assert flag in argv
        assert not argv[argv.index(flag) + 1].startswith("--")


def test_a_path_with_a_space_still_arrives_as_one_argument(tmp_path, monkeypatch):
    r1 = tmp_path / "a sample_1.fastq"
    r2 = tmp_path / "a sample_2.fastq"
    for path in (r1, r2):
        path.write_text("@a\nACGT\n+\nIIII\n")
    args = _args(
        ["-1", str(r1), "-2", str(r2), "-o", str(tmp_path / "out"), "--filter-reads", "-m", "64"]
    )
    seen = _dry_filter(monkeypatch)
    assembly._filter_reads(args, None, str(tmp_path / "flt"), None)
    argv = shlex.split(seen["cmd"])
    assert argv[argv.index("--in") + 1] == "%s,%s" % (r1, r2)


def test_the_sketch_budget_follows_the_run_when_not_given(tmp_path, reads, monkeypatch):
    r1, r2 = reads
    args = _args(["-1", r1, "-2", r2, "-o", str(tmp_path / "out"), "--filter-reads", "-m", "96"])
    seen = _dry_filter(monkeypatch)
    assembly._filter_reads(args, None, str(tmp_path / "flt"), None)
    assert "--memory-gb 96" in seen["cmd"]


def test_the_filtered_pair_goes_under_the_output_directory(tmp_path, reads, monkeypatch):
    r1, r2 = reads
    out = tmp_path / "asm"
    args = _args(["-1", r1, "-2", r2, "-o", str(out), "--filter-reads"])
    seen = _dry_filter(monkeypatch)
    o1, o2 = assembly._filter_reads(args, None, str(out / assembly.FILTERED_READS_DIR), None)
    assert seen["cmd"]
    for path in (o1, o2):
        assert os.path.commonpath([str(out), path]) == str(out)


def test_a_missing_mw2norm_is_named_rather_than_left_to_the_shell(tmp_path, reads, monkeypatch):
    """mw2norm is in no default MetaWrap2 env, so the one failure every user can hit must say so."""
    r1, r2 = reads
    out = tmp_path / "asm"
    args = _args(["-1", r1, "-2", r2, "-o", str(out), "--filter-reads"])
    monkeypatch.setattr(readfilter.shutil, "which", lambda name: None)
    monkeypatch.setattr(readfilter, "conda_env_exists", lambda env: False)
    said = []
    monkeypatch.setattr(
        readfilter, "error", lambda msg: said.append(msg) or (_ for _ in ()).throw(SystemExit(1))
    )
    with pytest.raises(SystemExit):
        assembly._filter_reads(args, None, str(out / "filtered_reads"), None)
    assert "mw2norm" in said[0]
    assert "install-env" in said[0]
    # The assembly can still be made without the filter, and the message says how.
    assert "--no-filter-reads" in said[0]


def test_a_dry_run_does_not_need_mw2norm_installed(tmp_path, reads, monkeypatch):
    """A printed plan has to stay printable on a machine that does not have the filter."""
    r1, r2 = reads
    out = tmp_path / "asm"
    args = _args(["-1", r1, "-2", r2, "-o", str(out), "--filter-reads"])
    monkeypatch.setattr(readfilter.shutil, "which", lambda name: None)
    monkeypatch.setattr(readfilter, "conda_env_exists", lambda env: False)
    _dry_filter(monkeypatch)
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


# --- the filtered reads go to the assembler and nowhere else ---------------------------------

#: A MEGAHIT contig long enough to pass the module's 1 kb length filter, in MEGAHIT's header
#: layout (the formatting step parses ``len=``/``multi=``).
MEGAHIT_CONTIG = ">k59_0 flag=1 multi=5.0000 len=2000\n%s\n" % ("ACGT" * 500)


def _assemble_with_the_filter(tmp_path, monkeypatch, reads):
    """Run the module end to end with mw2norm, MEGAHIT and QUAST faked. Returns the commands."""
    r1, r2 = reads
    out = str(tmp_path / "asm")
    calls = []

    def fake_filter(cmd, **kwargs):
        calls.append(cmd)
        argv = shlex.split(cmd)
        for flag in ("--out-1", "--out-2"):
            with gzip.open(argv[argv.index(flag) + 1], "wt") as fh:
                fh.write("@a\nACGT\n+\nIIII\n")
        with open(argv[argv.index("--stats") + 1], "w") as fh:
            fh.write('{"pairs_in": 10, "pairs_kept": 4}')
        return 0

    def fake_run(cmd, env=None, tool=None, **kwargs):
        calls.append(cmd)
        argv = shlex.split(cmd) if isinstance(cmd, str) else list(cmd)
        target = argv[argv.index("-o") + 1]
        os.makedirs(target, exist_ok=True)
        if tool == "megahit":
            with open(os.path.join(target, "final.contigs.fa"), "w") as fh:
                fh.write(MEGAHIT_CONTIG)
        elif tool == "quast":
            with open(os.path.join(target, "report.html"), "w") as fh:
                fh.write("<html></html>\n")
        return 0

    monkeypatch.setenv("METAWRAP2_HISTORY", str(tmp_path / "history.jsonl"))
    monkeypatch.setattr(readfilter, "run", fake_filter)
    monkeypatch.setattr(
        readfilter.shutil,
        "which",
        lambda name: "/usr/local/bin/mw2norm" if name == readfilter.TOOL else None,
    )
    monkeypatch.setattr(assembly, "run", fake_run)
    monkeypatch.setattr(assembly, "env_for", lambda module, settings: None)
    assert (
        assembly.main(["-1", r1, "-2", r2, "-o", out, "--filter-reads", "-t", "2", "-m", "8"]) == 0
    )
    return out, calls


def test_the_assembler_reads_the_filtered_pair(tmp_path, reads, monkeypatch):
    out, calls = _assemble_with_the_filter(tmp_path, monkeypatch, reads)
    filtered = os.path.join(out, assembly.FILTERED_READS_DIR, readfilter.OUT_1)
    megahit = next(cmd for cmd in calls if cmd.startswith("megahit "))
    assert filtered in shlex.split(megahit)


def test_the_run_record_keeps_the_raw_read_paths(tmp_path, reads, monkeypatch):
    """What a later step reads back. The filtered pair is not in the record at all.

    `coverage` and the binners align the reads the run says it was given, so a module that
    recorded its own thinned copy would hand them the signal the filter removed.
    """
    r1, r2 = reads
    out, _calls = _assemble_with_the_filter(tmp_path, monkeypatch, (r1, r2))
    with open(os.path.join(out, "run_config.json")) as handle:
        record = json.load(handle)
    assert record["parameters"]["reads_1"] == r1
    assert record["parameters"]["reads_2"] == r2
    assert record["inputs"] == [r1, r2]
    assert assembly.FILTERED_READS_DIR not in json.dumps(record["inputs"])


FILTERING_SHEET = """
[settings]
coassemble = false

[modules]
assembly = "--filter-reads"

[[samples]]
name = "A"
r1 = "raw/A_1.fastq.gz"
r2 = "raw/A_2.fastq.gz"

[[samples]]
name = "B"
r1 = "raw/B_1.fastq.gz"
r2 = "raw/B_2.fastq.gz"
"""


def _filtering_study(tmp_path, coassemble=False):
    sheet = tmp_path / "samples.toml"
    sheet.write_text(
        FILTERING_SHEET.replace(
            "coassemble = false", "coassemble = %s" % ("true" if coassemble else "false")
        )
    )
    study = driver.load_sheet(str(sheet))
    driver.resolve_steps(study)
    layout = driver.Layout(str(tmp_path / "study"))
    return study, layout, driver.plan_steps(study, layout)


def test_an_end_to_end_driver_asks_for_the_filter_only_where_the_reads_are_paired():
    """What `run` and `cohort` add to an assembly step.

    The filter reads a pair and writes a pair, so a single-end or interleaved assembly gets
    nothing and is never refused for a flag it did not ask for.
    """
    assert readfilter.assembly_step_flags(True) == ["--filter-reads"]
    assert readfilter.assembly_step_flags(False) == []


def test_a_study_that_filters_gives_the_flag_to_the_assembly_step_only(tmp_path):
    """The filter is an option of one step, not a step of its own, so nothing else can read it."""
    study, _layout, steps = _filtering_study(tmp_path)
    for step in steps:
        assert ("--filter-reads" in step.argv) == (step.module == "assembly"), step.name
    assert [s.name for s in steps if s.module == "assembly"] == ["assembly:A", "assembly:B"]
    assert study.extra("assembly") == ["--filter-reads"]


@pytest.mark.parametrize("coassemble", [False, True])
def test_every_other_step_still_reads_the_raw_reads(tmp_path, coassemble):
    """Thinning flattens the depth signal the binners separate genomes by.

    Every read file in the plan is one `read_qc` wrote or one the sheet named, never the pair
    `assembly` writes under its own output directory for the assemblers.
    """
    _study, layout, steps = _filtering_study(tmp_path, coassemble=coassemble)
    raw = [layout.clean_reads, "raw/"]
    read_steps = set()
    for step in steps:
        for token in list(step.argv) + list(step.inputs):
            if not token.endswith((".fastq", ".fastq.gz")):
                continue
            assert any(token.startswith(prefix) for prefix in raw), (step.name, token)
            read_steps.add(step.module)
    # The rule is only worth asserting if the plan has steps that align reads after the assembly.
    assert {"coverage", "quant_bins"} & read_steps or "binning" in read_steps


# --- --resume with other filter settings ------------------------------------------------------


def _assembly_runs(tmp_path, monkeypatch, reads):
    """A runner for `assembly` with mw2norm, MEGAHIT and QUAST faked; it returns the commands."""
    r1, r2 = reads
    out = str(tmp_path / "asm")

    def fake_filter(cmd, **kwargs):
        argv = shlex.split(cmd)
        for flag in ("--out-1", "--out-2"):
            with gzip.open(argv[argv.index(flag) + 1], "wt") as fh:
                fh.write("@a\nACGT\n+\nIIII\n")
        with open(argv[argv.index("--stats") + 1], "w") as fh:
            fh.write('{"pairs_in": 10, "pairs_kept": 4}')
        calls.append(cmd)
        return 0

    def fake_run(cmd, env=None, tool=None, **kwargs):
        argv = shlex.split(cmd) if isinstance(cmd, str) else list(cmd)
        target = argv[argv.index("-o") + 1]
        os.makedirs(target, exist_ok=True)
        if tool == "megahit":
            with open(os.path.join(target, "final.contigs.fa"), "w") as fh:
                fh.write(MEGAHIT_CONTIG)
        elif tool == "quast":
            with open(os.path.join(target, "report.html"), "w") as fh:
                fh.write("<html></html>\n")
        calls.append(cmd)
        return 0

    calls = []
    monkeypatch.setenv("METAWRAP2_HISTORY", str(tmp_path / "history.jsonl"))
    monkeypatch.setattr(readfilter, "run", fake_filter)
    monkeypatch.setattr(
        readfilter.shutil,
        "which",
        lambda name: "/usr/local/bin/mw2norm" if name == readfilter.TOOL else None,
    )
    monkeypatch.setattr(assembly, "run", fake_run)
    monkeypatch.setattr(assembly, "env_for", lambda module, settings: None)

    def assemble(*extra, resume=False):
        del calls[:]
        command.runner.configure(resume=resume)
        argv = ["-1", r1, "-2", r2, "-o", out, "-t", "2", "-m", "8", *extra]
        assert assembly.main(argv) == 0
        return [cmd.split()[0] for cmd in calls]

    return assemble


def test_a_resume_with_another_filter_target_assembles_again(tmp_path, reads, monkeypatch):
    assemble = _assembly_runs(tmp_path, monkeypatch, reads)
    assemble("--filter-reads", "--filter-target", "20")
    tools = assemble("--filter-reads", "--filter-target", "10", resume=True)
    assert "megahit" in tools and "quast" in tools


def test_a_resume_that_adds_or_drops_the_filter_assembles_again(tmp_path, reads, monkeypatch):
    assemble = _assembly_runs(tmp_path, monkeypatch, reads)
    assemble()
    assert "megahit" in assemble("--filter-reads", resume=True)
    assert "megahit" in assemble(resume=True)


def test_a_resume_with_the_same_settings_keeps_the_assembly(tmp_path, reads, monkeypatch):
    assemble = _assembly_runs(tmp_path, monkeypatch, reads)
    assemble("--filter-reads")
    assert assemble("--filter-reads", resume=True) == []


def test_a_finished_megahit_directory_is_cleared_before_assembling_other_reads(
    tmp_path, reads, monkeypatch
):
    """Left in place, it would send MEGAHIT into continue mode and return the old contigs."""
    assemble = _assembly_runs(tmp_path, monkeypatch, reads)
    assemble("--filter-reads")
    stale = tmp_path / "asm" / "megahit" / "options.json"
    stale.write_text("{}")
    assemble("--filter-reads", "--filter-k", "25", resume=True)
    assert not stale.exists()
