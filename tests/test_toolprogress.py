"""Stage progress for MEGAHIT and SPAdes, per-item totals, and progress through the runner.

The MEGAHIT and SPAdes logs in ``fixtures/toolprogress`` follow the output of MEGAHIT 1.2.9 and
SPAdes 4.3 (the versions in the ``reads`` environment lock), with paths replaced and long tool
sections cut.
"""

from __future__ import annotations

import os
import stat
import sys
from types import SimpleNamespace
from typing import ClassVar, List

import pytest

from metawrap2 import command, logfilter, progress, toolprogress
from metawrap2.modules import _common, assembly, kraken2

FIXTURES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fixtures", "toolprogress")
SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src")


def _lines(name: str) -> List[str]:
    with open(os.path.join(FIXTURES, name)) as handle:
        return handle.readlines()


class Recorder(progress._LineReporter):
    """A line reporter that keeps every instance and the counts it was given."""

    made: ClassVar[list] = []

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.updates: List[float] = []
        self.totals: List[float] = [self.total] if self.total else []
        Recorder.made.append(self)

    def update(self, n: float = 1) -> None:
        self.updates.append(n)
        super().update(n)

    def set_total(self, total) -> None:
        self.totals.append(total)
        super().set_total(total)


@pytest.fixture
def lines_mode(monkeypatch):
    """Progress on in plain-line mode with no delay, reporters recorded."""
    Recorder.made = []
    monkeypatch.setattr(progress, "mode", lambda: "lines")
    monkeypatch.setattr(progress, "DELAY_SECONDS", 0.0)
    monkeypatch.setattr(progress, "_LineReporter", Recorder)
    yield Recorder.made
    assert progress._active is None


# --- MEGAHIT -----------------------------------------------------------------------------------


def test_megahit_counts_the_ladder_it_executes():
    """The requested ladder went to k=141; MEGAHIT cut it at 119 for 101 bp reads."""
    log = toolprogress.MegahitLog()
    progress_seen = []
    for line in _lines("megahit.log"):
        log.feed(line)
        if log.stages.planned:
            progress_seen.append(log.stages.done)
    assert log.ladder == [21, 29, 39, 59, 79, 99, 119]
    # k-mer counting, seven k, final contigs.
    assert log.stages.total == 9
    assert "k=141" not in log.stages.names
    assert progress_seen[0] == 0
    assert sorted(progress_seen) == progress_seen
    assert sorted(set(progress_seen)) == list(range(10))
    assert log.stages.complete and log.stages.done == 9


def test_megahit_drops_ks_above_a_later_k_max_reset():
    log = toolprogress.MegahitLog()
    log.feed("2026-11-02 09:14:41 - k list: 21,29,39,59,79,99,119,141 \n")
    assert log.stages.total == 10
    log.feed("2026-11-02 09:14:41 - k-max reset to: 99 \n")
    assert log.ladder[-1] == 141
    assert log.stages.total == 8
    assert "k=119" not in log.stages.names


def test_megahit_continue_counts_only_the_remaining_steps():
    log = toolprogress.MegahitLog()
    for line in _lines("megahit_continue.log"):
        log.feed(line)
        if "k = 79" in line and "Assemble" in line:
            # k-mer counting and k=21..59 were done by the earlier attempt.
            assert log.stages.total == 4
            assert log.stages.done == 0
    assert log.stages.done == log.stages.total == 4


def test_megahit_log_without_a_ladder_shows_nothing():
    log = toolprogress.MegahitLog()
    for line in _lines("megahit.log"):
        if "k list" not in line:
            log.feed(line)
    assert log.stages.total is None


# --- SPAdes ------------------------------------------------------------------------------------


def _spades_dir(tmp_path, yaml: bool = True) -> str:
    out = tmp_path / "metaspades"
    out.mkdir(parents=True)
    if yaml:
        with open(os.path.join(FIXTURES, "run_spades.yaml")) as source:
            (out / toolprogress.SPADES_PLAN_FILE).write_text(source.read())
    return str(out)


@pytest.mark.parametrize("yaml", [True, False], ids=["run_spades.yaml", "header"])
def test_metaspades_counts_error_correction_and_each_k(tmp_path, yaml):
    log = toolprogress.SpadesLog(_spades_dir(tmp_path, yaml))
    at = {}
    for line in _lines("spades.log"):
        log.feed(line)
        found = toolprogress._SPADES_STAGE.match(line)
        if found:
            at.setdefault(found.group("name"), log.stages.done)
    assert log.stages.total == 4
    assert at["Read error correction"] == 0
    assert at["K21"] == 1
    assert at["K33"] == 2
    assert at["K55"] == 3
    assert log.stages.complete and log.stages.done == 4


def test_spades_plan_merges_repeated_and_mismatch_stages():
    text = "".join(
        "- STAGE: %s\n  short_name: x\n" % name
        for name in (
            "Before start",
            "Read error correction",
            "Read error correction",
            "K21",
            "K33",
            "Mismatch correction contigs",
            "Mismatch correction scaffolds",
            "Terminate",
        )
    )
    names = toolprogress.spades_plan_from_yaml(text)
    assert names == [
        "Before start",
        "Read error correction",
        "K21",
        "K33",
        "Mismatch correction",
        "Terminate",
    ]
    weights = toolprogress.spades_weights(names)
    assert [n for n in names if weights[n]] == names[1:5]


def test_spades_restart_counts_from_the_stage_it_resumes_at(tmp_path):
    log = toolprogress.SpadesLog(_spades_dir(tmp_path))
    log.feed("======= SPAdes pipeline started. Log can be found here: spades.log\n")
    log.feed("===== K33 started. \n")
    assert log.stages.total == 2
    assert log.stages.done == 0
    log.feed("===== K55 started. \n")
    assert log.stages.done == 1


def test_spades_with_automatic_k_and_no_plan_shows_nothing(tmp_path):
    log = toolprogress.SpadesLog(_spades_dir(tmp_path, yaml=False))
    for line in (
        "Assembly parameters:\n",
        "  k: automatic selection based on read length\n",
        "======= SPAdes pipeline started. Log can be found here: spades.log\n",
        "===== K21 started. \n",
        "===== K33 started. \n",
    ):
        log.feed(line)
    assert log.stages.total is None


# --- the counter, through the runner -------------------------------------------------------------


def _fake_tool(tmp_path, name: str, log: str, stream: str = "stderr") -> str:
    """An executable that prints *log* on *stream*, line by line."""
    script = tmp_path / name
    script.write_text(
        "#!%s\nimport sys\nout = sys.%s\nfor line in open(%r):\n    out.write(line)\n"
        "    out.flush()\n" % (sys.executable, stream, os.path.join(FIXTURES, log))
    )
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    return str(script)


def test_megahit_stage_counter_follows_the_tool_output(tmp_path, lines_mode, capfd):
    tool = _fake_tool(tmp_path, "megahit", "megahit.log")
    with toolprogress.megahit("assembly: MEGAHIT"):
        command.runner.run([tool], tool="megahit")
    (reporter,) = lines_mode
    assert reporter.desc == "assembly: MEGAHIT"
    assert reporter.total == 9 and reporter.n == 9
    err = capfd.readouterr().err
    assert "assembly: MEGAHIT done, 9 steps in" in err
    assert "(4 of 9 steps)" in err


def test_spades_stage_counter_reads_the_plan_and_stdout(tmp_path, lines_mode, capfd):
    out = _spades_dir(tmp_path)
    tool = _fake_tool(tmp_path, "metaspades.py", "spades.log", stream="stdout")
    with toolprogress.spades(out, "assembly: metaSPAdes"):
        command.runner.run([tool], tool="metaspades.py")
    (reporter,) = lines_mode
    assert reporter.total == 4 and reporter.n == 4
    assert "assembly: metaSPAdes done, 4 stages in" in capfd.readouterr().err


def test_an_unparseable_log_shows_no_bar_and_the_tool_still_runs(tmp_path, lines_mode, capfd):
    script = tmp_path / "megahit"
    script.write_text("#!/bin/sh\necho 'something else entirely' >&2\n")
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    with toolprogress.megahit("assembly: MEGAHIT"):
        assert command.runner.run([str(script)], tool="megahit") == 0
    assert lines_mode == []
    assert "something else entirely" in capfd.readouterr().err


def test_a_failing_parser_never_fails_the_command(tmp_path, lines_mode, monkeypatch):
    def boom(self, line):
        raise RuntimeError("parser bug")

    monkeypatch.setattr(toolprogress.MegahitLog, "feed", boom)
    tool = _fake_tool(tmp_path, "megahit", "megahit.log")
    with toolprogress.megahit("assembly: MEGAHIT"):
        assert command.runner.run([tool], tool="megahit") == 0


def test_an_observer_error_leaves_the_output_intact(tmp_path, capfd):
    def boom(line):
        raise ValueError("observer bug")

    tool = _fake_tool(tmp_path, "megahit", "megahit.log")
    with command.observe_lines(boom):
        assert command.runner.run([tool], tool="megahit") == 0
    assert "ALL DONE" in capfd.readouterr().err


def test_no_stage_counter_under_an_outer_bar(tmp_path, lines_mode):
    tool = _fake_tool(tmp_path, "metaspades.py", "spades.log", stream="stdout")
    for _bin in progress.bar(["bin.1", "bin.2"], desc="reassemble_bins: reassembling bins"):
        with toolprogress.spades(_spades_dir(tmp_path / _bin.replace(".", "_")), "SPAdes"):
            command.runner.run([tool], tool="spades.py")
    assert [r.desc for r in lines_mode] == ["reassemble_bins: reassembling bins"]


@pytest.fixture
def bindir(tmp_path, monkeypatch):
    path = tmp_path / "bin"
    path.mkdir()
    monkeypatch.setenv("PATH", "%s%s%s" % (path, os.pathsep, os.environ.get("PATH", "")))
    return path


def test_assembly_in_plain_line_mode_writes_no_carriage_returns(tmp_path, bindir, monkeypatch):
    """A MEGAHIT run with stderr in a log file, as under a scheduler or nohup."""
    script = bindir / "megahit"
    script.write_text(
        "#!%s\nimport os, sys\nout = sys.argv[sys.argv.index('-o') + 1]\n"
        "for line in open(%r):\n    sys.stderr.write(line)\n    sys.stderr.flush()\n"
        "os.makedirs(out, exist_ok=True)\n"
        "open(os.path.join(out, 'final.contigs.fa'), 'w').write('>k119_1\\nACGT\\n')\n"
        % (sys.executable, os.path.join(FIXTURES, "megahit.log"))
    )
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    monkeypatch.delenv(progress.ENV_VAR, raising=False)
    monkeypatch.setattr(progress, "DELAY_SECONDS", 0.0)
    monkeypatch.setattr(assembly, "warn_if_memory_unavailable", lambda _gb: None)
    out = tmp_path / "out"
    out.mkdir()
    args = SimpleNamespace(
        memory=4,
        output=str(out),
        reads_1="r_1.fastq",
        reads_2="r_2.fastq",
        threads=2,
        megahit_args=None,
    )
    log_path = tmp_path / "run.log"
    with open(log_path, "w") as log:
        monkeypatch.setattr(sys, "stderr", log)
        assert progress.mode() == "lines"
        assembly._run_megahit(args, None, str(out / "megahit"), str(out / "spades"), False, None)
    text = log_path.read_text()
    assert "\r" not in text
    lines = text.splitlines()
    # The tool's own lines, unchanged, and the counter's lines between them.
    assert any(line.endswith("k list: 21,29,39,59,79,99,119 ") for line in lines)
    counted = [line for line in lines if line.startswith("assembly: MEGAHIT")]
    assert counted[-1].startswith("assembly: MEGAHIT done, 9 steps in")
    assert all(progress.is_progress_line(line) for line in counted)
    assert any("ETA" in line for line in counted)


# --- child scripts -------------------------------------------------------------------------------


def test_child_progress_env(monkeypatch):
    monkeypatch.setattr(progress, "mode", lambda: "off")
    assert command.child_progress_env() == {}
    assert command.CommandRunner(databases={})._child_env(False) is None
    monkeypatch.setattr(progress, "mode", lambda: "lines")
    assert command.child_progress_env() == {"METAWRAP2_PROGRESS": "1"}
    child = command.CommandRunner(databases={})._child_env(False)
    assert child is not None and child["METAWRAP2_PROGRESS"] == "1"
    with progress.counter("outer", total=5) as outer:
        assert outer.active
        # An outer bar is running, so the child stays silent.
        assert command.child_progress_env() == {"METAWRAP2_PROGRESS": "0"}


def test_child_progress_lines_reach_the_screen_uncollapsed(tmp_path, monkeypatch, capfd):
    """A MetaWrap2 script's progress lines through the runner's pipe and log filter."""
    monkeypatch.setattr(progress, "mode", lambda: "lines")
    child = (
        "import sys; sys.path.insert(0, %r)\n"
        "from metawrap2 import progress\n"
        "progress.DELAY_SECONDS = 0\n"
        "progress.LINE_STEP_PERCENT = 1\n"
        "for _ in progress.bar(range(200), desc='reassemble_bins: recruiting reads', "
        "unit=' pair'):\n"
        "    pass\n" % SRC
    )
    log = tmp_path / "run.stderr"
    runner = command.CommandRunner(databases={}, run_stderr_path=str(log))
    assert runner.run([sys.executable, "-c", child], tool="filter") == 0
    err = capfd.readouterr().err
    shown = [line for line in err.splitlines() if line.startswith("reassemble_bins:")]
    # Far over the filter's 20 verbatim repeats, and none rewritten as a collapsed line.
    assert len(shown) >= 50
    assert all(progress.is_progress_line(line) for line in shown)
    assert "[metawrap2]" not in err
    assert shown[-1].startswith("reassemble_bins: recruiting reads done, 200 pairs in")
    assert "\r" not in err
    assert len(
        [x for x in log.read_text().splitlines() if x.startswith("reassemble_bins:")]
    ) == len(shown)


def test_log_filter_passes_progress_lines_and_still_collapses_tool_noise():
    filt = logfilter.LogFilter()
    passed = [
        filt.feed("binning: depth table %d%% (%d of 100 genomes), ETA 3 min\n" % (i, i))
        for i in range(1, 100)
    ]
    assert all(line is not None and not line.startswith("[metawrap2]") for line in passed)
    noise = [filt.feed("pass %d: searching...%d%%\n" % (i, i)) for i in range(100)]
    assert sum(1 for line in noise if line is None) > 50


# --- per-item totals ---------------------------------------------------------------------------


def test_alignment_progress_is_in_read_bytes_without_finished_samples(
    tmp_path, lines_mode, monkeypatch
):
    reads = []
    for sample, size in (("a", 3000), ("b", 5000), ("c", 2000)):
        for mate in (1, 2):
            path = tmp_path / ("%s_%d.fastq" % (sample, mate))
            path.write_text("@r\n" + "A" * (size - 8) + "\n+\n")
            reads.append(str(path))
    out = tmp_path / "work"
    out.mkdir()
    # Sample b is already aligned, so it is left out of the total.
    (out / "b.bam").write_text("bam")
    (out / ("b.bam" + _common.BAM_MARKER)).write_text("done\n")
    ran = []
    monkeypatch.setattr(_common, "_build_or_reuse_index", lambda *a, **k: None)
    monkeypatch.setattr(_common, "run", lambda argv, **kw: ran.append(argv) or 0)
    bams = _common.align_read_sets(
        str(tmp_path / "ref.fa"),
        reads,
        str(out),
        aligner="bwa",
        threads=2,
        desc="binning: aligning reads",
    )
    assert [os.path.basename(b) for b in bams] == ["a.bam", "b.bam", "c.bam"]
    assert len(ran) == 2
    (reporter,) = lines_mode
    sizes = {
        s: sum(os.path.getsize(p) for p in reads if os.path.basename(p)[0] == s) for s in "abc"
    }
    assert reporter.desc == "binning: aligning reads"
    assert reporter.unit == "B"
    assert reporter.totals[0] == sum(sizes.values())
    assert reporter.total == sizes["a"] + sizes["c"]
    assert reporter.n == reporter.total


def test_kraken2_progress_is_in_input_bytes(tmp_path, lines_mode, monkeypatch):
    seqs = []
    for sample in ("s1", "s2"):
        for mate in (1, 2):
            path = tmp_path / ("%s_%d.fastq" % (sample, mate))
            path.write_text("@r\nACGT\n+\nIIII\n" * (10 if sample == "s1" else 30))
            seqs.append(str(path))
    out = tmp_path / "out"
    out.mkdir()
    # s1 was classified by an earlier run.
    (out / "s1.krak2").write_text("C\tr\t1\n")

    def fake_run(cmd, **_kw):
        target = cmd.split("--output ")[1].split()[0]
        with open(target, "w") as handle:
            handle.write("C\tr\t1\n")
        return 0

    monkeypatch.setattr(kraken2, "run", fake_run)
    args = SimpleNamespace(
        seqs=seqs, output=str(out), threads=2, subsample=None, no_preload=False, bracken=False
    )
    kraken2._run_kraken_on_inputs(args, None, "/db")
    (reporter,) = lines_mode
    s2 = os.path.getsize(seqs[2]) + os.path.getsize(seqs[3])
    assert reporter.desc == "kraken2: classifying"
    assert reporter.total == s2 == reporter.n


def test_a_single_item_loop_shows_no_bar(lines_mode):
    assert list(progress.bar(["only"], desc="genomes")) == ["only"]
    with progress.counter("sets", total=1) as count:
        assert not count.active
    assert lines_mode == []


def test_a_real_megahit_log_from_ci_walks_its_whole_ladder():
    """A log captured from a real MEGAHIT 1.2.9 run, with its timestamped lines, end to end.

    The other fixtures are written from MEGAHIT's documented output; this one is the tool's own,
    from the module smoke workflow, so the parser is held to the format MEGAHIT really prints.
    """
    import os

    from metawrap2 import toolprogress as tp

    parser = tp.MegahitLog()
    here = os.path.join(
        os.path.dirname(__file__), "fixtures", "toolprogress", "megahit_real_ci.log"
    )
    seen = []
    with open(here) as fh:
        for line in fh:
            parser.feed(line)
            stages = next((v for v in vars(parser).values() if isinstance(v, tp.Stages)), None)
            if stages is not None and stages.planned:
                done = stages.done() if callable(stages.done) else stages.done
                seen.append(done)
    total = stages.total() if callable(stages.total) else stages.total
    assert total == 10  # k-mer counting, eight k values up to 141, and the final merge
    assert seen == sorted(seen) and seen[-1] == total and stages.complete
