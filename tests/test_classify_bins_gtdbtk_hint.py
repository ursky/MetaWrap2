"""The hint printed when GTDB-Tk's classify_wf fails.

GTDB-Tk logs "Using GTDB-Tk reference data version ..." once it has found its data. A failure after
that line points at the environment, so the hint must not send the user to the database.
"""

from __future__ import annotations

import os
import types

import pytest

from metawrap2.command import ToolError
from metawrap2.modules import classify_bins as cb

LOADED = (
    "[18:27:43] INFO: GTDB-Tk v2.4.1\n"
    "[18:27:43] INFO: Using GTDB-Tk reference data version r226: /path/to/GTDBTK\n"
    "[18:27:43] ERROR: Uncontrolled exit resulting from an unexpected error.\n"
)
NOT_LOADED = (
    "[18:27:43] INFO: GTDB-Tk v2.4.1\n"
    "[18:27:43] ERROR: The GTDB-Tk reference data does not exist or is corrupted.\n"
)


def test_a_failure_after_the_data_loaded_points_at_the_environment(tmp_path):
    hint = cb._gtdbtk_hint(LOADED, str(tmp_path))
    assert "not a database problem" in hint
    assert "metawrap2 install-env gtdbtk --force" in hint
    assert "GTDBTK_DATA_PATH" not in hint


def test_a_failure_before_the_data_loaded_keeps_the_database_hint(tmp_path):
    assert cb._gtdbtk_hint(NOT_LOADED, str(tmp_path)) == cb.GTDBTK_DB_HINT
    assert "GTDBTK_DATA_PATH" in cb.GTDBTK_DB_HINT


def test_the_line_is_found_in_gtdbtks_own_log_when_the_tail_lost_it(tmp_path):
    """A long traceback pushes the reference-data line out of the 25-line error tail."""
    (tmp_path / "gtdbtk.log").write_text(LOADED)
    assert cb._gtdbtk_hint("Traceback ...\nValueError: x\n", str(tmp_path)) == cb.GTDBTK_ENV_HINT


def test_a_previous_runs_log_lines_are_ignored(tmp_path):
    """GTDB-Tk appends to gtdbtk.log, so only what this run wrote counts."""
    log = tmp_path / "gtdbtk.log"
    log.write_text(LOADED)
    offset = os.path.getsize(log)
    with open(log, "a") as fh:
        fh.write(NOT_LOADED)
    assert cb._gtdbtk_hint("", str(tmp_path), offset) == cb.GTDBTK_DB_HINT


def test_classify_with_gtdbtk_replaces_the_hint_on_the_raised_error(tmp_path, monkeypatch):
    monkeypatch.setattr(cb, "optional_env_for", lambda *a, **k: "metawrap2-gtdbtk")
    monkeypatch.setattr(cb, "announcement", lambda *a, **k: None)
    monkeypatch.setattr(cb, "comm", lambda *a, **k: None)

    def failing_run(cmd, **kw):
        assert kw["hint"] == cb.GTDBTK_DB_HINT
        raise ToolError(
            tool="gtdbtk", returncode=1, cmd=["gtdbtk"], log_tail=LOADED, hint=kw["hint"]
        )

    monkeypatch.setattr(cb, "run", failing_run)
    (tmp_path / "bins").mkdir()
    (tmp_path / "bins" / "bin_1.fasta").write_text(">c\nACGT\n")
    args = types.SimpleNamespace(
        bins=str(tmp_path / "bins"), output=str(tmp_path / "out"), threads=1
    )
    ckpt = types.SimpleNamespace(todo=lambda step: True, done=lambda step: None)
    with pytest.raises(ToolError) as caught:
        cb._classify_with_gtdbtk(args, {}, ckpt)
    assert caught.value.hint == cb.GTDBTK_ENV_HINT
    assert "not a database problem" in str(caught.value)


def test_gtdbtk_gets_every_bin_extension_and_not_the_unbinned_file(tmp_path, monkeypatch):
    """GTDB-Tk is given a --batchfile of the bins, so .fa/.fna/.fas bins are classified and
    unbinned.fasta is not. With `--genome_dir -x fasta` the .fa bin was skipped silently and the
    unbinned file was reported as a bin."""
    monkeypatch.setattr(cb, "optional_env_for", lambda *a, **k: "metawrap2-gtdbtk")
    monkeypatch.setattr(cb, "announcement", lambda *a, **k: None)
    monkeypatch.setattr(cb, "comm", lambda *a, **k: None)
    bins = tmp_path / "bins"
    bins.mkdir()
    for name in ("bin.1.fa", "bin_2.fasta", "bin_3.fna", "unbinned.fasta"):
        (bins / name).write_text(">c\nACGT\n")
    commands = []

    def fake_run(cmd, **kw):
        commands.append(cmd)
        classify = tmp_path / "out" / "gtdbtk_out" / "classify"
        classify.mkdir(parents=True)
        (classify / "gtdbtk.bac120.summary.tsv").write_text(
            "user_genome\tclassification\nbin.1\td__Bacteria\n"
        )
        return 0

    monkeypatch.setattr(cb, "run", fake_run)
    args = types.SimpleNamespace(bins=str(bins), output=str(tmp_path / "out"), threads=1)
    ckpt = types.SimpleNamespace(todo=lambda step: True, done=lambda step: None)
    cb._classify_with_gtdbtk(args, {}, ckpt)

    assert "--batchfile" in commands[0] and "--genome_dir" not in commands[0]
    batch = (tmp_path / "out" / cb.GTDBTK_BATCHFILE).read_text().splitlines()
    assert [line.split("\t")[1] for line in batch] == ["bin.1", "bin_2", "bin_3"]
    assert all(os.path.isfile(line.split("\t")[0]) for line in batch)
