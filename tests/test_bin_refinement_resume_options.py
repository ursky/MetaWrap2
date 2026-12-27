"""bin_refinement --resume with selection options other than the ones the run finished with.

The stage markers recorded no options, so a resume at new -c/-x skipped consolidation and the final
layout, found no ``metawrap_<c>_<x>_bins``, skipped GUNC as "no final bins" and exited 0. CheckM is
faked as in test_bin_refinement_rerun, with scores derived from each bin's contigs.
"""

from __future__ import annotations

import hashlib
import os

import pytest

from metawrap2 import checkm as checkm_mod
from metawrap2 import command
from metawrap2.constants import BIN_EXTENSION
from metawrap2.io.seqio import contig_id, iter_fasta
from metawrap2.modules import _common, bin_refinement

CONTIGS = {"c%02d" % i: ("ACGT" * (50000 + i * 2500)) for i in range(1, 13)}
BIN_SETS = {
    "A": {
        "bin.1": ["c01", "c02", "c03", "c04"],
        "bin.2": ["c05", "c06", "c07", "c08"],
        "bin.3": ["c09", "c10", "c11", "c12"],
    },
    "B": {
        "bin.1": ["c01", "c02", "c03", "c04"],
        "bin.2": ["c05", "c06", "c07", "c08", "c09", "c10"],
        "bin.3": ["c11", "c12"],
    },
}


def _fake_run_checkm(bins_dir, **kwargs):
    rows = []
    for name in sorted(os.listdir(bins_dir)):
        if not name.endswith(BIN_EXTENSION):
            continue
        path = os.path.join(bins_dir, name)
        contigs = sorted(contig_id(h) for h, _ in iter_fasta(path))
        digest = hashlib.sha256("|".join(contigs).encode()).digest()
        rows.append(
            [
                os.path.splitext(name)[0],
                str(round(55.0 + (digest[0] / 255.0) * 45.0, 2))[:5],
                str(round((digest[1] / 255.0) * 9.0, 3))[:5],
                "0.500",
                "Bacteria",
                str(1000 + digest[2] * 37),
                str(sum(len(s) for _, s in iter_fasta(path))),
            ]
        )
    stats_path = bins_dir + checkm_mod.STATS_SUFFIX
    checkm_mod.write_stats(rows, stats_path)
    return stats_path


@pytest.fixture(autouse=True)
def fake_checkm(monkeypatch):
    monkeypatch.setattr(bin_refinement._checkm, "run_checkm", _fake_run_checkm)
    monkeypatch.setattr(checkm_mod, "run_checkm", _fake_run_checkm)
    monkeypatch.setattr(_common, "_require_env_manager", lambda env: None)


def _inputs(tmp_path):
    dirs = []
    for letter, bins in BIN_SETS.items():
        directory = tmp_path / ("binner_%s" % letter)
        directory.mkdir(exist_ok=True)
        for bin_name, contigs in bins.items():
            with open(directory / ("%s.fa" % bin_name), "w") as fh:
                fh.writelines(">%s\n%s\n" % (c, CONTIGS[c]) for c in contigs)
        dirs.append(str(directory))
    return dirs


def _run(tmp_path, *options, resume=False):
    out = tmp_path / "refined"
    argv = ["-o", str(out), "-t", "1", "-m", "8", "--skip-gunc", "-b", ",".join(_inputs(tmp_path))]
    command.set_resume(resume)
    try:
        assert bin_refinement.main(argv + list(options)) == 0
    finally:
        command.set_resume(False)
    return str(out)


def _final(out, c, x):
    final = os.path.join(out, "metawrap_%d_%d_bins" % (c, x))
    assert os.path.isdir(final), "%s was not written" % final
    return sorted(f for f in os.listdir(final) if f.endswith(BIN_EXTENSION))


def test_a_resume_at_new_thresholds_writes_the_new_final_set(tmp_path):
    out = _run(tmp_path, "-c", "50", "-x", "10")
    _final(out, 50, 10)
    _run(tmp_path, "-c", "60", "-x", "5", resume=True)
    _final(out, 60, 5)
    assert not os.path.isdir(os.path.join(out, "metawrap_50_10_bins")), "the old set is removed"


def test_a_resume_with_a_new_selection_option_selects_again(tmp_path, capsys):
    out = _run(tmp_path, "-c", "50", "-x", "10")
    first = _final(out, 50, 10)
    capsys.readouterr()
    _run(tmp_path, "-c", "50", "-x", "10", "--min-bin-length", "1", resume=True)
    assert "selecting the final bins again" in capsys.readouterr().out
    assert _final(out, 50, 10) == first


def test_a_resume_with_the_same_options_skips_the_finished_stages(tmp_path, capsys):
    out = _run(tmp_path, "-c", "50", "-x", "10")
    capsys.readouterr()
    _run(tmp_path, "-c", "50", "-x", "10", resume=True)
    text = capsys.readouterr().out
    assert "skipping final output layout (already done; --resume)" in text
    assert "selecting the final bins again" not in text
    _final(out, 50, 10)


def test_a_finished_run_recorded_without_options_is_reselected_when_its_set_is_missing(tmp_path):
    """A marker from before stages kept options matches anything, so the missing set decides."""
    out = _run(tmp_path, "-c", "50", "-x", "10")
    steps = os.path.join(out, ".metawrap2", "steps")
    for name in os.listdir(steps):
        with open(os.path.join(steps, name), "w") as fh:
            fh.write('{"dry_run": false, "status": "done"}\n')
    _run(tmp_path, "-c", "70", "-x", "5", resume=True)
    _final(out, 70, 5)


def test_a_resume_after_a_stop_part_way_through_the_final_layout_finishes(tmp_path, capsys):
    """finalize moves the working sets into work_files before it writes the final set, the input
    copies and the contig tables. A run stopped in between (a scheduler time limit) left out/binsO
    missing, so every later --resume stopped with "Consolidation produced no bins"."""
    from metawrap2.checkpoint import Checkpoint

    out = _run(tmp_path, "-c", "50", "-x", "10")
    first = _final(out, 50, 10)
    # The state of a run stopped while it restored the input copies: finalize not marked done,
    # the working sets in work_files, the final set written, one input copy half written.
    ckpt = Checkpoint(out, resume=True)
    ckpt.clear("finalize")
    ckpt.clear("gunc")
    copy = os.path.join(out, "binner_A")
    assert os.path.isdir(copy)
    for name in sorted(os.listdir(copy))[1:]:
        os.remove(os.path.join(copy, name))
    assert not os.path.isdir(os.path.join(out, "binsO"))
    capsys.readouterr()

    _run(tmp_path, "-c", "50", "-x", "10", resume=True)
    assert "laying out the final bins again" in capsys.readouterr().out
    assert _final(out, 50, 10) == first
    assert sorted(f for f in os.listdir(copy) if f.endswith(BIN_EXTENSION)) == [
        "bin.1" + BIN_EXTENSION,
        "bin.2" + BIN_EXTENSION,
        "bin.3" + BIN_EXTENSION,
    ]


def test_the_interrupted_layout_check(tmp_path):
    out = _run(tmp_path, "-c", "50", "-x", "10")
    assert not bin_refinement.layout_was_interrupted(str(tmp_path / "missing"))
    assert bin_refinement.layout_was_interrupted(out), "a finished layout has its sets moved"
