"""Two budget and restart guards that were present in one module and missing in its neighbour.

metaSPAdes decides to restart from a leftover `spades.log`, and `binning` hands the aligner a
memory budget. Each had a correct implementation beside it (MEGAHIT's `megahit_restart`, and
`coverage`'s own `align_read_sets` call) and the second site did not have it.
"""

import os
import types

import pytest

from metawrap2 import command
from metawrap2.modules import assembly, binning


@pytest.fixture
def spades_args(tmp_path):
    """Arguments for `_run_metaspades` with a finished-looking previous attempt on disk."""
    out = tmp_path / "ASSEMBLY"
    spades_out = out / "metaspades"
    spades_out.mkdir(parents=True)
    (spades_out / "spades.log").write_text("the previous attempt's log\n")
    (tmp_path / "r1.fq").write_text("@r\nA\n+\nI\n")
    (tmp_path / "r2.fq").write_text("@r\nT\n+\nI\n")
    return types.SimpleNamespace(
        output=str(out),
        reads_1=str(tmp_path / "r1.fq"),
        reads_2=str(tmp_path / "r2.fq"),
        threads=4,
        memory=32,
        min_len=1000,
        metaspades_args=None,
    ), str(spades_out)


def _commands(monkeypatch, spades_out):
    """Record every command `run` is given, and write the output the module then insists on."""
    seen = []

    def fake_run(cmd, **kw):
        seen.append(cmd)
        os.makedirs(spades_out, exist_ok=True)
        with open(os.path.join(spades_out, "scaffolds.fasta"), "w") as fh:
            fh.write(">scaffold_1\nACGT\n")
        return 0

    monkeypatch.setattr(assembly, "run", fake_run)
    return seen


def test_a_leftover_log_restarts_the_assembly_when_force_was_not_asked_for(
    spades_args, monkeypatch
):
    args, spades_out = spades_args
    seen = _commands(monkeypatch, spades_out)
    monkeypatch.setattr(command.runner, "force", False)
    monkeypatch.setattr(assembly, "scratch_dir", lambda *a, **k: "/tmp/sp")

    assembly._run_metaspades(args, None, spades_out, {})

    assert seen and "--restart-from last" in seen[0]
    assert os.path.isfile(os.path.join(spades_out, "spades.log"))


def test_force_clears_the_previous_attempt_instead_of_restarting_it(spades_args, monkeypatch):
    """`--force` asks for the assembly again.

    Restart mode would reproduce the previous assembly, with that run's reads and parameters, and
    report success. A run that passed different reads would get the old result with nothing saying
    so, which is the failure this guards.
    """
    args, spades_out = spades_args
    seen = _commands(monkeypatch, spades_out)
    monkeypatch.setattr(command.runner, "force", True)
    monkeypatch.setattr(assembly, "scratch_dir", lambda *a, **k: "/tmp/sp")

    assembly._run_metaspades(args, None, spades_out, {})

    assert seen, "no assembler command was built"
    assert "--restart-from last" not in seen[0]
    assert not os.path.isfile(os.path.join(spades_out, "spades.log"))


def test_a_dry_run_does_not_delete_a_previous_attempt(spades_args, monkeypatch):
    args, spades_out = spades_args
    _commands(monkeypatch, spades_out)
    monkeypatch.setattr(command.runner, "force", True)
    monkeypatch.setattr(command.runner, "dry_run", True)
    monkeypatch.setattr(assembly, "scratch_dir", lambda *a, **k: "/tmp/sp")

    assembly._run_metaspades(args, None, spades_out, {})

    assert os.path.isfile(os.path.join(spades_out, "spades.log"))


def test_binning_hands_the_aligner_the_memory_budget_it_was_given(monkeypatch):
    """Without it the sort keeps samtools' 768 MB per thread, about 6 GB over eight sort threads.

    `coverage` has always passed its budget on and `binning` never did, so the same run could
    exceed the ceiling it was given in one step and respect it in the next.
    """
    passed = {}

    def fake_align(*args, **kw):
        passed.update(kw)

    monkeypatch.setattr(binning, "align_read_sets", fake_align)
    args = types.SimpleNamespace(
        reads=["r1.fq", "r2.fq"],
        aligner="minimap2",
        threads=8,
        single_end=False,
        interleaved=False,
        long_read_type=None,
        memory=48,
    )
    binning._align_reads(args, None, "work", "assembly.fa")

    assert passed.get("memory_gb") == 48
