"""Tests for binning --comebin: the command, the input filter, the adopted bins and the CPU note.

COMEBin seeds nothing unless asked, and its device default is ``cuda`` (SemiBin2 uses ``auto``),
so it fails on a machine without a GPU. Both are set explicitly. ``run_comebin.sh`` does not
forward ``--contig_len``, so ``-l`` is applied by filtering the input. A CPU run costs far more
per training epoch than a GPU run, so it is warned about before the first epoch.
"""

import os

from _banner import unbanner

from metawrap2.modules import binning


class _Args:
    def __init__(self, output, threads=4, min_len=1000, device=binning.DEFAULT_LEARNED_DEVICE):
        self.output = output
        self.threads = threads
        self.min_len = min_len
        self.device = device
        self.assembly = "asm.fa"


def _capture(monkeypatch, work, names=("1.fa",)):
    """Stub run() to write *names* where COMEBin publishes its winning bin set."""
    calls = []
    produced = os.path.join(str(work), "comebin_out", binning.COMEBIN_BIN_DIR)

    def fake_run(cmd, **kw):
        calls.append((cmd, kw))
        os.makedirs(produced, exist_ok=True)
        for name in names:
            with open(os.path.join(produced, name), "w") as fh:
                fh.write(">c1\nACGT\n")

    monkeypatch.setattr(binning, "run", fake_run)
    return calls


def _work(tmp_path):
    work = tmp_path / "work_files"
    work.mkdir(parents=True)
    (work / "sample_0.bam").write_text("")
    return work


def test_the_command_pins_a_seed_and_the_cpu(tmp_path, monkeypatch):
    work = _work(tmp_path)
    calls = _capture(monkeypatch, work)
    binning._run_comebin(_Args(str(tmp_path / "out")), "e", str(work), "asm.fa")

    cmd = calls[0][0]
    # COMEBin seeds only when -s is given.
    assert "-s %d" % binning.COMEBIN_SEED in cmd
    # Its device default is cuda, with no CPU fallback.
    assert "-d cpu" in cmd and binning.DEFAULT_LEARNED_DEVICE == "cpu"
    # The entry point is the shell script; there is no "comebin" executable.
    assert cmd.startswith("run_comebin.sh ")
    # It globs *.bam from a directory, like VAMB, so work_files is passed as a whole.
    assert "-p %s" % work in cmd


# ── the cost of training on a CPU ────────────────────────────────────────────────────────────


def _run(tmp_path, monkeypatch, device):
    """Run COMEBin on *device* with the GPU preflight and the real tool out of the way."""
    work = _work(tmp_path)
    _capture(monkeypatch, work)
    # The preflight reads the GPUs of the machine running the tests; test_gpu_preflight.py covers
    # it. resolve_device would probe torch in an env that is not installed here.
    monkeypatch.setattr(binning, "gpu_preflight", lambda args, device: None)
    monkeypatch.setattr(binning, "resolve_device", lambda asked, env: device)
    binning._run_comebin(_Args(str(tmp_path / "out"), device=device), "e", str(work), "asm.fa")


def test_a_cpu_run_is_told_what_it_costs_and_how_to_avoid_it(tmp_path, monkeypatch, capsys):
    _run(tmp_path, monkeypatch, "cpu")
    printed = unbanner(capsys.readouterr().out)
    assert "%dx more per epoch" % binning.COMEBIN_CPU_EPOCH_FACTOR in printed
    # The three ways out are named.
    assert "--device cuda" in printed and "--device auto" in printed
    assert "--preset default" in printed


def test_a_gpu_run_is_not_warned(tmp_path, monkeypatch, capsys):
    _run(tmp_path, monkeypatch, "cuda")
    assert "more per epoch" not in unbanner(capsys.readouterr().out)


def test_device_auto_is_warned_only_when_it_resolves_to_the_cpu(tmp_path, monkeypatch, capsys):
    """``--device auto`` is resolved first, so the note follows the device it resolved to."""
    _run(tmp_path / "with_a_gpu", monkeypatch, "cuda:1")  # auto found a GPU
    assert "more per epoch" not in unbanner(capsys.readouterr().out)
    _run(tmp_path / "without_one", monkeypatch, "cpu")  # auto found none
    assert "more per epoch" in unbanner(capsys.readouterr().out)
