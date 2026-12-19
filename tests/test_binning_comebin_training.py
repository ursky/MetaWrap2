"""Tests for the record of how COMEBin trained: the epoch it reached, its schedule, seed and device.

``run_comebin.sh`` trains with ``--earlystop``, which writes nothing when it fires, so a run that
converged early and one that ran its whole schedule end with the same lines. Only the epoch lines
in ``comebin_res/training.log`` tell them apart. The logs below follow COMEBin 1.1.0's format: the
root logger writes ``LEVEL:name:message``, and the device in ``config.yml`` is a ``torch.device``
written with python tags.
"""

import json
import os

from _banner import unbanner

from metawrap2.modules import binning

CONFIG_GPU = """!!python/object:argparse.Namespace
addvars: true
batch_size: 1024
device: !!python/object/apply:torch.device
- cuda
- 0
earlystop: true
epochs: 200
n_views: 6
seed: 1337
temperature: 0.07
"""

CONFIG_CPU_NO_SEED = """!!python/object:argparse.Namespace
device: !!python/object/apply:torch.device
- cpu
earlystop: true
epochs: 200
seed: null
"""

SETUP = [
    "INFO:COMEBin\t1.1.0:NN setup: move model to cuda:0; parameters=1234567.",
    "INFO:root:Start SimCLR training for 200 epochs.",
    (
        "INFO:COMEBin\t1.1.0:NN training preflight: mode=combined-model, epochs=200, "
        "samples=81000, batches_per_epoch=79, batch_size=1024, device=cuda:0, fp16=False, "
        "process_memory=None, gpu_memory=None."
    ),
    "INFO:root:kmer_len:\t136",
]


def _epochs(last, schedule=200, first=1):
    lines = []
    for n in range(first, last + 1):
        lines.append(
            "INFO:COMEBin\t1.1.0:NN training: epoch=%d/%d, batches=79, loss=1.5, top1=99.2000, "
            "elapsed=27.1s, process_memory=None, gpu_memory=None." % (n, schedule)
        )
        lines.append("DEBUG:root:Epoch: %d\tLoss: 1.5\tTop1 accuracy: 99.2" % (n - 1))
    return lines


FINISH = [
    "INFO:root:Training has finished.",
    "INFO:root:Model checkpoint and metadata has been saved at comebin_res.",
    "INFO:COMEBin\t1.1.0:Finish training.",
]


def _write(out, log_lines=None, config=CONFIG_GPU):
    res = os.path.join(str(out), "comebin_res")
    os.makedirs(res, exist_ok=True)
    if log_lines is not None:
        with open(os.path.join(res, "training.log"), "w") as fh:
            fh.write("\n".join(log_lines) + "\n")
    if config is not None:
        with open(os.path.join(res, "config.yml"), "w") as fh:
            fh.write(config)
    return str(out)


def test_an_early_stop_is_told_apart_from_a_full_schedule(tmp_path):
    out = _write(tmp_path, SETUP + _epochs(113) + FINISH)
    summary = binning.parse_comebin_training(out, seed=1337, device="cuda")

    assert summary["status"] == "early stop"
    assert summary["epoch_reached"] == 113
    assert summary["epoch_schedule"] == 200
    assert summary["epoch_lines"] == 113
    assert summary["stopped_early"] is True
    assert summary["training_finished"] is True
    assert summary["early_stop_enabled"] is True
    assert binning.describe_comebin_training(summary) == (
        "COMEBin stopped at epoch 113 of 200 (early stop); seed 1337, device cuda:0"
    )


def test_a_run_that_trained_every_epoch_is_reported_as_the_full_schedule(tmp_path):
    out = _write(tmp_path, SETUP + _epochs(200) + FINISH)
    summary = binning.parse_comebin_training(out, seed=1337, device="cuda")

    assert summary["status"] == "full schedule"
    assert summary["epoch_reached"] == 200
    assert summary["stopped_early"] is False
    assert "full schedule, epoch 200 of 200" in binning.describe_comebin_training(summary)


def test_a_log_with_no_epoch_lines_says_the_epochs_are_not_known(tmp_path):
    out = _write(tmp_path, SETUP + ["INFO:root:Something went wrong before the first batch."])
    summary = binning.parse_comebin_training(out, seed=1337, device="cuda")

    assert summary["status"] == "no epoch lines"
    assert summary["epoch_reached"] is None
    assert summary["epoch_lines"] == 0
    assert summary["stopped_early"] is None
    # The schedule still comes from config.yml and the preflight line.
    assert summary["epoch_schedule"] == 200
    line = binning.describe_comebin_training(summary)
    assert "has no epoch lines" in line and "not known" in line


def test_an_empty_log_is_also_no_epoch_lines(tmp_path):
    out = _write(tmp_path, [], config=None)
    summary = binning.parse_comebin_training(out, seed=7, device="cpu")
    assert summary["status"] == "no epoch lines"
    assert summary["epoch_schedule"] is None


def test_epoch_lines_without_the_finish_line_are_not_called_an_early_stop(tmp_path):
    out = _write(tmp_path, SETUP + _epochs(57))
    summary = binning.parse_comebin_training(out, seed=1337, device="cuda")

    assert summary["status"] == "unfinished"
    assert summary["epoch_reached"] == 57
    assert summary["stopped_early"] is None
    assert "ends at epoch 57 of 200" in binning.describe_comebin_training(summary)


def test_only_the_last_session_of_an_appended_log_counts(tmp_path):
    # The log is opened for appending, so a training resumed after an interruption follows the
    # first attempt in the same file; counting every epoch line would report 130.
    lines = SETUP + _epochs(40) + SETUP + _epochs(90) + FINISH
    out = _write(tmp_path, lines)
    summary = binning.parse_comebin_training(out, seed=1337, device="cuda")

    assert summary["training_sessions"] == 2
    assert summary["epoch_reached"] == 90
    assert summary["epoch_lines"] == 90
    assert summary["status"] == "early stop"


def test_the_seed_and_device_come_from_comebin_own_config(tmp_path):
    out = _write(tmp_path, SETUP + _epochs(120) + FINISH, config=CONFIG_CPU_NO_SEED)
    summary = binning.parse_comebin_training(out, seed=1337, device="cpu")

    # config.yml says the run had no seed; that is what is recorded, not the value passed.
    assert summary["seed"] is None
    assert summary["seed_source"] == binning.COMEBIN_CONFIG
    assert summary["device"] == "cpu"
    assert summary["device_source"] == binning.COMEBIN_CONFIG
    assert binning.describe_comebin_training(summary).endswith("seed not set, device cpu")


def test_a_plain_device_value_in_the_config_is_read_too(tmp_path):
    config = "epochs: 150\nseed: 42\ndevice: cuda:1\nearlystop: false\n"
    out = _write(tmp_path, _epochs(150, schedule=150) + FINISH, config=config)
    summary = binning.parse_comebin_training(out, seed=1337, device="cuda")
    assert (summary["seed"], summary["device"], summary["epoch_schedule"]) == (42, "cuda:1", 150)
    assert summary["early_stop_enabled"] is False
    assert summary["status"] == "full schedule"


def test_without_a_config_the_device_comes_from_the_preflight_line(tmp_path):
    out = _write(tmp_path, SETUP + _epochs(113) + FINISH, config=None)
    summary = binning.parse_comebin_training(out, seed=99, device="cuda")
    assert summary["seed"] == 99 and summary["seed_source"] == "command line"
    assert summary["device"] == "cuda:0"
    assert summary["device_source"] == binning.COMEBIN_TRAINING_LOG


def test_with_nothing_written_the_values_passed_are_recorded(tmp_path):
    summary = binning.parse_comebin_training(str(tmp_path), seed=1337, device="cpu")
    assert summary["status"] == "no training log"
    assert (summary["seed"], summary["device"]) == (1337, "cpu")
    assert "wrote no training log" in binning.describe_comebin_training(summary)


# ── through _run_comebin ─────────────────────────────────────────────────────────────────────


class _Args:
    def __init__(self, output, seed=binning.COMEBIN_SEED):
        self.output = output
        self.threads = 4
        self.min_len = 1000
        self.device = "cpu"
        self.assembly = "asm.fa"
        self.comebin_seed = seed


def _fake_comebin(monkeypatch, work, log_lines):
    calls = []
    out = os.path.join(str(work), "comebin_out")

    def fake_run(cmd, **kw):
        calls.append(cmd)
        produced = os.path.join(out, binning.COMEBIN_BIN_DIR)
        os.makedirs(produced, exist_ok=True)
        with open(os.path.join(produced, "1.fa"), "w") as fh:
            fh.write(">c1\nACGT\n")
        _write(out, log_lines, config=CONFIG_GPU.replace("seed: 1337", "seed: 42"))

    monkeypatch.setattr(binning, "run", fake_run)
    monkeypatch.setattr(binning, "gpu_preflight", lambda args, device: None)
    monkeypatch.setattr(binning, "resolve_device", lambda asked, env: asked)
    return calls


def test_run_comebin_records_the_training_beside_the_bins(tmp_path, monkeypatch, capsys):
    work = tmp_path / "out" / "work_files"
    work.mkdir(parents=True)
    calls = _fake_comebin(monkeypatch, work, SETUP + _epochs(113) + FINISH)
    args = _Args(str(tmp_path / "out"), seed=42)

    summary = binning._run_comebin(args, "e", str(work), "asm.fa")

    # The seed is passed through to COMEBin's -s.
    assert "-s 42" in calls[0]
    assert summary["epoch_reached"] == 113 and summary["stopped_early"] is True
    assert summary["device_requested"] == "cpu"
    with open(os.path.join(args.output, binning.COMEBIN_TRAINING_RECORD)) as fh:
        assert json.load(fh) == summary
    assert binning.read_comebin_training(args.output) == summary
    printed = unbanner(capsys.readouterr().out)
    assert "COMEBin stopped at epoch 113 of 200 (early stop); seed 42" in printed


def test_the_seed_option_defaults_to_the_fixed_seed():
    base = ["-a", "asm.fa", "-o", "out", "--comebin", "r_1.fastq", "r_2.fastq"]
    assert binning._parse_args(base).comebin_seed == binning.COMEBIN_SEED == 1337
    assert binning._parse_args(base + ["--comebin-seed", "7"]).comebin_seed == 7


def test_an_unreadable_record_reads_as_none(tmp_path):
    (tmp_path / binning.COMEBIN_TRAINING_RECORD).write_text("not json")
    assert binning.read_comebin_training(str(tmp_path)) is None
