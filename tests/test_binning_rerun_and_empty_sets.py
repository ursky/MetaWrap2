"""binning: re-runs into the same output, binners that find nothing, --binsplit SemiBin2, --device.

- A re-run clears each binner's own bins before it runs, so old bins are not numbered into the
  new set. A completed binner skipped by --resume, and a --dry-run, leave them alone.
- A stage re-runs on --resume when the options its output depends on changed.
- MaxBin2 stopping with "the dataset cannot be binned" leaves an empty maxbin2_bins and the other
  binners run; any other MaxBin2 failure stays fatal (GitHub issue 15).
- A learned binner that finds no cluster leaves an empty set, as metaBAT2 does.
"""

from __future__ import annotations

import argparse
import os
import stat

import pytest

from metawrap2 import command
from metawrap2.constants import bin_filename
from metawrap2.io.seqio import iter_fasta
from metawrap2.modules import binning

ASSEMBLY = ">c1\n" + "ACGT" * 1000 + "\n>c2\n" + "GGCA" * 1000 + "\n"
DEPTH = (
    "contigName\tcontigLen\ttotalAvgDepth\tsample_0\tsample_0-var\n"
    "c1\t4000\t5.0\t5.0\t1.0\n"
    "c2\t4000\t3.0\t3.0\t1.0\n"
)

METABAT2_STUB = (
    "import os, sys\n"
    "pre = sys.argv[sys.argv.index('-o')+1]\n"
    "os.makedirs(os.path.dirname(pre), exist_ok=True)\n"
    "open(pre + '.1.fa', 'w').write('>c1\\nACGTACGT\\n')\n"
    "with open(os.environ['MW2_TEST_CALLS'], 'a') as fh:\n"
    "    fh.write('metabat2 ' + ' '.join(sys.argv[1:]) + chr(10))\n"
)

#: What MaxBin2 2.2.7 prints, and logs to <out>.log, before it stops on too few marker genes.
TOO_FEW = (
    "Marker gene search reveals that the dataset cannot be binned (the medium of marker gene "
    "number <= 1). Program stop."
)


def _maxbin2_stub(message: str, code: int) -> str:
    return (
        "import os, sys\n"
        "pre = sys.argv[sys.argv.index('-out')+1]\n"
        "os.makedirs(os.path.dirname(pre), exist_ok=True)\n"
        "open(pre + '.log', 'w').write(%r + chr(10))\n"
        "print(%r)\n"
        "sys.exit(%d)\n" % (message, message, code)
    )


def _stubs(tmp_path, monkeypatch, maxbin2: str = ""):
    binp = tmp_path / "stubbin"
    binp.mkdir(exist_ok=True)
    tools = {"metabat2": METABAT2_STUB}
    if maxbin2:
        tools["run_MaxBin.pl"] = maxbin2
    for name, body in tools.items():
        path = binp / name
        path.write_text("#!/usr/bin/env python3\n" + body)
        path.chmod(path.stat().st_mode | stat.S_IEXEC | stat.S_IRWXU)
    calls = tmp_path / "calls.txt"
    calls.write_text("")
    monkeypatch.setenv("MW2_TEST_CALLS", str(calls))
    monkeypatch.setenv("PATH", str(binp) + os.pathsep + os.environ["PATH"])
    return calls


def _base(tmp_path):
    cfg = tmp_path / "mw2.toml"
    cfg.write_text("[settings]\nuse_conda_envs = false\n")
    asm = tmp_path / "asm.fa"
    asm.write_text(ASSEMBLY)
    depth = tmp_path / "depth.txt"
    depth.write_text(DEPTH)
    out = tmp_path / "out"
    return out, ["-a", str(asm), "-o", str(out), "-t", "1", "-m", "4", "--config", str(cfg)] + [
        "--depth",
        str(depth),
    ]


def _main(argv, force=False, resume=False, dry_run=False):
    command.runner.configure(force=force, resume=resume, dry_run=dry_run)
    try:
        return binning.main(argv)
    finally:
        command.runner.configure(force=False, resume=False, dry_run=False)


def _plant_old_bins(out, binner, count=3):
    bins = out / ("%s_bins" % binner)
    bins.mkdir(parents=True, exist_ok=True)
    for i in range(1, count + 1):
        (bins / bin_filename(i)).write_text(">old%d\nAAAA\n" % i)
    return bins


# --- B1: re-runs ------------------------------------------------------------------------------


def test_a_forced_rerun_does_not_merge_the_old_bins_into_the_new_set(tmp_path, monkeypatch):
    _stubs(tmp_path, monkeypatch)
    out, base = _base(tmp_path)
    bins = _plant_old_bins(out, "metabat2")
    assert _main(base + ["--metabat2"], force=True) == 0
    assert sorted(os.listdir(bins)) == [bin_filename(1)]
    assert [h for h, _ in iter_fasta(str(bins / bin_filename(1)))] == ["c1"]


def test_a_dry_run_leaves_the_old_bins_alone(tmp_path, monkeypatch):
    _stubs(tmp_path, monkeypatch)
    out, base = _base(tmp_path)
    bins = _plant_old_bins(out, "metabat2")
    assert _main(base + ["--metabat2"], dry_run=True) == 0
    assert len(os.listdir(bins)) == 3


def test_a_resume_keeps_a_completed_binners_bins(tmp_path, monkeypatch):
    calls = _stubs(tmp_path, monkeypatch)
    out, base = _base(tmp_path)
    assert _main(base + ["--metabat2"]) == 0
    marker = out / "metabat2_bins" / "kept.fasta"
    marker.write_text(">c1\nACGT\n")
    assert _main(base + ["--metabat2"], resume=True) == 0
    assert marker.exists()
    assert calls.read_text().count("metabat2 ") == 1


def test_clear_binner_removes_its_bins_split_and_work_files(tmp_path, monkeypatch):
    monkeypatch.setattr(binning, "dry_run", lambda: False)
    out, work = tmp_path / "out", tmp_path / "out" / "work_files"
    _plant_old_bins(out, "maxbin2")
    (out / "maxbin2_bins_split" / "S1").mkdir(parents=True)
    (work / "maxbin2_out").mkdir(parents=True)
    (work / "mb2_sample_0.txt").write_text("c1\t1\n")
    (out / "metabat2_bins").mkdir()
    binning.clear_binner(str(out), str(work), "maxbin2")
    assert not (out / "maxbin2_bins").exists()
    assert not (out / "maxbin2_bins_split").exists()
    assert not (work / "maxbin2_out").exists() and not (work / "mb2_sample_0.txt").exists()
    assert (out / "metabat2_bins").exists(), "another binner's set is not touched"


def test_a_concoct_rerun_rebuilds_its_coverage_table(tmp_path, monkeypatch):
    """CONCOCT reused work_files/concoct_depth.txt whenever it existed, even under --force."""
    monkeypatch.setattr(binning, "dry_run", lambda: False)
    out, work = tmp_path / "out", tmp_path / "out" / "work_files"
    work.mkdir(parents=True)
    (work / "concoct_depth.txt").write_text("old table\n")
    binning.clear_binner(str(out), str(work), "concoct", keep_work=False)
    assert not (work / "concoct_depth.txt").exists()
    (work / "concoct_depth.txt").write_text("table of an interrupted run\n")
    binning.clear_binner(str(out), str(work), "concoct", keep_work=True)
    assert (work / "concoct_depth.txt").exists(), "kept for a resume of the same stage"


# --- item 4: stage options --------------------------------------------------------------------


def test_a_resume_with_a_new_min_length_reruns_the_binner(tmp_path, monkeypatch):
    calls = _stubs(tmp_path, monkeypatch)
    _out, base = _base(tmp_path)
    assert _main(base + ["--metabat2", "-l", "1500"]) == 0
    assert _main(base + ["--metabat2", "-l", "2500"], resume=True) == 0
    runs = [line for line in calls.read_text().splitlines() if line.startswith("metabat2 ")]
    assert len(runs) == 2 and "-m 2500" in runs[1]


# --- issue 15 and B8: binners that find nothing -----------------------------------------------


def test_maxbin2_too_few_marker_genes_leaves_an_empty_set(tmp_path, monkeypatch, capsys):
    _stubs(tmp_path, monkeypatch, maxbin2=_maxbin2_stub(TOO_FEW, 255))
    out, base = _base(tmp_path)
    assert _main(base + ["--metabat2", "--maxbin2"]) == 0
    assert os.path.isdir(out / "maxbin2_bins") and not os.listdir(out / "maxbin2_bins")
    assert os.listdir(out / "metabat2_bins") == [bin_filename(1)]
    assert "too few marker genes" in capsys.readouterr().out


def test_maxbin2_too_few_marker_genes_with_exit_zero_is_also_an_empty_set(tmp_path, monkeypatch):
    _stubs(tmp_path, monkeypatch, maxbin2=_maxbin2_stub(TOO_FEW, 0))
    out, base = _base(tmp_path)
    assert _main(base + ["--maxbin2", "--metabat2"]) == 0
    assert not os.listdir(out / "maxbin2_bins")


def test_any_other_maxbin2_failure_stays_fatal(tmp_path, monkeypatch):
    _stubs(tmp_path, monkeypatch, maxbin2=_maxbin2_stub("Cannot run HMMER3. Program stop.", 255))
    _out, base = _base(tmp_path)
    with pytest.raises((SystemExit, command.ToolError)):
        _main(base + ["--maxbin2"])


def test_a_learned_binner_that_finds_no_cluster_leaves_an_empty_set(tmp_path, monkeypatch):
    monkeypatch.setattr(binning, "dry_run", lambda: False)
    produced = tmp_path / "semibin2_out" / "output_bins"
    produced.mkdir(parents=True)
    bins = tmp_path / "out" / "semibin2_bins"
    binning._adopt_bins(str(produced), str(bins), "SemiBin2")
    assert bins.is_dir() and not os.listdir(bins)
    binning._adopt_bins(str(tmp_path / "never_written"), str(bins), "VAMB")
    assert bins.is_dir()


# --- B3: --binsplit --semibin2 ----------------------------------------------------------------


class _Args:
    def __init__(self, output, binsplit):
        self.output = output
        self.threads = 1
        self.min_len = 1000
        self.device = "cpu"
        self.binsplit = binsplit


def test_binsplit_semibin2_bins_keep_their_sample(tmp_path, monkeypatch):
    """SemiBin2 strips the sample prefix; two samples' k141_1 became one contig name."""
    monkeypatch.setattr(binning, "run", lambda cmd, **kw: 0)
    work = tmp_path / "work_files"
    work.mkdir()
    (work / "sample_0.bam").write_text("")
    for sample, records in (("A", ">k141_1\nACGT\n"), ("B", ">k141_1\nGGGG\n>k141_7\nAAAA\n")):
        produced = work / "semibin2_out" / binning.SEMIBIN2_SAMPLES_DIR / sample / "output_bins"
        produced.mkdir(parents=True)
        (produced / "SemiBin_0.fa").write_text(records)
    assembly = tmp_path / "catalogue.fa"
    assembly.write_text(">A~long\n" + "ACGT" * 1000 + "\n")
    out = tmp_path / "out"
    args = _Args(str(out), "~")
    binning._run_semibin2(args, "e", str(work), str(assembly))
    names = sorted(
        h
        for name in os.listdir(out / "semibin2_bins")
        for h, _ in iter_fasta(str(out / "semibin2_bins" / name))
    )
    assert names == ["A~k141_1", "B~k141_1", "B~k141_7"]
    binning._post_split(args, ["semibin2"])
    assert sorted(os.listdir(out / "semibin2_bins_split")) == ["A", "B"]
    split_names = [
        h
        for name in os.listdir(out / "semibin2_bins_split" / "B")
        for h, _ in iter_fasta(str(out / "semibin2_bins_split" / "B" / name))
    ]
    assert sorted(split_names) == ["k141_1", "k141_7"]


# --- B7: --device -----------------------------------------------------------------------------


@pytest.mark.parametrize(
    "given, wanted",
    [
        ("cpu", "cpu"),
        ("CUDA", "cuda"),
        ("gpu", "cuda"),
        ("cuda:1", "cuda:1"),
        ("GPU:2", "cuda:2"),
        ("Auto", "auto"),
    ],
)
def test_device_spellings_are_normalised(given, wanted):
    assert binning.device_name(given) == wanted


@pytest.mark.parametrize("given", ["tpu", "cuda:", "cuda:x", "cpu:0", ""])
def test_an_unknown_device_is_refused(given):
    with pytest.raises(argparse.ArgumentTypeError):
        binning.device_name(given)


def test_device_gpu_trains_semibin2_on_the_gpu(tmp_path):
    args = binning._parse_args(
        ["-a", "a.fa", "-o", str(tmp_path), "--semibin2", "--device", "gpu", "r_1.fastq"]
    )
    assert args.device == "cuda"


def test_a_device_typo_stops_at_the_command_line(tmp_path, capsys):
    with pytest.raises(SystemExit):
        binning._parse_args(
            ["-a", "a.fa", "-o", str(tmp_path), "--semibin2", "--device", "cdua", "r.fq"]
        )
    assert "invalid device" in capsys.readouterr().err


# --- an unreadable BAM header -----------------------------------------------------------------


def test_an_empty_bam_header_is_an_error_naming_the_bam(monkeypatch):
    """capture_in_env returns "" when samtools fails; that read as "no contigs match"."""
    monkeypatch.setattr(binning, "capture_in_env", lambda env, argv: "")
    with pytest.raises(ValueError, match="broken.bam returned no header"):
        binning.bam_reference_names("/data/broken.bam", "e")


def test_a_bin_set_with_no_bin_in_the_accepted_size_range_is_dropped(tmp_path, capsys):
    """A set whose bins all fall outside 50 kb to 20 Mb is left out, and the others are refined.

    Review finding C7, and the downstream half of GitHub issue 15: a small sample's MaxBin2 or
    CONCOCT set made only of fragments under 50 kb stopped the whole refinement with "No valid bin
    sets were given" after the copy, though an empty folder was already dropped.
    """
    import test_bin_refinement_resume_options as fixture

    from metawrap2 import checkm as checkm_mod
    from metawrap2.modules import _common, bin_refinement

    real = fixture._inputs(tmp_path)
    fragments = tmp_path / "maxbin2_bins"
    fragments.mkdir()
    (fragments / "bin.1.fa").write_text(">f1\n" + "ACGT" * 250 + "\n")
    out = tmp_path / "refined"
    import pytest

    mp = pytest.MonkeyPatch()
    mp.setattr(bin_refinement._checkm, "run_checkm", fixture._fake_run_checkm)
    mp.setattr(checkm_mod, "run_checkm", fixture._fake_run_checkm)
    mp.setattr(_common, "_require_env_manager", lambda env: None)
    try:
        argv = [
            "-o",
            str(out),
            "-t",
            "1",
            "-m",
            "8",
            "--skip-gunc",
            "-b",
            ",".join(real + [str(fragments)]),
        ]
        assert bin_refinement.main(argv) == 0
    finally:
        mp.undo()
    text = capsys.readouterr()
    assert "refining without it" in (text.out + text.err)
    assert any(name.startswith("metawrap_") for name in os.listdir(out))


# --- B13: long reads are one file per sample --------------------------------------------------


def test_long_reads_need_no_single_end_flag(tmp_path):
    """`--long-read-type ont-hq reads.fastq` asked for _1/_2 pairs unless --single-end was given."""
    from metawrap2.modules._common import collect_read_pairs, collect_reads

    reads = tmp_path / "nanopore.fastq"
    reads.write_text("@r1\nACGT\n+\nIIII\n")
    args = binning._parse_args(
        ["-a", "a.fa", "-o", str(tmp_path), "--long-read-type", "ont-hq", str(reads)]
    )
    with pytest.raises(ValueError):
        collect_read_pairs([str(reads)])
    binning._imply_single_end(args)
    assert args.single_end
    assert binning._read_sets(args) == collect_reads([str(reads)])


def test_short_reads_still_pair_by_default(tmp_path):
    args = binning._parse_args(["-a", "a.fa", "-o", str(tmp_path), "r_1.fastq", "r_2.fastq"])
    binning._imply_single_end(args)
    assert not args.single_end
