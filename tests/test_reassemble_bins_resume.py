"""reassemble_bins: --resume after an interrupted recruitment, and bins named .fa/.fna/.fas.

bwa, the read filter and SPAdes are replaced by a stand-in that writes what each would, so the
module runs end to end with --skip-checkm.
"""

from __future__ import annotations

import os
import re

import pytest

from metawrap2 import command
from metawrap2.modules import _common, reassemble_bins

READ = "@r{0}/{1}\nACGTACGTAC\n+\nIIIIIIIIII\n"


class Tools:
    """Records each command and writes the files the real tool would."""

    def __init__(self):
        self.commands = []
        self.spades_contigs = []

    def __call__(self, cmd, **kw):
        text = cmd if isinstance(cmd, str) else " ".join(cmd)
        self.commands.append(text)
        if text.startswith("bwa index"):
            open(text.split()[-1] + ".amb", "w").close()
        elif "filter_reads_for_bin_reassembly" in text:
            bins, reads_out = text.split("filter_reads_for_bin_reassembly ")[1].split()[:2]
            for name in os.listdir(bins):
                stem = os.path.splitext(name)[0]
                for style in reassemble_bins.REASSEMBLY_STYLES:
                    for mate in (1, 2):
                        path = os.path.join(reads_out, "%s.%s_%d.fastq" % (stem, style, mate))
                        with open(path, "w") as fh:
                            fh.write("".join(READ.format(i, mate) for i in range(40)))
        elif text.startswith("spades.py"):
            contigs = re.search(r"--untrusted-contigs (\S+)", text).group(1)
            self.spades_contigs.append(contigs)
            if os.path.isfile(contigs):
                out = re.search(r"-o (\S+)", text).group(1)
                os.makedirs(out, exist_ok=True)
                with open(os.path.join(out, "scaffolds.fasta"), "w") as fh:
                    fh.write(">s1\n" + "ACGT" * 300 + "\n")
        elif "rm_short_contigs" in text:
            with open(kw["log_path"], "w") as fh:
                fh.write(">s1\n" + "ACGT" * 300 + "\n")
        return 0

    def count(self, prefix):
        return sum(1 for c in self.commands if c.startswith(prefix) or prefix in c)


@pytest.fixture
def tools(monkeypatch):
    fake = Tools()
    monkeypatch.setattr(reassemble_bins, "run", fake)
    monkeypatch.setattr(_common, "_require_env_manager", lambda env: None)
    monkeypatch.setattr(reassemble_bins, "check_disk_space", lambda *a, **k: None)
    return fake


def _inputs(tmp_path, extension=".fasta"):
    bins = tmp_path / "bins"
    bins.mkdir(exist_ok=True)
    for i in (1, 2):
        (bins / ("bin.%d%s" % (i, extension))).write_text(">c%d\n%s\n" % (i, "ACGT" * 500))
    reads = []
    for mate in (1, 2):
        path = tmp_path / ("r_%d.fastq" % mate)
        path.write_text("".join(READ.format(i, mate) for i in range(10)))
        reads.append(str(path))
    return str(bins), reads


def _run(tmp_path, bins, reads, *options, resume=False):
    cfg = tmp_path / "mw2.toml"
    cfg.write_text("[settings]\nuse_conda_envs = false\n")
    out = tmp_path / "reassembly"
    argv = ["-b", bins, "-1", reads[0], "-2", reads[1], "-o", str(out), "-t", "1", "-m", "8"]
    argv += ["--skip-checkm", "--config", str(cfg)] + list(options)
    command.set_resume(resume)
    try:
        assert reassemble_bins.main(argv) == 0
    finally:
        command.set_resume(False)
    return str(out)


def test_a_resume_after_an_interrupted_alignment_recruits_the_reads_again(tmp_path, tools):
    """The .amb file of an earlier bwa index skipped alignment and kept the truncated read sets."""
    bins, reads = _inputs(tmp_path)
    out = tmp_path / "reassembly"
    # What a kill during `bwa mem | filter` leaves: the index and a prefix of one read set.
    (out / "binned_assembly").mkdir(parents=True)
    (out / "binned_assembly" / "assembly.fa.amb").write_text("")
    partial = out / "reads_for_reassembly"
    partial.mkdir()
    (partial / "bin.1.strict_1.fastq").write_text(READ.format(0, 1)[:12])
    _run(tmp_path, bins, reads, resume=True)
    assert tools.count("bwa index") == 1
    assert tools.count("bwa mem") == 1
    with open(partial / "bin.1.strict_1.fastq") as fh:
        assert fh.read().count("@r") == 40


@pytest.mark.parametrize("extension", [".fa", ".fna", ".fas"])
def test_bins_with_any_fasta_extension_are_reassembled(tmp_path, tools, extension):
    bins, reads = _inputs(tmp_path, extension)
    out = _run(tmp_path, bins, reads)
    assert tools.spades_contigs and all(os.path.isfile(p) for p in tools.spades_contigs)
    assert sorted(os.listdir(os.path.join(out, "original_bins"))) == ["bin.1.fasta", "bin.2.fasta"]
    reassembled = os.listdir(os.path.join(out, "reassembled_bins"))
    assert len(reassembled) == 4


def test_a_resume_with_new_cut_offs_recruits_again(tmp_path, tools, capsys):
    bins, reads = _inputs(tmp_path)
    _run(tmp_path, bins, reads)
    assert tools.count("bwa mem") == 1
    capsys.readouterr()
    _run(tmp_path, bins, reads, "--strict-cut-off", "3", resume=True)
    assert tools.count("bwa mem") == 2
    assert "starts again" in capsys.readouterr().out


def test_a_resume_with_the_same_options_reuses_the_recruitment(tmp_path, tools):
    bins, reads = _inputs(tmp_path)
    _run(tmp_path, bins, reads)
    _run(tmp_path, bins, reads, resume=True)
    assert tools.count("bwa mem") == 1


def test_two_bins_with_the_same_name_are_refused(tmp_path, tools):
    bins, reads = _inputs(tmp_path)
    (tmp_path / "bins" / "bin.1.fa").write_text(">x\nACGT\n")
    with pytest.raises(SystemExit):
        _run(tmp_path, bins, reads)
