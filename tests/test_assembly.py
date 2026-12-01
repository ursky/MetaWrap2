import io
import json
import shlex
import subprocess
import sys

import pytest

from metawrap2 import aligners
from metawrap2.commands import run as study_run
from metawrap2.modules import assembly
from metawrap2.scripts import rm_short_contigs, sam_to_fastq

# --- unmapped-read extraction -------------------------------------------------------------
#
# The hybrid assembly is built from the reads selected here. Tests cover both the selection and
# the single pipe that carries it (no intermediate SAM files).

SAM = (
    "@HD\tVN:1.6\n"
    "@SQ\tSN:c1\tLN:100\n"
    "mapped\t0\tc1\t1\t60\t4M\t*\t0\t0\tAAAA\tIIII\tNM:i:0\n"
    "unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tCCCC\tJJJJ\n"
)

#: Records that an aligner-specific tag (NM) cannot classify correctly. Selection must use the SAM
#: flag, since the module is not tied to bwa (minimap2 is the default elsewhere).
AWKWARD_SAM = (
    "@SQ\tSN:c1\tLN:100\n"
    # Aligned, written by a tool that does not emit NM. An NM-based test calls this unmapped.
    "no_nm_tag\t0\tc1\t1\t60\t4M\t*\t0\t0\tAAAA\tIIII\tAS:i:4\n"
    # Unmapped mate of a mapped read: flagged 0x4 but with its mate's coordinates, so it sits in
    # the middle of a coordinate-sorted file.
    "unmapped_mate\t133\tc1\t1\t0\t*\t=\t1\t0\tGGGG\tHHHH\n"
    # An unmapped read whose quality string contains the text "NM:i:".
    "qual_says_nm\t4\t*\t0\t0\t*\t*\t0\t0\tTTTT\tNM:i:\n"
    # Supplementary alignment of an already-emitted read: a duplicate, not a second read.
    "chimeric\t2048\tc1\t50\t60\t2M2S\t*\t0\t0\tAAAA\tIIII\tNM:i:0\n"
)


def test_the_unmapped_filter_reads_the_flag_and_not_an_aligners_tag(tmp_path):
    """Unmapped reads are selected by the SAM flag; secondary/supplementary records are dropped."""
    sam = tmp_path / "awkward.sam"
    sam.write_text(AWKWARD_SAM)
    out = io.StringIO()
    sam_to_fastq.sam_to_fastq(str(sam), out, unmapped_only=True)
    names = [ln[1:] for ln in out.getvalue().splitlines()[::4]]
    assert names == ["unmapped_mate", "qual_says_nm"]

    # Unfiltered output also drops secondary and supplementary records.
    out = io.StringIO()
    sam_to_fastq.sam_to_fastq(str(sam), out)
    names = [ln[1:] for ln in out.getvalue().splitlines()[::4]]
    assert names == ["no_nm_tag", "unmapped_mate", "qual_says_nm"]

    # ``-`` reads from stdin, so the aligner can stream in.
    proc = subprocess.run(
        [sys.executable, "-m", "metawrap2.scripts.sam_to_fastq", "--unmapped", "-"],
        input=SAM,
        capture_output=True,
        text=True,
        check=True,
    )
    assert proc.stdout == "@unmapped\nCCCC\n+\nJJJJ\n"

    # Every aligner streams into the filter under pipefail, with no SAM written to disk.
    for name, spec in sorted(aligners.ALIGNERS.items()):
        cmd = assembly.EXTRACT_UNMAPPED.format(
            align=spec["paired"].format(threads=8, index="long.fasta", r1="a_1.fq", r2="a_2.fq"),
            fastq="unused.fastq",
        )
        assert "{" not in cmd, name
        assert cmd.startswith("set -o pipefail; "), name
        assert "--unmapped -" in cmd and cmd.endswith("> unused.fastq"), name
        assert cmd.count(">") == 1, name


def test_rm_short_contigs_filters_by_actual_sequence_length(tmp_path):
    # Length is measured from the sequence, not parsed from the header, and the input need not
    # be sorted longest-first.
    fa = tmp_path / "s.fasta"
    fa.write_text(
        ">NODE_1_length_2000_cov_5\n" + "A" * 2000 + "\n"
        ">NODE_2_length_500_cov_3\n" + "C" * 500 + "\n"
        ">NODE_3_length_3000_cov_2\n" + "G" * 3000 + "\n"
    )
    out = io.StringIO()
    rm_short_contigs.remove_short_contigs(1000, str(fa), out)
    text = out.getvalue()
    assert "NODE_1_length_2000" in text
    assert "NODE_3_length_3000" in text  # kept although it follows a short contig
    assert "NODE_2_length_500" not in text


@pytest.mark.parametrize("hybrid", [False, True])
@pytest.mark.parametrize("preset", [None, "meta-large", "meta-sensitive"])
def test_study_megahit_preset_reaches_assembler(tmp_path, monkeypatch, hybrid, preset):
    flags = ["--megahit", "--metaspades"] if hybrid else []
    if preset:
        flags += ["--megahit-preset", preset]

    sheet = tmp_path / "study.toml"
    sheet.write_text(
        '[settings]\nsteps = ["assembly"]\n'
        '[modules]\n'
        f'assembly = "{" ".join(flags)}"\n'
        '[[samples]]\nname = "soil"\nr1 = "r1.fq"\nr2 = "r2.fq"\n'
    )
    study = study_run.load_sheet(str(sheet))
    (step,) = study_run.plan_steps(study, study_run.Layout(str(tmp_path)))
    args = assembly._parse_args(step.argv + ["-t", "2", "-m", "8"])

    commands = []
    monkeypatch.setattr(
        assembly, "run", lambda cmd, **kwargs: commands.append(shlex.split(cmd))
    )
    monkeypatch.setattr(assembly, "scratch_dir", lambda *args: str(tmp_path / "scratch"))
    monkeypatch.setattr(assembly, "fs_move", lambda *args: None)
    monkeypatch.setattr(assembly, "expect_file", lambda *args: None)

    assembly._run_megahit(
        args, None, str(tmp_path / "megahit"), str(tmp_path / "metaspades"), hybrid, None
    )

    (cmd,) = commands
    assert ("-r" in cmd) == hybrid
    assert ("--continue" in cmd) == (not hybrid)
    if preset:
        assert cmd[cmd.index("--presets") + 1] == preset
    else:
        assert "--presets" not in cmd


@pytest.mark.parametrize("saved, requested", [("", "meta-large"), ("meta-large", None)])
def test_changed_megahit_preset_requires_fresh_output(tmp_path, saved, requested):
    directory = tmp_path / "megahit"
    directory.mkdir()
    (directory / "options.json").write_text(json.dumps({"presets": saved}))

    assembly._check_megahit_preset(str(tmp_path), saved or None)
    with pytest.raises(SystemExit):
        assembly._check_megahit_preset(str(tmp_path), requested)