"""What the assembly module refuses, and when, plus the length cutoff a hybrid run honours.

Both are cases where the module used to do hours of work before saying no, or produced an
assembly that did not match the cutoff the user asked for.
"""

from __future__ import annotations

import pytest

from metawrap2.modules import assembly


@pytest.fixture
def short_reads(tmp_path):
    r1 = tmp_path / "s_1.fastq"
    r2 = tmp_path / "s_2.fastq"
    for path in (r1, r2):
        path.write_text("@a\nACGT\n+\nIIII\n")
    return str(r1), str(r2)


@pytest.fixture
def long_reads(tmp_path):
    path = tmp_path / "ont.fastq"
    path.write_text("@a\nACGTACGTACGT\n+\nIIIIIIIIIIII\n")
    return str(path)


def test_short_and_long_reads_together_are_refused_before_any_assembler_runs(
    tmp_path, short_reads, long_reads, monkeypatch, capsys
):
    """Decidable from argv. The refusal used to come after metaFlye and MEGAHIT had both run."""
    r1, r2 = short_reads
    called = []
    for name in ("_run_flye", "_run_megahit", "_run_metaspades"):
        monkeypatch.setattr(assembly, name, lambda *a, _name=name, **k: called.append(_name))
    with pytest.raises(SystemExit):
        assembly.main(["-1", r1, "-2", r2, "-L", long_reads, "-o", str(tmp_path / "out")])
    assert called == []
    captured = capsys.readouterr()
    assert "cannot be assembled together" in captured.out + captured.err


def test_the_metaspades_half_of_a_hybrid_assembly_honours_the_requested_cutoff():
    """One set of scaffolds is both the remapping reference and the metaSPAdes half of the output.

    The two used to disagree: the output was filtered at a fixed 1500 bp while the MEGAHIT half
    followed -l, so `-l 2000` shipped 1500 bp metaSPAdes scaffolds in final_assembly.fasta.
    """
    assert assembly.metaspades_keep_len(2000) == 2000
    assert assembly.metaspades_keep_len(5000) == 5000
    # Below the recruitment floor the floor wins: the leftover reads MEGAHIT assembles were
    # recruited against this set, so lowering it would double the sequence those reads produced.
    assert assembly.metaspades_keep_len(1000) == assembly.METASPADES_KEEP_LEN
    assert assembly.metaspades_keep_len(assembly.MIN_CONTIG_LEN) == 1500
