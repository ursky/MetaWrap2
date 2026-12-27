from metawrap2 import aligners
from metawrap2.modules import blobology


def test_the_aligner_streams_into_the_bam_without_writing_a_sam():
    """The aligner pipes into samtools under pipefail, with no SAM file written.

    pipefail is required: ``samtools view`` turns a truncated stream into a valid short BAM and
    exits 0, so an aligner failure would otherwise go unreported.
    """
    align = aligners.ALIGNERS["minimap2"]["paired"].format(
        threads=4, index="asm.fa.mmi", r1="a_1.fq", r2="a_2.fq"
    )
    cmd = blobology.ALIGN_BAM.format(align=align, threads=4, bam="a.bam")
    assert "{" not in cmd
    assert cmd.startswith("set -o pipefail; ")
    assert ".sam" not in cmd
    assert "minimap2 -ax sr" in cmd and "| samtools view" in cmd and cmd.endswith("> a.bam")
    # No sort: gc_cov_annotate sums aligned span per contig, so record order does not matter.
    assert "samtools sort" not in cmd


def test_an_output_folder_holding_the_assembly_does_not_overwrite_it(tmp_path):
    """`-o .` beside final_assembly.fasta put the copy on the input, so opening the copy for
    writing emptied the assembly before it was read."""
    import os

    assembly = tmp_path / "final_assembly.fasta"
    assembly.write_text(">c1\nACGT\n")
    copy = blobology.copy_path(str(assembly), str(tmp_path))
    assert copy == str(tmp_path / "final_assembly.blobology.fasta")

    # A link in -o that points at the assembly is the same file too.
    out = tmp_path / "out"
    out.mkdir()
    os.symlink(str(assembly), str(out / "final_assembly.fasta"))
    assert blobology.copy_path(str(assembly), str(out)) == str(
        out / "final_assembly.blobology.fasta"
    )

    # Any other -o keeps the usual name.
    other = tmp_path / "other"
    assert blobology.copy_path(str(assembly), str(other)) == str(other / "final_assembly.fasta")
