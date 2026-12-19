"""The blobplot data table: what a contig is keyed on, and what counts as coverage.

Every file the table is joined against names a contig by its first header token: BLAST reports
``qseqid``, SAM carries it in RNAME, and the bin annotator keys on
:func:`metawrap2.io.seqio.contig_id`. Keying the table on the whole header instead made an
assembly whose headers carry a description (raw MEGAHIT writes ``k141_0 flag=1 multi=2.0 len=500``)
come out with zero coverage, "Not annotated" at every rank and "Unbinned" everywhere, with no
failure anywhere in the run.
"""

from __future__ import annotations

import io
import os
import subprocess
import sys

from metawrap2.modules import blobology
from metawrap2.scripts.blobology import add_bins_to_blobplot, gc_cov_annotate

#: One node per rank, so a lineage walk from the species reaches a phylum and a superkingdom.
NODES = "2\t|\t1\t|\tsuperkingdom\t|\n" "1224\t|\t2\t|\tphylum\t|\n" "562\t|\t1224\t|\tspecies\t|\n"
NAMES = (
    "2\t|\tBacteria\t|\t\t|\tscientific name\t|\n"
    "1224\t|\tProteobacteria\t|\t\t|\tscientific name\t|\n"
    "562\t|\tEscherichia coli\t|\t\t|\tscientific name\t|\n"
)


def _write(path, text):
    with open(path, "w") as fh:
        fh.write(text)


def _taxdump(tmp_path):
    taxdump = tmp_path / "taxdump"
    taxdump.mkdir()
    (taxdump / "nodes.dmp").write_text(NODES)
    (taxdump / "names.dmp").write_text(NAMES)
    return str(taxdump)


def _fake_samtools(tmp_path, sam_text):
    """A stand-in for ``samtools view <bam>`` that prints *sam_text*."""
    sam = tmp_path / "records.sam"
    sam.write_text(sam_text)
    script = tmp_path / "samtools"
    script.write_text('#!/bin/sh\ncat "$2"\n')
    script.chmod(0o755)
    return str(script), str(sam)


def _run(tmp_path, assembly_text, sam_text, blast_text=""):
    assembly = tmp_path / "assembly.fa"
    assembly.write_text(assembly_text)
    blast = tmp_path / "hits.tab"
    blast.write_text(blast_text)
    samtools, bam = _fake_samtools(tmp_path, sam_text)
    out = tmp_path / "blobplot.txt"
    argv = [
        "--assembly",
        str(assembly),
        "--blasttaxid",
        str(blast),
        "--taxdump",
        _taxdump(tmp_path),
        "--bam",
        bam,
        "--out",
        str(out),
        "--taxlist",
        "species",
        "phylum",
        "superkingdom",
        "--samtools",
        samtools,
    ]
    old = sys.argv
    sys.argv = ["gc_cov_annotate.py"] + argv
    try:
        gc_cov_annotate.main()
    finally:
        sys.argv = old
    rows = [ln.split("\t") for ln in out.read_text().splitlines()]
    header, body = rows[0], rows[1:]
    return header, {row[0]: dict(zip(header, row)) for row in body}


def test_a_header_with_a_description_still_matches_its_alignments_and_its_blast_hit(tmp_path):
    header, table = _run(
        tmp_path,
        ">k141_0 flag=1 multi=2.0000 len=8\nACGTACGT\n",
        "k141_0\t562\t100.0\n"
        "@HD\tVN:1.6\n"  # header lines are skipped wherever they appear
        "r1\t0\tk141_0\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n",
        blast_text="k141_0\t562\n",
    )
    assert list(table) == ["k141_0"], "the seqid column holds the first token only"
    row = table["k141_0"]
    assert float(row[header[3]]) > 0, "coverage was zero for every contig"
    assert row["taxlevel_species"] == "Escherichia coli"
    assert row["taxlevel_phylum"] == "Proteobacteria"


def test_the_reference_span_counts_the_operations_that_cover_a_base(tmp_path):
    """``=``/``X`` are what an --eqx BAM carries, and ``I``/``P`` consume no reference."""
    header, table = _run(
        tmp_path,
        ">c_eqx\n" + "A" * 100 + "\n>c_ins\n" + "A" * 100 + "\n",
        "r1\t0\tc_eqx\t1\t60\t40=10X\t*\t0\t0\tA\tI\n"
        "r2\t0\tc_ins\t1\t60\t40M10I\t*\t0\t0\tA\tI\n",
    )
    cov = header[3]
    # 50 covered bases over a 100 bp contig for the --eqx record, which used to be a span of 0.
    assert float(table["c_eqx"][cov]) == 0.5
    # The 10 inserted bases are not reference, so the span is the 40 matched bases.
    assert float(table["c_ins"][cov]) == 0.4


def test_the_gc_fraction_counts_the_same_bases_a_per_base_scan_counted(tmp_path):
    """The two counts are taken with ``str.count``, which runs in C over the whole sequence.

    A generator over the bases ran at 35 Mbp/s, about 55 s of the run on a 1 Gbp assembly with no
    producer to overlap it. The characters counted are the same, lower case and ambiguity codes
    included, and the GC denominator is still the length minus the non-ATGC bases.
    """
    sequence = "acgtACGTNnRY" * 10
    _header, table = _run(tmp_path, ">c1\n%s\n" % sequence, "")
    expected_gc = sum(1 for base in sequence if base in "gcGC")
    expected_nonatgc = sum(1 for base in sequence if base not in "atgcATGC")
    row = table["c1"]
    assert int(row["len"]) == len(sequence)
    assert float(row["gc"]) == expected_gc / (len(sequence) - expected_nonatgc)


def test_a_secondary_record_is_not_a_second_read_and_a_supplementary_piece_counts(tmp_path):
    """The coverage column excludes the records the depth table excludes and counts the rest.

    Summing secondary records put the blobplot on another scale entirely. A supplementary record is
    the part of a chimeric read that the primary record clips, and ``samtools depth`` counts it, so
    it counts here too: the read below covers 6 + 4 reference bases of a 100 bp contig.
    """
    header, table = _run(
        tmp_path,
        ">c1\n" + "A" * 100 + "\n",
        "r1\t0\tc1\t1\t60\t6M4S\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\n"
        "r1\t256\tc1\t1\t60\t10M\t*\t0\t0\t*\t*\n"
        "r1\t2048\tc1\t50\t60\t6H4M\t*\t0\t0\tAAAA\tIIII\n"
        "r2\t1024\tc1\t1\t60\t10M\t*\t0\t0\tA\tI\n",
    )
    assert float(table["c1"][header[3]]) == 0.1, "the primary and its supplementary piece count"


def test_the_bin_annotator_and_the_table_agree_on_the_contig_id(tmp_path):
    """The two halves of the join, run against each other on a described header."""
    _run(tmp_path, ">k141_0 len=8\nACGTACGT\n", "")
    bins = tmp_path / "bins"
    bins.mkdir()
    (bins / "bin.1.fa").write_text(">k141_0 total_depth=41.98\nACGTACGT\n")
    out = io.StringIO()
    annotated = add_bins_to_blobplot.annotate(
        str(tmp_path / "blobplot.txt"),
        add_bins_to_blobplot.load_contig_bins(str(bins)),
        out,
    )
    assert annotated == 1
    assert "bin.1.fa" in out.getvalue()


def test_the_bin_match_guard_does_not_count_the_header_row(tmp_path, monkeypatch):
    """One shared contig is the "bins from another assembly" case the guard is for."""
    blobplot = tmp_path / "blobplot.txt"
    blobplot.write_text("seqid\tlen\tgc\ttaxlevel_phylum\n")
    annotated = (
        "seqid\tlen\tgc\ttaxlevel_phylum\tbin\tbinned_yes_no\tbinned_phylum\n"
        "c1\t100\t0.5\tProteobacteria\tbin.1.fa\tBinned\tProteobacteria\n"
        "c2\t100\t0.5\tProteobacteria\tUnbinned\tUnbinned\tUnbinned\n"
    )
    monkeypatch.setattr(
        blobology,
        "run",
        lambda cmd, **kw: _write(kw["log_path"], annotated),
    )
    assert (
        blobology._annotate_with_bins(str(blobplot), str(tmp_path / "binned.txt"), str(tmp_path))
        is False
    )
    # Refused, so the annotated table is dropped and the input is left as it was.
    assert blobplot.read_text() == "seqid\tlen\tgc\ttaxlevel_phylum\n"
    assert not os.path.exists(str(blobplot) + ".binned.tmp")


def test_two_binned_contigs_pass_the_guard(tmp_path, monkeypatch):
    blobplot = tmp_path / "blobplot.txt"
    blobplot.write_text("seqid\tlen\tgc\ttaxlevel_phylum\n")
    annotated = (
        "seqid\tlen\tgc\ttaxlevel_phylum\tbin\tbinned_yes_no\tbinned_phylum\n"
        "c1\t100\t0.5\tProteobacteria\tbin.1.fa\tBinned\tProteobacteria\n"
        "c2\t100\t0.5\tProteobacteria\tbin.1.fa\tBinned\tProteobacteria\n"
    )
    monkeypatch.setattr(
        blobology,
        "run",
        lambda cmd, **kw: _write(kw["log_path"], annotated),
    )
    binned_only = tmp_path / "binned.txt"
    assert blobology._annotate_with_bins(str(blobplot), str(binned_only), str(tmp_path)) is True
    assert binned_only.read_text().startswith("seqid\t")


def test_the_script_runs_as_a_module(tmp_path):
    """The module path the blobology module invokes it by."""
    proc = subprocess.run(
        [sys.executable, "-m", "metawrap2.scripts.blobology.gc_cov_annotate", "--help"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0 and "--blasttaxid" in proc.stdout
