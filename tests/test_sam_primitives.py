"""Tests for `metawrap2.sam`, the shared SAM record primitives, and for mate pairing.

The flag sets are asserted against the hex literals each module held before they were moved here,
because the point of the module is that the values do not change when they move and cannot drift
apart afterwards. The depth table and the blobplot coverage column differ by one bit, and that
difference is asserted too, so a change to either set has to be made on purpose.

SAM records are written out in full, not built by a helper, so the columns and flag bits under test
are explicit.
"""

from __future__ import annotations

import os
from typing import Dict

from metawrap2 import depth, sam
from metawrap2.scripts import filter_nanopore_reads_for_bin_reassembly as nano
from metawrap2.scripts import filter_reads_for_bin_reassembly as short
from metawrap2.scripts import sam_to_fastq as s2f
from metawrap2.scripts.blobology import gc_cov_annotate as blob

# QNAME FLAG RNAME POS MAPQ CIGAR RNEXT PNEXT TLEN SEQ QUAL tags...
_COLS = "%s\t%d\tc1\t100\t60\t4M\t=\t200\t104\t%s\t%s"


def _bins(tmp_path):
    """Two bins, one contig each, named as binner output is named."""
    (tmp_path / "bins").mkdir()
    (tmp_path / "bins" / "bin_001.fasta").write_text(">c1 len=5000\nACGTACGTAC\n")
    (tmp_path / "bins" / "bin_002.fasta").write_text(">c2 len=4000\nTTTTTTTTTT\n")
    return str(tmp_path / "bins")


def _read(path):
    with open(path) as fh:
        return fh.read()


def test_every_flag_set_keeps_the_value_its_module_held_before_it_moved():
    assert depth.EXCLUDED_FLAGS == 0x4 | 0x100 | 0x200 | 0x400
    assert blob.EXCLUDED_FLAGS == 0x4 | 0x100 | 0x200 | 0x400
    assert short.EXTRA_ALIGNMENT_FLAGS == 0x100 | 0x800
    assert s2f.SECONDARY_FLAGS == 0x100 | 0x800
    assert s2f.UNMAPPED_FLAG == 0x4
    assert s2f.REVERSE_FLAG == 0x10
    assert (s2f.FIRST_IN_PAIR_FLAG, s2f.SECOND_IN_PAIR_FLAG) == (0x40, 0x80)


def test_the_depth_table_and_the_blobplot_coverage_column_count_the_same_records():
    """Both count supplementary records; the blobplot excluded them until 2.1.12.

    `samtools depth -G 1796` reports depth over a supplementary record's positions as well as its
    primary's, so excluding them put the blobplot's coverage below the depth table's.
    """
    assert blob.EXCLUDED_FLAGS == depth.EXCLUDED_FLAGS == sam.EXCLUDED_FROM_DEPTH
    assert not sam.EXCLUDED_FROM_DEPTH & sam.SUPPLEMENTARY


def test_the_names_the_nanopore_filter_imports_are_still_exported():
    """`filter_nanopore_reads_for_bin_reassembly` takes its flags from the short-read filter."""
    assert nano.EXTRA_ALIGNMENT_FLAGS == sam.NOT_THE_READ_ITSELF
    assert nano.FLAG_REVERSE == sam.REVERSE


def test_the_three_converters_share_one_complement_table_covering_every_iupac_code():
    """The reassembly filters used a table of ``ACGTacgtNn`` while `sam_to_fastq` had the IUPAC
    set, so the same reverse-strand record came out of the two differently."""
    assert short._reverse_complement is sam.reverse_complement
    assert nano.reverse_complement is sam.reverse_complement
    assert s2f.reverse_complement is sam.reverse_complement
    pairs = {
        "A": "T", "C": "G", "G": "C", "T": "A", "R": "Y", "Y": "R", "S": "S", "W": "W",
        "K": "M", "M": "K", "B": "V", "V": "B", "D": "H", "H": "D", "N": "N",
    }  # fmt: skip
    for base, complement in pairs.items():
        assert sam.reverse_complement(base) == complement
        assert sam.reverse_complement(base.lower()) == complement.lower()
    assert sam.reverse_complement("U") == "A"
    assert sam.reverse_complement("ACGRYKMBDHVN") == "NBDHVKMRYCGT"
    # Anything that is not a nucleotide code is left as it is.
    assert sam.reverse_complement("A*.-") == "-.*T"
    # Applying the table twice gives back the read, for every code except U.
    codes = "ACGTRYSWKMBDHVNacgtryswkmbdhvn"
    assert sam.reverse_complement(sam.reverse_complement(codes)) == codes


def test_a_reference_span_counts_only_operations_that_consume_a_reference_and_a_read_base():
    assert sam.reference_span("4M") == 4
    assert sam.reference_span("5M1I4M") == 9, "I consumes no reference"
    assert sam.reference_span("4M2D6M") == 10, "D carries no read base"
    assert sam.reference_span("10M5N10M") == 20, "N carries no read base"
    assert sam.reference_span("3S7M") == 7, "a soft clip is not aligned"
    assert sam.reference_span("5H5M") == 5
    assert sam.reference_span("2=1X7M") == 10, "an --eqx CIGAR has no M at all"
    assert sam.reference_span("1P9M") == 9
    assert sam.reference_span("*") == 0


def test_an_edit_distance_is_none_where_the_record_carries_no_nm_tag():
    record = sam.fields(_COLS % ("r1", 0x40, "ACGT", "JJJJ") + "\tNM:i:3\n")
    assert sam.edit_distance(record) == 3
    assert sam.edit_distance(sam.fields(_COLS % ("r1", 0x40, "ACGT", "JJJJ"))) is None
    # MD and NM both start with an N in column 12 of some aligners' output.
    with_md = sam.fields(_COLS % ("r1", 0x40, "ACGT", "JJJJ") + "\tMD:Z:4\tNM:i:0")
    assert sam.edit_distance(with_md) == 0


def test_alignment_status_comes_from_the_flag_and_not_from_the_reference_name():
    """An unmapped mate is placed at its mate's reference, which bwa does."""
    placed = sam.fields("r1\t%d\tc1\t100\t0\t*\t=\t100\t0\tACGT\tJJJJ" % (0x4 | 0x80))
    assert sam.is_aligned(placed) is False
    assert sam.is_aligned(sam.fields(_COLS % ("r1", 0x40, "ACGT", "JJJJ"))) is True
    assert sam.is_aligned(sam.fields("@SQ\tSN:c1\tLN:5000")) is False


def test_the_identity_filter_is_an_expression_over_nm_and_turns_off_at_zero():
    assert sam.identity_expression(90.0) == ["-e", "[NM] <= (qlen * 0.1)"]
    assert sam.identity_expression(97.0) == ["-e", "[NM] <= (qlen * 0.03)"]
    assert sam.identity_expression(0) == []
    assert sam.identity_expression(-1) == []
    # The depth stage reaches it under its old private name, which tests and callers still use.
    assert depth._identity_expression(90.0) == sam.identity_expression(90.0)


def test_a_pair_is_the_two_records_an_aligner_writes_together():
    stream = [
        _COLS % ("r1", 0x40, "ACGT", "JJJJ") + "\tNM:i:0",
        _COLS % ("r1", 0x80, "TTTT", "KKKK") + "\tNM:i:1",
        _COLS % ("r2", 0x40, "GGGG", "LLLL") + "\tNM:i:0",
        _COLS % ("r2", 0x80, "CCCC", "MMMM") + "\tNM:i:0",
    ]
    unpaired: Dict[str, int] = {}
    pairs = list(short.iter_pairs(iter(stream), unpaired))
    assert [(f[0], r[0]) for f, r in pairs] == [("r1", "r1"), ("r2", "r2")]
    assert unpaired == {}


def test_a_second_mate_naming_a_different_read_is_not_paired_with_the_held_first_mate():
    """Pairing was positional, so a reordered stream produced a chimera.

    R1(a), R1(b), R2(a) yielded R1(b) with R2(a) and wrote that pair into a bin's FASTQ, with
    R1(a) and R2(b) dropped. The two mates come from different fragments of different reads, so the
    pair told SPAdes about an insert that was never sequenced.
    """
    stream = [
        _COLS % ("a", 0x40, "ACGT", "JJJJ") + "\tNM:i:0",
        _COLS % ("b", 0x40, "GGGG", "LLLL") + "\tNM:i:0",
        _COLS % ("a", 0x80, "TTTT", "KKKK") + "\tNM:i:0",
    ]
    unpaired: Dict[str, int] = {}
    assert list(short.iter_pairs(iter(stream), unpaired)) == []
    assert unpaired == {"no_mate": 2, "mate_out_of_order": 1}


def test_a_pair_whose_mate_arrives_after_an_unrelated_record_is_still_recruited():
    """The held first mate is kept, so its own second mate still pairs with it when it arrives."""
    stream = [
        _COLS % ("b", 0x40, "GGGG", "LLLL") + "\tNM:i:0",
        _COLS % ("a", 0x80, "TTTT", "KKKK") + "\tNM:i:0",
        _COLS % ("b", 0x80, "CCCC", "MMMM") + "\tNM:i:0",
    ]
    unpaired: Dict[str, int] = {}
    pairs = list(short.iter_pairs(iter(stream), unpaired))
    assert [(f[0], r[0]) for f, r in pairs] == [("b", "b")]
    assert unpaired == {"mate_out_of_order": 1}


def test_a_first_mate_at_the_end_of_the_stream_is_counted_rather_than_dropped_in_silence():
    stream = [_COLS % ("a", 0x40, "ACGT", "JJJJ") + "\tNM:i:0"]
    unpaired: Dict[str, int] = {}
    assert list(short.iter_pairs(iter(stream), unpaired)) == []
    assert unpaired == {"no_mate": 1}


def test_the_filter_reports_the_records_it_could_not_pair(tmp_path, capsys):
    stream = [
        _COLS % ("a", 0x40, "ACGT", "JJJJ") + "\tNM:i:0",
        _COLS % ("b", 0x40, "ACGT", "JJJJ") + "\tNM:i:0",
        _COLS % ("a", 0x80, "TTTT", "KKKK") + "\tNM:i:0",
        _COLS % ("b", 0x80, "TTTT", "KKKK") + "\tNM:i:0",
    ]
    out = str(tmp_path / "out")
    counts = short.filter_reads(iter(stream), _bins(tmp_path), out, strict=2, permissive=5)
    # Only b pairs: a's first mate was displaced before its own second mate arrived.
    assert counts["recruited"] == 1
    assert counts["unpaired"] == 2
    assert _read(os.path.join(out, "bin_001.strict_1.fastq")) == "@b/1\nACGT\n+\nJJJJ\n"
    printed = capsys.readouterr().out
    assert "had no mate next to them" in printed
    assert "samtools collate" in printed


def test_a_stream_an_aligner_wrote_draws_no_pairing_warning(tmp_path, capsys):
    stream = [
        _COLS % ("a", 0x40, "ACGT", "JJJJ") + "\tNM:i:0",
        _COLS % ("a", 0x80, "TTTT", "KKKK") + "\tNM:i:0",
    ]
    counts = short.filter_reads(
        iter(stream), _bins(tmp_path), str(tmp_path / "out"), strict=2, permissive=5
    )
    assert counts["unpaired"] == 0
    assert "WARNING" not in capsys.readouterr().out
