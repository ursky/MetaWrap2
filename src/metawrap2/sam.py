"""SAM record primitives: the FLAG bits, which records count, reference span and edit distance.

Five modules read SAM records, and each one used to spell out the FLAG bits it tested as its own
hex literals: :mod:`metawrap2.depth`, :mod:`metawrap2.scripts.filter_reads_for_bin_reassembly`,
:mod:`metawrap2.scripts.filter_nanopore_reads_for_bin_reassembly`,
:mod:`metawrap2.scripts.sam_to_fastq` and :mod:`metawrap2.scripts.blobology.gc_cov_annotate`. Two
of them define a coverage: the depth table excludes a flag set and counts what htslib piles up, and
the blobplot excludes a flag set and sums a reference span per record. Both read
:data:`EXCLUDED_FROM_DEPTH`, so the two coverages count the same records.

The flag sets are here so that a change to one of them is a change to all of them.
"""

from __future__ import annotations

import re
from typing import List, Optional, Sequence

#: This segment did not align.
UNMAPPED = 0x4
#: The read aligned to the reverse strand, so SAM stores its reverse complement and the reversed
#: quality string.
REVERSE = 0x10
#: First segment of the template.
FIRST_IN_PAIR = 0x40
#: Last segment of the template.
SECOND_IN_PAIR = 0x80
#: An additional alignment of a read that already has a primary one. SEQ is often ``*``.
SECONDARY = 0x100
#: The record failed the platform's quality checks.
QC_FAIL = 0x200
#: PCR or optical duplicate.
DUPLICATE = 0x400
#: Part of a chimeric alignment. SEQ is hard-clipped to the piece this record covers.
SUPPLEMENTARY = 0x800

#: Records that do not carry the read as it was sequenced, so they cannot be written back as FASTQ.
#:
#: A secondary alignment's SEQ is ``*`` (minimap2 writes this for every one, and ``-ax map-ont``
#: emits them by default) and a supplementary alignment's SEQ is only its hard-clipped piece. As
#: FASTQ they would become a one-character read and a truncated duplicate. Supplementary records
#: also carry the mate bits, so one can take the place of the real mate in a positionally paired
#: stream.
NOT_THE_READ_ITSELF = SECONDARY | SUPPLEMENTARY

#: The flag set the depth table excludes, passed to ``samtools depth -G``, and the set the blobplot's
#: coverage column excludes.
#:
#: The primary record of a multi-mapping read still counts, so each read contributes once.
#: Supplementary records are not in the set, and ``samtools depth`` counts them: a chimeric read's
#: two pieces cover two regions of the reference, and each piece is coverage of the region it
#: aligned to. The primary record clips the part of the read that the supplementary record aligns,
#: so the two records cover different bases of the read.
#:
#: The blobplot excluded supplementary records as well until 2.1.12. On 40,000 read pairs simulated
#: from a 400 kb genome cut into 36 contigs and aligned with ``bwa mem``, excluding them put the
#: blobplot's coverage a median 0.27% and at most 2.6% below ``samtools depth -G 1796`` summed over
#: each contig (0.8% of records supplementary); with 2% of first mates made chimeric, a median
#: 0.67% and at most 2.8% (1.8% supplementary). The largest gap was on the shortest contig, 1,571
#: bp. Counting them, the two agreed on every contig of both alignments.
EXCLUDED_FROM_DEPTH = UNMAPPED | SECONDARY | QC_FAIL | DUPLICATE

#: CIGAR operations that cover a reference base with a read base: match, equal, mismatch.
#:
#: I and P consume no reference. D and N consume reference but carry no read base, and
#: ``samtools depth`` does not count them either, so leaving them out keeps a span on the same
#: scale as the depth table. ``=`` and ``X`` are here because an aligner run with ``--eqx`` writes
#: no M at all, which gave every contig a span of zero.
_SPAN_OPERATIONS = re.compile(r"(\d+)[M=X]")

#: Complement of every IUPAC nucleotide code, upper and lower case, for the three converters that
#: write a reverse-strand record back as the read that was sequenced.
#:
#: SAM stores a reverse-strand read as its reverse complement, so a base the table does not know
#: comes out of the conversion uncomplemented: before 2.1.12 the reassembly filters used a table of
#: ``ACGTacgtNn`` only, and an ``R`` on a reverse-strand read was written back as ``R`` where the
#: read had ``Y``. ``S``, ``W`` and ``N`` are their own complements, and are listed so that the table
#: names every code. ``U`` is complemented to ``A``. Any other character maps to itself.
COMPLEMENT = str.maketrans(
    "ACGTURYSWKMBDHVNacgturyswkmbdhvn",
    "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn",
)


def reverse_complement(seq: str) -> str:
    """Reverse complement of *seq* under :data:`COMPLEMENT`."""
    return seq.translate(COMPLEMENT)[::-1]


#: Field positions in an alignment record, counting from zero. The FLAG column is ``FLAG_FIELD`` so
#: that it does not read as one of the flag bits above.
QNAME, FLAG_FIELD, RNAME, POS, MAPQ, CIGAR, SEQ, QUAL = 0, 1, 2, 3, 4, 5, 9, 10
#: Optional fields start here, so ``NM`` is looked for from this position on.
FIRST_OPTIONAL = 11

#: Fields an alignment record has before its optional ones. A line with fewer is not a record.
MANDATORY_FIELDS = 11


def fields(line: str) -> List[str]:
    """Split one SAM *line* into its fields, trailing newline removed."""
    return line.rstrip("\n").split("\t")


def flag(record: Sequence[str]) -> Optional[int]:
    """FLAG for *record*, or None where the second field is not a number.

    None rather than a sentinel, because every sentinel is also a flag value: -1 has every bit set,
    so a header line would test as unmapped, and 0 is a valid flag.
    """
    try:
        return int(record[FLAG_FIELD])
    except (IndexError, ValueError):
        return None


def is_aligned(record: Sequence[str]) -> bool:
    """True when *record* aligned, from the FLAG's unmapped bit.

    The reference name is not enough: SAM allows an unmapped mate to be placed at its mate's
    reference, and bwa does so. A missing ``NM`` tag is not enough either, since only some aligners
    write one on every aligned record.
    """
    bits = flag(record)
    return bits is not None and not bits & UNMAPPED


def reference_span(cigar: str) -> int:
    """Bases of the reference that *cigar* covers with a read base.

    This is the per-record quantity the blobplot's coverage column sums. See
    :data:`_SPAN_OPERATIONS` for which operations count.
    """
    return sum(int(length) for length in _SPAN_OPERATIONS.findall(cigar))


def edit_distance(record: Sequence[str]) -> Optional[int]:
    """The ``NM`` edit distance for *record*, or None when it carries no ``NM:i:`` tag.

    None rather than 0, because 0 means a perfect alignment and a caller using the distance as a
    cut-off has to tell the two apart.
    """
    for field in record[FIRST_OPTIONAL:]:
        if field.startswith("NM:i:"):
            return int(field.rpartition(":")[2])
    return None


def identity_expression(percent_identity: float) -> List[str]:
    """A ``samtools view`` filter expression keeping reads at or above *percent_identity*.

    Identity is ``1 - NM/qlen``, where NM counts mismatches and indel bases. A multiplication avoids
    division by zero, and ``[NM]`` makes a BAM without NM tags fail at the filter instead of
    passing every read.

    Open difference from jgi: ``qlen`` here is the CIGAR query length, including soft-clipped and
    inserted bases, while jgi's ``percentIdentity`` uses the aligned length. A 150 bp read with
    90 bp soft-clipped passes with ``NM <= 15`` over 60 aligned bases (about 75% identity), and
    minimap2 ``-ax sr`` soft-clips often, so the effective floor is looser than requested. The
    effect on means is small (Pearson 0.9992 against jgi over 210,632 CAMI2 contigs). Changing it
    would shift every depth table and binning result, so it needs a separate re-measurement.
    """
    if percent_identity <= 0:
        return []
    keep = (100.0 - percent_identity) / 100.0
    return ["-e", "[NM] <= (qlen * %g)" % keep]
