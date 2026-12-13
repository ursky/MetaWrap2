"""Route read pairs to the bin they align to, at two stringencies, for reassembly.

Reads a SAM stream on stdin (``bwa mem`` against all bins concatenated) and writes, per bin,
four FASTQ files::

    <bin>.strict_1.fastq      <bin>.strict_2.fastq
    <bin>.permissive_1.fastq  <bin>.permissive_2.fastq

A pair is recruited to a bin when both mates name contigs in that bin and at least one of them
aligned (a pair with one mate off the end of a contig can help the assembler extend it). It goes
into the strict set if the aligned mates carry fewer than ``strict`` mismatches in total (SAM
``NM`` tags summed), and into the permissive set under the looser cutoff. ``reassemble_bins``
assembles both and keeps whichever CheckM scores best.

Whether a record aligned is read from the FLAG, and the mismatch sum counts only aligned mates.
(Taking both from the ``NM`` tag scored an unmapped mate as a perfect match and put half-aligned
pairs in the strict set.)

Reads that aligned in reverse are reverse-complemented (and their quality strings reversed)
so the FASTQ is in the original read orientation, which is what an assembler expects.

Usage (``reassemble_bins`` does this for you)::

    bwa mem -t 8 assembly.fa r1.fastq r2.fastq \\
      | python -m metawrap2.scripts.filter_reads_for_bin_reassembly \\
            original_bins/ reads_for_reassembly/ 2 5

Mates are the two records an aligner writes together, and a pair is yielded only when both name
the same read. ``bwa mem`` and ``minimap2`` write a template's records adjacently, so the check
never fires on the stream ``reassemble_bins`` pipes in here. Pairing used to be positional, which
on any other order paired a first mate with the next read's second mate (see :func:`iter_pairs`).

A rewrite of the original MetaWrap1 script with the same recruitment rules and output. Three
behaviours differ, each noted at its call site: SAM flags are tested with bitwise masks instead of
by indexing into ``bin(flag)`` (which raised IndexError on small flag values), contigs are matched
on their id instead of the whole header (so bins with tool-added header annotations still match),
and mates are paired on QNAME rather than on position.
"""

from __future__ import annotations

import os
import sys
from typing import Dict, Iterator, List, Optional, TextIO, Tuple

from ..constants import FASTA_EXTENSIONS
from ..io.seqio import contig_id, iter_fasta
from ..progress import bar
from ..sam import (
    FIRST_IN_PAIR,
    FLAG_FIELD,
    MANDATORY_FIELDS,
    NOT_THE_READ_ITSELF,
    QNAME,
    QUAL,
    REVERSE,
    RNAME,
    SECOND_IN_PAIR,
    SECONDARY,
    SEQ,
    SUPPLEMENTARY,
    UNMAPPED,
)
from ..sam import edit_distance as mismatches
from ..sam import is_aligned as aligned

# The FLAG bits this filter tests, from `metawrap2.sam` so that every module reading SAM tests the
# same bits. The names are kept because filter_nanopore_reads_for_bin_reassembly imports them.
FLAG_UNMAPPED = UNMAPPED
FLAG_REVERSE = REVERSE
FLAG_FIRST = FIRST_IN_PAIR
FLAG_SECOND = SECOND_IN_PAIR
FLAG_SECONDARY = SECONDARY
FLAG_SUPPLEMENTARY = SUPPLEMENTARY

#: Records that are not the read itself, and must not be turned back into a FASTQ record.
#:
#: A secondary alignment's SEQ is ``*`` (minimap2 writes this for every one, and ``-ax map-ont``
#: emits them by default), and a supplementary alignment's SEQ is only its hard-clipped piece. As
#: FASTQ they would become a one-character read and a truncated duplicate.
#:
#: Supplementary records also carry the first/second-mate bits ``iter_pairs`` pairs on, so one
#: would replace the real forward mate and be paired with the wrong reverse mate.
EXTRA_ALIGNMENT_FLAGS = NOT_THE_READ_ITSELF

_COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

STYLES = ("strict", "permissive")


def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def load_contig_bins(bin_folder: str) -> Dict[str, str]:
    """Map each contig id to the name of the bin that contains it.

    Keyed on :func:`contig_id` (the header up to the first whitespace), which is also what a
    SAM reference name is, so a bin whose headers carry tool-added annotations (metaBAT2
    appends ``total_depth=..``) still matches its alignments.
    """
    contig_bins: Dict[str, str] = {}
    for filename in sorted(os.listdir(bin_folder)):
        if not filename.endswith(FASTA_EXTENSIONS):
            continue
        bin_name = os.path.splitext(filename)[0]
        for header, _seq in iter_fasta(os.path.join(bin_folder, filename)):
            contig_bins[contig_id(header)] = bin_name
    return contig_bins


def pair_mismatches(forward: List[str], reverse: List[str]) -> Optional[int]:
    """Edit distance summed over the mates that aligned, or None if one of them does not say.

    Only aligned mates are counted; an unmapped mate has no edit distance. If an aligned mate has
    no NM tag, the result is None and the pair cannot go into the strict set.
    """
    total = 0
    for fields in (forward, reverse):
        if not aligned(fields):
            continue
        nm = mismatches(fields)
        if nm is None:
            return None
        total += nm
    return total


def iter_pairs(
    stream: Iterator[str], unpaired: Optional[Dict[str, int]] = None
) -> Iterator[Tuple[List[str], List[str]]]:
    """Yield (forward_fields, reverse_fields) for each mate pair in a SAM stream.

    Header lines are skipped, as are secondary and supplementary alignments (see
    :data:`EXTRA_ALIGNMENT_FLAGS`). Records are paired by the FLAG's first/second-mate bits, tested
    with bitwise masks (the original indexed into ``bin(flag)``, which raises IndexError for small
    flag values).

    A pair is yielded only when the two records carry the same QNAME. ``bwa mem`` and
    ``minimap2`` write a template's records together, so on the stream this filter is given the
    check never fires and the pairs are the same ones as before. On any other order it is what
    keeps the mates together: pairing was positional, so a stream holding R1(a), R1(b), R2(a)
    yielded R1(b) with R2(a) and wrote that chimera to a bin's FASTQ, with R1(a) and R2(b)
    dropped.

    *unpaired* counts, by reason, the records that did not become part of a pair, for a caller that
    wants to report them. ``mate_out_of_order`` is a second-mate record whose QNAME does not match
    the held first-mate record, and ``no_mate`` is a first-mate record displaced by another before
    its own mate arrived.

    The split and the FLAG conversion are written out here rather than taken from
    :func:`metawrap2.sam.fields` and :func:`metawrap2.sam.flag`, which do the same thing. This loop
    runs once per alignment record in the library, and two more Python calls per record cost 8% of
    the filter's throughput on a 2 million pair stream, where the filter is what the pipeline waits
    for above twelve aligner threads. The field positions and flag bits are still the shared ones.
    """
    forward: Optional[List[str]] = None
    counts = unpaired if unpaired is not None else {}
    for line in stream:
        if not line or line[0] == "@":
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < MANDATORY_FIELDS:
            continue
        try:
            flag = int(fields[FLAG_FIELD])
        except ValueError:
            continue
        if flag & EXTRA_ALIGNMENT_FLAGS:
            continue
        if flag & FLAG_FIRST:
            if forward is not None:
                counts["no_mate"] = counts.get("no_mate", 0) + 1
            forward = fields
        elif flag & FLAG_SECOND:
            if forward is None:
                counts["no_mate"] = counts.get("no_mate", 0) + 1
            elif forward[QNAME] == fields[QNAME]:
                yield forward, fields
                forward = None
            else:
                counts["mate_out_of_order"] = counts.get("mate_out_of_order", 0) + 1
    if forward is not None:
        counts["no_mate"] = counts.get("no_mate", 0) + 1


def bin_for_pair(
    forward: List[str], reverse: List[str], contig_bins: Dict[str, str]
) -> Optional[str]:
    """The bin both mates belong to, or None if they disagree or are unbinned/unmapped."""
    f_ref, r_ref = forward[RNAME], reverse[RNAME]
    if f_ref == "*" and r_ref == "*":
        return None
    if f_ref == r_ref:
        return contig_bins.get(f_ref)
    f_bin, r_bin = contig_bins.get(f_ref), contig_bins.get(r_ref)
    if f_bin is not None and f_bin == r_bin:
        return f_bin
    return None


def as_fastq(fields: List[str], mate: int) -> str:
    """One FASTQ record for a SAM line, restored to the original read orientation."""
    seq, qual = fields[SEQ], fields[QUAL]
    if int(fields[FLAG_FIELD]) & FLAG_REVERSE:
        seq = reverse_complement(seq)
        qual = qual[::-1]
    return "@%s/%d\n%s\n+\n%s\n" % (fields[QNAME], mate, seq, qual)


class BinWriters:
    """Lazily-opened output handles: four files per bin, closed together at the end.

    Files are opened on first use, so only bins that recruited reads get handles.
    ``reassemble_bins`` raises the open-file limit first, because many bins need thousands of
    handles at once.
    """

    def __init__(self, out_dir: str):
        self.out_dir = out_dir
        self._handles: Dict[Tuple[str, str, int], TextIO] = {}

    def write(self, bin_name: str, style: str, mate: int, record: str) -> None:
        key = (bin_name, style, mate)
        handle = self._handles.get(key)
        if handle is None:
            path = os.path.join(self.out_dir, "%s.%s_%d.fastq" % (bin_name, style, mate))
            handle = open(path, "w")  # noqa: SIM115 - closed together in close()
            self._handles[key] = handle
        handle.write(record)

    def close(self) -> None:
        for handle in self._handles.values():
            handle.close()
        self._handles.clear()

    @property
    def bins(self) -> int:
        return len({key[0] for key in self._handles})


def filter_reads(
    sam_stream: Iterator[str], bin_folder: str, out_dir: str, strict: int, permissive: int
) -> Dict[str, int]:
    """Route pairs from *sam_stream* into per-bin FASTQ files. Returns simple counts."""
    print("loading contig to bin mappings...")
    contig_bins = load_contig_bins(bin_folder)
    print("%d contigs across %d bins" % (len(contig_bins), len(set(contig_bins.values()))))

    os.makedirs(out_dir, exist_ok=True)
    writers = BinWriters(out_dir)
    counts = {"pairs": 0, "recruited": 0, "strict": 0, "permissive": 0}

    print("Parsing the sam stream and routing reads to the bin they aligned to...")
    unpaired: Dict[str, int] = {}
    try:
        # Reads every alignment in the library from a pipe, which can take a long time with no
        # other output, so show a progress bar.
        for forward, reverse in bar(
            iter_pairs(sam_stream, unpaired), desc="recruiting reads to bins", unit=" pair"
        ):
            counts["pairs"] += 1
            bin_name = bin_for_pair(forward, reverse, contig_bins)
            if bin_name is None:
                continue
            # At least one mate must have aligned. Not both: a pair with one mate off the end of a
            # contig can help the assembler extend it.
            if not (aligned(forward) or aligned(reverse)):
                continue
            counts["recruited"] += 1

            total = pair_mismatches(forward, reverse)
            r1, r2 = as_fastq(forward, 1), as_fastq(reverse, 2)
            if total is None:
                # Edit distance unknown: permissive set only.
                writers.write(bin_name, "permissive", 1, r1)
                writers.write(bin_name, "permissive", 2, r2)
                counts["permissive"] += 1
                continue
            if total < strict:
                writers.write(bin_name, "strict", 1, r1)
                writers.write(bin_name, "strict", 2, r2)
                counts["strict"] += 1
            if total < permissive:
                writers.write(bin_name, "permissive", 1, r1)
                writers.write(bin_name, "permissive", 2, r2)
                counts["permissive"] += 1
    finally:
        print("closing files")
        writers.close()

    out_of_order = unpaired.get("mate_out_of_order", 0)
    orphans = unpaired.get("no_mate", 0)
    if out_of_order or orphans:
        # An aligner writes a template's records together, so a count here means the stream was
        # reordered on the way in (a sorted SAM replayed into the filter, for instance) and those
        # reads were left out of every bin. They used to be paired with whichever mate record came
        # next, which put a chimeric pair in a bin's FASTQ.
        print(
            "WARNING: %d record(s) had no mate next to them in the stream and %d second mate(s) "
            "named a different read than the first mate held, so those reads were not recruited. "
            "This filter pairs the records an aligner writes together; a SAM sorted or regrouped "
            "between the aligner and here has to be put back in aligner order (samtools collate) "
            "before its pairs can be recruited." % (orphans, out_of_order)
        )
    counts["unpaired"] = orphans + out_of_order
    print(
        "Finished splitting reads! %d pairs seen, %d recruited to a bin "
        "(%d strict, %d permissive)"
        % (counts["pairs"], counts["recruited"], counts["strict"], counts["permissive"])
    )
    return counts


def main(argv: Optional[List[str]] = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if len(argv) != 4:
        sys.stderr.write(
            "usage: bwa mem ... | python -m metawrap2.scripts."
            "filter_reads_for_bin_reassembly <bin folder> <output dir> "
            "<strict mismatch cutoff> <permissive mismatch cutoff>\n"
        )
        return 2
    bin_folder, out_dir, strict, permissive = argv[0], argv[1], int(argv[2]), int(argv[3])
    filter_reads(sys.stdin, bin_folder, out_dir, strict, permissive)
    return 0


if __name__ == "__main__":
    sys.exit(main())
