"""Intersect two or more bin sets: the hybrid bins of MetaWrap1's refinement method.

A contig is kept only if every input bin set puts it in a bin. Kept contigs are grouped by their
tuple of bin assignments, one assignment per set, and each group of at least ``-ms`` bp becomes a
refined bin. This is the method of Binning_refiner (Song and Thomas 2017, Bioinformatics 33:1873),
which MetaWrap1 and MetaWrap2 up to 2.1.12 ran from a vendored copy. This module is MetaWrap2's
own implementation of it and takes the same arguments.

Output, under ``-o``:

- ``Refined/Refined_<n>.fasta``: the refined bins, numbered in the order of their sorted
  assignment tuples.
- ``Refined_bins_sources_and_length.txt``: each refined bin, its length and the input bins it
  came from.
- ``Refined_bins_contigs.txt``: each refined bin and its contigs.
- ``GoogleVis_Sankey_<size>Mbp.csv``: source-to-source flows for a Sankey plot.

The output matches the vendored Binning_refiner of 2.1.12 byte for byte when its ``sort`` ran
in the C locale. Under other locales ``sort`` could order the tuples, and so number the bins,
differently; here the order is always by code point.
"""

from __future__ import annotations

import argparse
import glob
import os
import shutil
import sys
from itertools import pairwise
from typing import Dict, Iterator, List, Optional, Sequence, Tuple

#: Joins a bin set's name and a bin's name into the label that identifies the bin.
SEPARATOR = "__"
#: Width of the sequence lines in the refined bins.
LINE_WIDTH = 60
DEFAULT_MIN_SIZE = 524288


def _parse_args(argv: Optional[Sequence[str]]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="intersect_bins", description="Intersect bin sets into refined (hybrid) bins."
    )
    parser.add_argument("-1", dest="first", help="first bin folder")
    parser.add_argument("-2", dest="second", help="second bin folder")
    parser.add_argument("-3", dest="third", help="third bin folder")
    parser.add_argument(
        "-i",
        action="append",
        default=[],
        dest="bins",
        help="a bin folder; repeat once per bin set (alternative to -1/-2/-3)",
    )
    parser.add_argument("-o", required=True, dest="out", help="output folder")
    parser.add_argument(
        "-ms",
        type=int,
        default=DEFAULT_MIN_SIZE,
        dest="min_size",
        help="minimum size of a refined bin in bp (default %d, 0.5 Mbp)" % DEFAULT_MIN_SIZE,
    )
    return parser.parse_args(argv)


def _folders(args: argparse.Namespace) -> List[str]:
    """The input folders in assignment order: -1/-2/-3, then each new -i folder as given."""
    folders: List[str] = []
    for folder in [args.first, args.second, args.third] + list(args.bins):
        if folder is None:
            continue
        folder = folder.rstrip("/") or folder
        if folder not in folders:
            folders.append(folder)
    return folders


def _read_fasta(path: str) -> Iterator[Tuple[str, str]]:
    """``(id, sequence)`` per record: the id is the header up to its first whitespace."""
    name: Optional[str] = None
    parts: List[str] = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                fields = line[1:].split(None, 1)
                name = fields[0] if fields else ""
                parts = []
            elif name is not None:
                parts.append(line.strip().replace(" ", ""))
    if name is not None:
        yield name, "".join(parts)


def _write_record(fh, name: str, seq: str) -> None:
    fh.write(">%s\n" % name)
    for start in range(0, len(seq), LINE_WIDTH):
        fh.write(seq[start : start + LINE_WIDTH] + "\n")


def _bins_of(folder: str) -> List[str]:
    """The bin files of *folder*, which must share one extension."""
    names = sorted(os.path.basename(p) for p in glob.glob(os.path.join(folder, "*.fa*")))
    if not names:
        sys.exit("No input bins found in the %s folder; check the path." % folder)
    if len({os.path.splitext(n)[1] for n in names}) > 1:
        sys.exit(
            "The %s bins have different file extensions; use one extension (fa, fas or fasta) "
            "for all bins in a folder." % folder
        )
    return names


def intersect(folders: Sequence[str], out: str, min_size: int = DEFAULT_MIN_SIZE) -> int:
    """Write the refined bins of *folders* under *out* and return how many there are."""
    if len(folders) < 2:
        sys.exit("Need at least two bin sets to refine; got %d" % len(folders))
    bins = {folder: _bins_of(folder) for folder in folders}

    #: contig -> {folder: label of the folder's bin holding it}; a contig in two bins of one set
    #: keeps the first in name order.
    assignments: Dict[str, Dict[str, str]] = {}
    lengths: Dict[str, int] = {}
    #: The first folder's sequences, in the order its bins and their records are read below.
    sequences: Dict[str, str] = {}
    ambiguous = 0
    for folder in folders:
        for name in bins[folder]:
            label = folder + SEPARATOR + os.path.splitext(name)[0]
            for contig, seq in _read_fasta(os.path.join(folder, name)):
                held = assignments.setdefault(contig, {})
                if folder in held:
                    ambiguous += 1
                else:
                    held[folder] = label
                lengths[contig] = len(seq)
        if folder == folders[0]:
            # Sequences come from the first set, read in the order of "<folder>_<bin>.fasta",
            # the order in which Binning_refiner concatenated that set's bins.
            order = sorted(
                bins[folder], key=lambda n: "%s_%s.fasta" % (folder, os.path.splitext(n)[0])
            )
            for name in order:
                for contig, seq in _read_fasta(os.path.join(folder, name)):
                    sequences.setdefault(contig, seq)
    if ambiguous:
        print(
            "%d contig(s) are in more than one bin of the same bin set; for that set the first "
            "of its bins in name order was used" % ambiguous
        )

    rows = sorted(
        "%s\t%s\t%d" % ("\t".join(held[f] for f in folders), contig, lengths[contig])
        for contig, held in assignments.items()
        if len(held) == len(folders)
    )
    groups: List[Tuple[List[str], List[str], int]] = []
    for row in rows:
        fields = row.split("\t")
        sources, contig, length = fields[:-2], fields[-2], int(fields[-1])
        if groups and groups[-1][0] == sources:
            groups[-1][1].append(contig)
            groups[-1] = (sources, groups[-1][1], groups[-1][2] + length)
        else:
            groups.append((sources, [contig], length))
    refined = [g for g in groups if g[2] >= min_size]

    if os.path.isdir(out):
        shutil.rmtree(out)
    os.makedirs(os.path.join(out, "Refined"))
    mbp = float("%.2f" % (min_size / (1024 * 1024)))
    with (
        open(os.path.join(out, "Refined_bins_sources_and_length.txt"), "w") as sizes,
        open(os.path.join(out, "Refined_bins_contigs.txt"), "w") as members,
        open(os.path.join(out, "GoogleVis_Sankey_%sMbp.csv" % mbp), "w") as sankey,
    ):
        sankey.write("C1,C2,Length (Mbp)\n")
        for n, (sources, contigs, length) in enumerate(refined, 1):
            name = "Refined_%d" % n
            sizes.write("%s\t%dbp\t%s\n" % (name, length, "\t".join(sources)))
            members.write("%s\n%s\n" % (name, "\t".join(contigs)))
            length_mbp = float("%.2f" % (length / (1024 * 1024)))
            sankey.writelines(
                "%s,%s,%s\n" % (left, right, length_mbp) for left, right in pairwise(sources)
            )
            wanted = set(contigs)
            with open(os.path.join(out, "Refined", name + ".fasta"), "w") as fh:
                for contig, seq in sequences.items():
                    if contig in wanted:
                        _write_record(fh, contig, seq)
    print("The number of refined bins: %d" % len(refined))
    return len(refined)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _parse_args(argv)
    folders = _folders(args)
    print("Specified %d input bin sets: %s" % (len(folders), " ".join(folders)))
    intersect(folders, args.out.rstrip("/") or args.out, args.min_size)
    return 0


if __name__ == "__main__":
    sys.exit(main())
