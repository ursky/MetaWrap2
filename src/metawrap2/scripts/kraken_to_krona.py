"""Collapse a translated KRAKEN2 file into the tab-delimited weight/taxonomy KRONA format.

Ported from MetaWrap1's ``kraken_to_krona.py``. SPAdes-style contig headers carry their length
and coverage, so they are weighted by length*coverage; everything else (reads, and contigs from
MEGAHIT, Flye or any other assembler) is weighted 1. The taxonomy lineage is expanded from ``;``
to tab separators as ``ktImportText`` expects.

Rows Kraken2 left unclassified keep their weight under :data:`UNCLASSIFIED`, so the kronagram's
percentages are shares of the whole sample. Dropping them made every taxon's share a share of the
classified fraction only, which overstates all of them in a sample Kraken2 classified poorly.
"""

from __future__ import annotations

import sys
from itertools import pairwise
from typing import IO, Dict, Optional, Tuple

from ..io.stream import stream_file

#: Label for rows with no lineage, so they are a wedge rather than missing weight.
UNCLASSIFIED = "unclassified"


def spades_weight(name: str) -> Optional[float]:
    """length*coverage from a SPAdes-style ``NODE_x_length_L_cov_C`` header, else None.

    The two fields are read by name, not by position, because a header that merely happens to
    hold ``length`` and six underscore-separated fields made ``float()`` raise.
    """
    fields = name.split("_")
    values: Dict[str, str] = {}
    for key, value in pairwise(fields):
        if key in ("length", "cov") and key not in values:
            values[key] = value
    if "length" not in values or "cov" not in values:
        return None
    try:
        return float(values["length"]) * float(values["cov"])
    except ValueError:
        return None


def _parse_row(line: str) -> Optional[Tuple[str, int | float]]:
    """(tab-separated lineage, weight) for one translated row, or None for a blank line."""
    # rstrip only the newline: an unclassified row is `contig<TAB>` with an empty lineage, and
    # stripping the tab made it a one-field row that was dropped.
    cut = line.rstrip("\r\n").split("\t")
    if not cut or not cut[0].strip():
        return None
    name = cut[0]
    lineage = cut[1] if len(cut) > 1 else ""
    tax = "\t".join(lineage.split(";")) if lineage.strip() else UNCLASSIFIED
    weight = spades_weight(name)
    return tax, 1 if weight is None else weight


def to_krona(kraken2_file: str, out: IO) -> None:
    """Summarize *kraken2_file* into KRONA text rows written to *out*."""
    data: Dict[str, int | float] = {}
    with stream_file(kraken2_file) as fh:
        for line in fh:
            parsed = _parse_row(line)
            if parsed is None:
                continue
            tax, weight = parsed
            data[tax] = data.get(tax, 0) + weight

    for tax, weight in data.items():
        out.write(str(weight) + "\t" + tax + "\n")


def main(argv) -> int:
    to_krona(argv[0], sys.stdout)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
