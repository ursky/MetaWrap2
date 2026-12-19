"""Circular contigs from a long-read assembly, and the complete circular bin tier.

`assembly` writes :data:`TABLE_NAME` beside ``final_assembly.fasta`` for a long-read assembly: one
row per contig in the final assembly, with whether the assembler called it circular. metaFlye,
metaMDBG and myloasm each mark this differently (see :data:`metawrap2.longreads.ASSEMBLERS`); the
table holds the assembler's own call and a yes/no read of it. A short-read assembly writes no
table, since MEGAHIT and metaSPAdes make no such call.

`bin_refinement -a final_assembly.fasta` reads the table when it is there and appends
:data:`STATS_COLUMNS` to the final bin set's ``.stats.tsv``:

* ``circular``: the bin is one contig and the assembler called that contig circular.
* ``complete_circular``: ``circular``, plus the near-complete thresholds of
  :data:`metawrap2.benchmark.scoring.QUALITY_TIERS` (completeness >= 90, contamination <= 5), plus
  a GUNC pass where GUNC ran. A GUNC fail gives ``no``; a ``pending`` GUNC cell gives a blank
  cell, as an unscored bin is not a pass.

The column sits beside ``quality_tier``, and no existing tier is changed: a complete circular bin
is still counted as near-complete. Without a table the columns are not written.

A circular contig that passes 90/5 is a strong sign of a closed genome, though not proof of one: an
assembler can close a contig through a collapsed repeat, and completeness is estimated from marker
genes. The call is the assembler's, and MetaWrap2 does not check it.
"""

from __future__ import annotations

import os
from typing import Dict, Iterable, List, Mapping, NamedTuple, Optional, Sequence

from .benchmark.scoring import QUALITY_TIERS
from .constants import TSV_SUFFIX, bin_label
from .io.seqio import contig_id, fasta_files, iter_fasta
from .utils import write_rows_atomic

#: Written beside ``final_assembly.fasta`` by a long-read assembly.
TABLE_NAME = "contig_circularity" + TSV_SUFFIX

#: Its columns. ``assembler_call`` is the assembler's own value (``Y``, ``yes``, ``possibly``...).
TABLE_COLUMNS = ("contig", "length", "circular", "assembler_call", "assembler")

#: The columns :func:`annotate_stats` appends to a ``.stats.tsv``, in this order.
STATS_COLUMNS = ("circular", "complete_circular")

#: The tier's name, as written in counts and the docs.
TIER = "complete_circular"

#: The near-complete thresholds the tier builds on.
_NC_NAME, MIN_COMPLETENESS, MAX_CONTAMINATION = QUALITY_TIERS[0]

YES = "yes"
NO = "no"
BLANK = ""


class ContigCall(NamedTuple):
    """One row of :data:`TABLE_NAME`."""

    contig: str
    length: int
    circular: bool
    assembler_call: str
    assembler: str


def write_table(path: str, calls: Iterable[ContigCall]) -> int:
    """Write the circularity table; return the number of circular contigs in it."""
    rows: List[List[str]] = [list(TABLE_COLUMNS)]
    circular = 0
    for call in calls:
        circular += call.circular
        rows.append(
            [
                call.contig,
                str(call.length),
                YES if call.circular else NO,
                call.assembler_call,
                call.assembler,
            ]
        )
    write_rows_atomic(path, rows)
    return circular


def read_table(path: str) -> Dict[str, bool]:
    """``contig -> circular`` from a table :func:`write_table` wrote."""
    calls: Dict[str, bool] = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        contig_at = header.index("contig")
        circular_at = header.index("circular")
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) > max(contig_at, circular_at) and fields[contig_at]:
                calls[fields[contig_at]] = fields[circular_at].strip().lower() == YES
    return calls


def table_beside(assembly: Optional[str]) -> Optional[str]:
    """The circularity table in *assembly*'s directory, or None when there is none."""
    if not assembly:
        return None
    path = os.path.join(os.path.dirname(os.path.abspath(assembly)), TABLE_NAME)
    return path if os.path.isfile(path) else None


def bin_contigs(bins_dir: str) -> Dict[str, List[str]]:
    """``bin label -> contig names`` for every bin FASTA in *bins_dir*."""
    return {
        bin_label(os.path.basename(path)): [contig_id(header) for header, _seq in iter_fasta(path)]
        for path in fasta_files(bins_dir)
    }


def single_circular(contigs: Sequence[str], circular: Mapping[str, bool]) -> bool:
    """Whether a bin is one contig the assembler called circular."""
    return len(contigs) == 1 and circular.get(contigs[0], False)


def _number(raw: Optional[str]) -> Optional[float]:
    try:
        return float(raw) if raw not in (None, "") else None
    except ValueError:
        return None


def complete_circular(
    is_single_circular: bool,
    completeness: Optional[float],
    contamination: Optional[float],
    gunc_pass: Optional[str] = None,
) -> str:
    """``yes``, ``no`` or blank (undecided) for one bin.

    *gunc_pass* is the bin's ``gunc_pass`` cell, or None when GUNC did not run. ``no`` fails the
    bin; ``pending`` or any other cell that is not ``yes`` leaves it undecided.
    """
    if not is_single_circular:
        return NO
    if completeness is None or contamination is None:
        return BLANK
    if completeness < MIN_COMPLETENESS or contamination > MAX_CONTAMINATION:
        return NO
    if gunc_pass is None:
        return YES
    verdict = gunc_pass.strip().lower()
    if verdict == NO:
        return NO
    return YES if verdict == YES else BLANK


def annotate_stats(stats_path: str, bins_dir: str, circular: Mapping[str, bool]) -> int:
    """Append :data:`STATS_COLUMNS` to a ``.stats.tsv``; return how many bins are complete circular.

    The GUNC verdict is read from the table's ``gunc_pass`` column, so call this after GUNC has
    annotated it. Re-running overwrites the columns instead of adding them again.
    """
    if not os.path.isfile(stats_path):
        return 0
    with open(stats_path) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    if not rows:
        return 0
    header = list(rows[0])
    lowered = [name.strip().lower() for name in header]
    placed = []
    for column in STATS_COLUMNS:
        if column in lowered:
            placed.append(lowered.index(column))
        else:
            placed.append(len(header))
            header.append(column)
            lowered.append(column)
    circular_at, complete_at = placed
    completeness_at = lowered.index("completeness") if "completeness" in lowered else 1
    contamination_at = lowered.index("contamination") if "contamination" in lowered else 2
    gunc_at = lowered.index("gunc_pass") if "gunc_pass" in lowered else None

    members = bin_contigs(bins_dir)
    width = len(header)
    out: List[List[str]] = [header]
    complete = 0
    for row in rows[1:]:
        row = row + [""] * (width - len(row))
        one = single_circular(members.get(bin_label(row[0]), []), circular)
        row[circular_at] = YES if one else NO
        row[complete_at] = complete_circular(
            one,
            _number(row[completeness_at]),
            _number(row[contamination_at]),
            None if gunc_at is None else row[gunc_at],
        )
        complete += row[complete_at] == YES
        out.append(row)
    write_rows_atomic(stats_path, out)
    return complete
