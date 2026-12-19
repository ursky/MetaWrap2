"""Eukaryotic bins: the domain of each bin from Tiara's contig calls, and EukCC's scores for them.

CheckM2 and GUNC are trained on prokaryotic genomes, so their scores for a eukaryotic bin are not
meaningful. This module decides which bins are eukaryotic and reads EukCC's completeness and
contamination for those. Prokaryotic bins keep their CheckM2 scores; nothing here rewrites them.

Domain call
    Tiara classifies each contig of at least :data:`TIARA_MIN_LENGTH` bp (Tiara's own default) as
    eukarya, bacteria, archaea, prokarya, organelle or unknown. A bin's eukaryotic fraction is its
    eukarya plus organelle base pairs over the base pairs Tiara classified, ``unknown`` included.
    Organelle contigs count as eukaryotic because mitochondria and plastids come from eukaryotic
    cells. Contigs below the length cutoff are not classified and are left out of the fraction.

    A bin is ``eukaryote`` when that fraction is above :data:`DEFAULT_MIN_EUKARYOTIC_FRACTION`
    (``--min-eukaryotic-fraction``). The default of 0.5 is a choice: it is the smallest value at
    which the call is a majority of the classified sequence. It was not fitted to any data set.

Quality tier
    EukCC's completeness and contamination go through :func:`metawrap2.mimag.assess`, the same
    thresholds as the prokaryotic bins (>90/<5 high, >=50/<10 medium). No rRNA or tRNA search is
    run here, so a bin passing 90/5 is ``high_quality_unverified_rrna``. The column is named
    ``eukcc_quality_tier`` so it is not read as a CheckM2 tier.
"""

from __future__ import annotations

import csv
import os
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Tuple

from .constants import FASTA_EXTENSIONS
from .mimag import MimagTag, assess

#: Tiara's default ``--min_len``. Shorter sequences are left out of its output.
TIARA_MIN_LENGTH = 3000

#: The header Tiara 1.0.3 writes without ``--probabilities``.
TIARA_COLUMNS = ("sequence_id", "class_fst_stage", "class_snd_stage")

#: Tiara's first-stage classes, grouped for the domain call.
EUKARYOTIC_CLASSES = frozenset({"eukarya"})
ORGANELLE_CLASSES = frozenset({"organelle"})
PROKARYOTIC_CLASSES = frozenset({"bacteria", "archaea", "prokarya"})

#: A bin is eukaryotic when its eukaryotic fraction is above this. See the module docstring.
DEFAULT_MIN_EUKARYOTIC_FRACTION = 0.5

#: The ``domain`` values.
EUKARYOTE = "eukaryote"
PROKARYOTE = "prokaryote"
#: Neither eukaryotic nor prokaryotic sequence is above the threshold (mostly ``unknown``).
MIXED = "mixed"
#: No contig in the bin was long enough for Tiara to classify.
UNCLASSIFIED = "unclassified"

#: EukCC 2.3.1's per-bin tables from ``eukcc folder``. Bins whose chosen marker set is not of good
#: quality go to the second one, with the same columns.
EUKCC_TABLE = "eukcc.tsv"
EUKCC_POOR_TABLE = "bad_quality.tsv"
EUKCC_COLUMNS = ("bin", "completeness", "contamination", "ncbi_lng", "ncbi_lng_names")

#: ``eukcc_marker_set`` values: the marker set EukCC chose was of good quality, was not, or EukCC
#: gave no estimate (no marker set, or no proteins predicted).
MARKER_SET_GOOD = "good"
MARKER_SET_POOR = "poor"
MARKER_SET_NONE = "none"

#: ``eukcc_quality_tier`` for a bin that is not eukaryotic and so was not given to EukCC.
NOT_ASSESSED = "not_assessed"

#: Columns of the per-bin table, in order.
BIN_COLUMNS = (
    "bin",
    "length",
    "classified_bp",
    "eukaryotic_bp",
    "organelle_bp",
    "prokaryotic_bp",
    "eukaryotic_fraction",
    "domain",
    "eukcc_completeness",
    "eukcc_contamination",
    "eukcc_marker_set",
    "eukcc_lineage",
    "eukcc_quality_tier",
    "metaeuk_proteins",
)


def parse_tiara(path: str) -> Dict[str, str]:
    """``{sequence_id: first-stage class}`` from a Tiara output table.

    Tiara writes the whole FASTA description as ``sequence_id``; it is cut at the first whitespace
    so it matches :func:`metawrap2.io.seqio.contig_id`. Raises ValueError on a table that does not
    start with Tiara's header.
    """
    calls: Dict[str, str] = {}
    with open(path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader, None)
        if header is None:
            return calls
        if tuple(header[: len(TIARA_COLUMNS)]) != TIARA_COLUMNS:
            raise ValueError("%s does not start with Tiara's header %s" % (path, TIARA_COLUMNS))
        for row in reader:
            if len(row) < 2 or not row[0]:
                continue
            calls[row[0].split()[0]] = row[1]
    return calls


@dataclass(frozen=True)
class BinDomain:
    """One bin's base pairs by Tiara class, and its domain call."""

    bin: str
    length: int
    classified_bp: int
    eukaryotic_bp: int
    organelle_bp: int
    prokaryotic_bp: int

    @property
    def eukaryotic_fraction(self) -> Optional[float]:
        """Eukarya plus organelle bp over classified bp, or None when nothing was classified."""
        if not self.classified_bp:
            return None
        return (self.eukaryotic_bp + self.organelle_bp) / self.classified_bp

    def domain(self, min_fraction: float = DEFAULT_MIN_EUKARYOTIC_FRACTION) -> str:
        fraction = self.eukaryotic_fraction
        if fraction is None:
            return UNCLASSIFIED
        if fraction > min_fraction:
            return EUKARYOTE
        if self.prokaryotic_bp / self.classified_bp > min_fraction:
            return PROKARYOTE
        return MIXED


def bin_domain(name: str, contigs: Iterable[Tuple[str, int]], calls: Dict[str, str]) -> BinDomain:
    """Sum *contigs* (``(contig_id, length)``) by their Tiara class in *calls*."""
    length = classified = eukaryotic = organelle = prokaryotic = 0
    for contig, size in contigs:
        length += size
        call = calls.get(contig)
        if call is None:
            continue
        classified += size
        if call in EUKARYOTIC_CLASSES:
            eukaryotic += size
        elif call in ORGANELLE_CLASSES:
            organelle += size
        elif call in PROKARYOTIC_CLASSES:
            prokaryotic += size
    return BinDomain(name, length, classified, eukaryotic, organelle, prokaryotic)


@dataclass(frozen=True)
class EukccScore:
    """EukCC's estimate for one bin. Completeness and contamination are None when it gave none."""

    completeness: Optional[float]
    contamination: Optional[float]
    marker_set: str
    lineage: str


def _number(raw: str) -> Optional[float]:
    try:
        return float(raw)
    except (TypeError, ValueError):
        return None


def bin_stem(name: str) -> str:
    """A bin file name without its FASTA extension (and EukCC's ``metaeuk_`` prefix)."""
    name = name.removeprefix("metaeuk_")
    name = name.removesuffix(".gz")
    root, ext = os.path.splitext(name)
    return root if ext.lower() in FASTA_EXTENSIONS else name


def parse_eukcc(outdir: str) -> Dict[str, EukccScore]:
    """``{bin stem: score}`` from ``eukcc folder``'s two result tables in *outdir*.

    Empty when neither table exists. A bin with ``NA`` for both values gets marker set ``none``.
    """
    scores: Dict[str, EukccScore] = {}
    for table, marker_set in ((EUKCC_TABLE, MARKER_SET_GOOD), (EUKCC_POOR_TABLE, MARKER_SET_POOR)):
        path = os.path.join(outdir, table)
        if not os.path.isfile(path):
            continue
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if not row.get("bin"):
                    continue
                completeness = _number(row.get("completeness", ""))
                contamination = _number(row.get("contamination", ""))
                unscored = completeness is None or contamination is None
                lineage = row.get("ncbi_lng_names") or ""
                scores[bin_stem(row["bin"])] = EukccScore(
                    completeness,
                    contamination,
                    MARKER_SET_NONE if unscored else marker_set,
                    "" if lineage == "NA" else lineage,
                )
    return scores


def _fmt(value: Optional[float], digits: int = 2) -> str:
    return "" if value is None else "%.*f" % (digits, value)


def bin_row(
    domain: BinDomain,
    min_fraction: float,
    score: Optional[EukccScore],
    proteins: Optional[int] = None,
) -> Dict[str, str]:
    """One row of the per-bin table.

    *score* is None for a bin EukCC did not report on. For a eukaryotic bin that gives tier
    ``unscored``; for any other bin, ``not_assessed``.
    """
    call = domain.domain(min_fraction)
    if call != EUKARYOTE:
        tier = NOT_ASSESSED
    elif score is None:
        tier = MimagTag.UNSCORED.value
    else:
        tier = assess(domain.bin, score.completeness, score.contamination).tag.value
    return {
        "bin": domain.bin,
        "length": str(domain.length),
        "classified_bp": str(domain.classified_bp),
        "eukaryotic_bp": str(domain.eukaryotic_bp),
        "organelle_bp": str(domain.organelle_bp),
        "prokaryotic_bp": str(domain.prokaryotic_bp),
        "eukaryotic_fraction": _fmt(domain.eukaryotic_fraction, 4),
        "domain": call,
        "eukcc_completeness": _fmt(score.completeness) if score else "",
        "eukcc_contamination": _fmt(score.contamination) if score else "",
        "eukcc_marker_set": score.marker_set if score else "",
        "eukcc_lineage": score.lineage if score else "",
        "eukcc_quality_tier": tier,
        "metaeuk_proteins": "" if proteins is None else str(proteins),
    }


def count_proteins(path: str) -> int:
    """Number of FASTA records in *path* (MetaEuk's ``.fas`` protein file); 0 if it is absent."""
    if not os.path.isfile(path):
        return 0
    with open(path) as fh:
        return sum(1 for line in fh if line.startswith(">"))


def write_table(path: str, rows: List[Dict[str, str]]) -> None:
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=BIN_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
