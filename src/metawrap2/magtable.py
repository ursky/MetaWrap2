"""One row per genome, joined from the tables a finished run already wrote.

Completeness and contamination are in ``<bins>.stats.tsv``, the chimerism verdict in GUNC's
report, the lineage in ``classify_bins``' two-column file and per-sample abundance in
``quant_bins``' matrix. This module joins them.

No values are computed. Every cell is copied from a pipeline output, so the GC column stays the
fraction CheckM writes and is not converted to a percentage.

Rules:

* An absent measurement is blank, never zero. :data:`BLANK` is written for every measurement that
  was not made, since a 0 would read as a result.
* Every input is optional and no input drops a genome. A run without ``classify_bins`` gets an
  empty taxonomy column. A genome found only in the abundance matrix still gets a row.

Genome names are joined through :func:`metawrap2.constants.bin_label`, which maps
``bin_001.fasta``, ``bin.1.fa`` and ``bin_001`` to the same genome. A real run uses three of these
forms across the inputs (``bin.1`` in the stats table, ``bin.1.fa`` in the taxonomy file,
``bin_001`` in GUNC's report).
"""

from __future__ import annotations

import csv
import json
import os
import re
from typing import Dict, Iterator, List, Mapping, NamedTuple, Optional, Sequence, Tuple

from . import circular as _circular
from . import gunc as _gunc
from . import mimag as _mimag
from .benchmark.scoring import QUALITY_TIERS
from .constants import (
    CONTIGS_SUFFIX,
    STATS_SUFFIX,
    TSV_SUFFIX,
    bin_label,
    is_refined_bins_dirname,
    is_unbinned_name,
    refined_bins_dirname,
)
from .utils import flag_text, parse_flag

#: Value of an unmeasured cell: an empty string, which TSV readers treat as missing.
BLANK = ""

#: Columns of a ``.stats.tsv`` holding a yes/no verdict rather than a number or a label.
#:
#: :func:`read_stats` normalises them through :func:`metawrap2.utils.parse_flag`, so a table
#: another tool or a user's script wrote with ``True``/``False`` is counted like one MetaWrap2
#: wrote, and an unrecognised value stops the read instead of being counted as a failure.
FLAG_COLUMNS: Tuple[str, ...] = (_gunc.STATS_COLUMNS[1],)

#: File name of the table this module writes.
TABLE_NAME = "mag_table" + TSV_SUFFIX

#: Label for a genome scored below every tier, distinct from :data:`BLANK` ("not measured").
BELOW_TIERS = "below_medium_quality"

#: Prefix for ``quant_bins``' abundance columns. It marks the values as abundances (median contig
#: TPM for salmon, coverage for the depth route, a percentage of the sample for sylph and CoverM) and stops a sample
#: named e.g. "genome" or "n50" from colliding with a base column.
ABUNDANCE_PREFIX = "abundance."

#: Leftmost column when the table covers more than one bin set: the sample a row's bin set came
#: from, taken from the stats table's directory as ``metawrap2 run`` lays it out
#: (``BIN_REFINEMENT/sample_7/metawrap_70_10_bins.stats.tsv`` -> ``sample_7``). Omitted for a
#: single bin set.
SAMPLE_COLUMN = "sample"

#: Columns before the per-sample ones: name, size, quality, then taxonomy.
#:
#: The ``mimag_tag`` name comes from :data:`metawrap2.mimag.STATS_COLUMNS`, so it matches the
#: column ``mimag.annotate_stats`` appends to a ``.stats.tsv``.
BASE_COLUMNS: Tuple[str, ...] = (
    "genome",
    "size",
    "contigs",
    "n50",
    "gc",
    "completeness",
    "contamination",
    "quality_tier",
    _mimag.STATS_COLUMNS[0],
    "gunc_pass",
    "gunc_css",
    "taxonomy",
)

#: Written after ``quality_tier`` when any bin set's stats table has it, which only a long-read
#: assembly's bins do (:mod:`metawrap2.circular`). It is a separate column so ``quality_tier`` and
#: :func:`tier_counts` count every bin as before; a complete circular bin is also near-complete.
COMPLETE_CIRCULAR_COLUMN = _circular.STATS_COLUMNS[1]

#: Tier order for a distribution plot: best first, with :data:`BLANK` last under its own label,
#: so unscored genomes are shown.
TIER_ORDER: Tuple[str, ...] = tuple(name[len("bins_") :] for name, _c, _x in QUALITY_TIERS) + (
    BELOW_TIERS,
    BLANK,
)

#: Label for the :data:`BLANK` tier in a plot or a count.
NOT_MEASURED = "not measured"

#: Current suffixes mapped to the ones earlier runs wrote. Both are accepted so older output can be
#: read; the repo's reference run has ``metawrap_50_10_bins.stats`` and ``bin_abundance_table.tab``.
LEGACY_SUFFIX = {STATS_SUFFIX: ".stats", CONTIGS_SUFFIX: ".contigs", TSV_SUFFIX: ".tab"}

#: ``classify_bins``' per-bin consensus taxonomy, and ``quant_bins``' abundance matrix.
TAXONOMY_NAME = "bin_taxonomy" + TSV_SUFFIX
ABUNDANCE_NAME = "bin_abundance_table" + TSV_SUFFIX

#: Directory levels to descend below a run directory. Files in a directory at this depth are still
#: read, so 2 reaches ``study/BIN_REFINEMENT/sample_7/metawrap_70_10_bins.stats.tsv`` from the
#: study root. Bounded because an assembly directory holds a metaSPAdes tree thousands of entries
#: deep.
MAX_DEPTH = 2

#: Joins a bin set's name to a bin name in a study-wide key (``sample_6__bin_001``).
QUALIFIER = "__"

#: ``reassemble_bins``' output set. When a study ran reassembly it is the bin set of record: the
#: driver hands it, not the refined set, to ``quant_bins`` and ``classify_bins``.
REASSEMBLED_STEM = "reassembled_bins"

#: The study driver's gated copy of a refined set (``passing_70_10_bins`` beside
#: ``metawrap_70_10_bins``): the bins meeting -c/-x, which is what it hands to the steps after
#: refinement. The consolidator applies no completeness gate, so the refined set itself can hold
#: bins below -c that nothing downstream used.
PASSING_STEM = re.compile(r"^passing_(\d+)_(\d+)_bins$")

#: The study driver's directory names for refinement and reassembly, used to pair a reassembled
#: set with the refined set it was built from when no ``run_config.json`` records it.
REFINEMENT_DIR = "BIN_REFINEMENT"
REASSEMBLY_DIR = "BIN_REASSEMBLY"

#: ``bin_refinement``'s scratch directory, skipped when looking for a bin set.
#:
#: It holds stats tables for intermediate bin sets (``binsA``, ``binsAB``, ``binsO.to_score``;
#: seven per sample in the reference study). It also holds the GUNC report, so it is only skipped
#: when looking for stats tables.
WORK_DIR = "work_files"

#: First-column values treated as a header in two-column files that are specified without one but
#: sometimes have one (``classify_bins --gtdbtk`` writes ``user_genome``).
HEADER_WORDS = frozenset({"bin", "bins", "genome", "genomic bins", "user_genome", "name"})

__all__ = [
    "ABUNDANCE_PREFIX",
    "BASE_COLUMNS",
    "BELOW_TIERS",
    "BLANK",
    "COMPLETE_CIRCULAR_COLUMN",
    "FLAG_COLUMNS",
    "INPUT_KINDS",
    "NOT_MEASURED",
    "SAMPLE_COLUMN",
    "TABLE_NAME",
    "TIER_ORDER",
    "BinSet",
    "Inputs",
    "Table",
    "build",
    "complete_circular_count",
    "discover",
    "find_gunc",
    "find_stats",
    "quality_tier",
    "read_abundance",
    "read_contig_counts",
    "read_stats",
    "read_taxonomy",
    "read_tsv",
    "sample_of",
    "tier_counts",
    "write",
]


class BinSet(NamedTuple):
    """One set of genomes and the three per-bin-set files that describe it.

    Grouped because the three files must describe the same bins. Every sample numbers its bins from
    ``bin_001``, so files from different samples would join without error; in the reference study
    that gave 23 wrong chimerism verdicts and one genome present in neither bin set.
    """

    #: Which sample's bins these are, for the :data:`SAMPLE_COLUMN` cell.
    sample: str
    stats: Optional[str] = None
    contigs: Optional[str] = None
    gunc: Optional[str] = None


class Inputs(NamedTuple):
    """Inputs for a table. Every part is optional and there may be many bin sets.

    *taxonomy* and *abundance* are study-wide: ``classify_bins`` and ``quant_bins`` each write one
    table per study. In a cohort run they are keyed on the dereplicated catalogue's names, which
    need not match any sample's bin names.
    """

    bin_sets: Tuple[BinSet, ...] = ()
    taxonomy: Optional[str] = None
    abundance: Optional[str] = None


#: Input kinds, as named in :attr:`Table.absent` and :attr:`Table.unjoined`. Listed explicitly
#: because three of them are fields of :class:`BinSet`, not of ``Inputs``.
INPUT_KINDS: Tuple[str, ...] = ("stats", "contigs", "gunc", "taxonomy", "abundance")


class Table(NamedTuple):
    """One row per genome, plus the source files, missing inputs and inputs that did not join."""

    columns: List[str]
    rows: List[List[str]]
    #: The abundance matrix's sample names - the ``abundance.*`` columns, not
    #: :data:`SAMPLE_COLUMN`, which names the bin set a row came from.
    abundance_samples: List[str]
    #: input kind -> the file it was read from.
    sources: Dict[str, str]
    #: Input kinds with no file anywhere; their columns are blank in every row.
    absent: List[str]
    #: ``(kind, sample)`` for a file that exists but matched none of that bin set's genomes. The
    #: cells are left blank and the caller reports it.
    unjoined: List[Tuple[str, str]]
    #: How many bin sets the rows came from. More than one means :data:`SAMPLE_COLUMN` is present.
    bin_sets: int = 0
    #: ``(kind, genome)`` for a study-wide taxonomy or abundance row keyed on a bare bin name that
    #: several bin sets use. It is joined to none of them, and each such bin set is also named in
    #: :attr:`unjoined`.
    ambiguous: Tuple[Tuple[str, str], ...] = ()


# ── finding the inputs ───────────────────────────────────────────────────────────────────────


def _files(dirs: Sequence[str]) -> Iterator[str]:
    """Every file at most :data:`MAX_DEPTH` below each of *dirs*, in a stable order."""
    for root in dirs:
        if not os.path.isdir(root):
            continue
        base_depth = os.path.abspath(root).count(os.sep)
        for parent, subdirs, names in os.walk(os.path.abspath(root)):
            if parent.count(os.sep) - base_depth >= MAX_DEPTH:
                subdirs[:] = []
            subdirs.sort()
            for name in sorted(names):
                yield os.path.join(parent, name)


def _endings(suffix: str) -> Tuple[str, ...]:
    """A suffix and the one earlier runs wrote, for matching either."""
    legacy = LEGACY_SUFFIX.get(suffix)
    return (suffix,) if legacy is None else (suffix, legacy)


def _named(dirs: Sequence[str], name: str) -> Optional[str]:
    """The first file called *name* (or its legacy spelling) under *dirs*."""
    stem, suffix = os.path.splitext(name)
    wanted = {stem + ending for ending in _endings(suffix)}
    for path in _files(dirs):
        if os.path.basename(path) in wanted:
            return path
    return None


def find_stats(dirs: Sequence[str]) -> List[str]:
    """Every bin set's CheckM table under *dirs*: one per directory, preferring a consolidated set.

    One table per directory, from every directory:

    * A ``metawrap2 run`` study has one bin set per sample (``BIN_REFINEMENT/sample_6``,
      ``sample_7``, ``sample_13``); all are returned (in the reference study, 62 genomes, against 24
      from the first sample alone).
    * Tables in one directory are alternative bin sets of one assembly (``bin_refinement`` leaves
      one per input binner beside the consolidated set), so only one is taken to avoid counting
      genomes several times. The consolidated set is preferred; two consolidated sets (a re-run at
      different thresholds, ``metawrap_50_10_bins`` and ``metawrap_70_10_bins``) still give one.

    A directory with no consolidated set contributes its alphabetically first table (the case for
    a ``binning``-only run).

    The driver's gated set (:data:`PASSING_STEM`) is preferred to the consolidated set it was
    copied from, because it holds the bins the later steps used. Listing the ungated set counted
    bins below -c in "Genomes (N)" and the tier chart, with blank abundance and taxonomy.

    A ``reassembled_bins`` table replaces the refined set it was built from
    (:func:`_reassembly_sources`), because a study that ran ``reassemble_bins`` delivers those
    bins: reporting the refined set showed pre-reassembly CheckM numbers, and the reassembled bins
    only as rows from the taxonomy and abundance tables with blank quality.
    """
    by_directory: Dict[str, List[str]] = {}
    for path in _files(dirs):
        if not any(path.endswith(ending) for ending in _endings(STATS_SUFFIX)):
            continue
        if WORK_DIR in os.path.dirname(path).split(os.sep):
            continue
        by_directory.setdefault(os.path.dirname(path), []).append(path)

    refined = {
        directory: [p for p in paths if is_refined_bins_dirname(_stats_stem(p))]
        for directory, paths in by_directory.items()
    }
    # If any consolidated set exists, use only consolidated sets. Mixing in a raw binner's table
    # from another directory would list bins alongside the bins they were consolidated from.
    reassembled = {
        directory: path
        for directory, paths in by_directory.items()
        for path in paths
        if _stats_stem(path) == REASSEMBLED_STEM
    }
    replaced = {
        source
        for directory in reassembled
        for source in _reassembly_sources(directory, list(by_directory))
    }
    passing = {
        directory: [p for p in paths if PASSING_STEM.match(_stats_stem(p))]
        for directory, paths in by_directory.items()
    }
    if any(refined.values()) or any(passing.values()):
        chosen = {
            directory: min(passing[directory] or refined[directory])
            for directory in by_directory
            if passing[directory] or refined[directory]
        }
    else:
        chosen = {directory: min(paths) for directory, paths in by_directory.items()}
    chosen.update(reassembled)
    return [path for directory, path in sorted(chosen.items()) if directory not in replaced]


def _reassembly_sources(reassembly_dir: str, directories: Sequence[str]) -> List[str]:
    """The directories in *directories* holding the refined set *reassembly_dir* was built from.

    Read from ``reassemble_bins``' ``run_config.json`` (its ``bins`` parameter), matched on the
    trailing path components so a study that was moved or copied still pairs. Without a record, a
    study driver layout is assumed: ``BIN_REASSEMBLY[/<sample>]`` pairs with
    ``BIN_REFINEMENT[/<sample>]``.
    """
    candidates = [d for d in directories if os.path.abspath(d) != os.path.abspath(reassembly_dir)]
    best = _matching_dirs(_recorded_bins(reassembly_dir), candidates)
    if best:
        return best
    parts = os.path.abspath(reassembly_dir).split(os.sep)
    if REASSEMBLY_DIR in parts:
        at = len(parts) - 1 - parts[::-1].index(REASSEMBLY_DIR)
        twin = os.sep.join(parts[:at] + [REFINEMENT_DIR] + parts[at + 1 :])
        return [d for d in candidates if os.path.abspath(d) == twin]
    return []


def _recorded_bins(output_dir: str) -> Optional[str]:
    """The ``bins`` folder a module's ``run_config.json`` in *output_dir* records, or None."""
    try:
        with open(os.path.join(output_dir, "run_config.json")) as fh:
            recorded = (json.load(fh).get("parameters") or {}).get("bins")
    except (OSError, ValueError, AttributeError):
        return None
    return recorded if isinstance(recorded, str) and recorded else None


def _matching_dirs(bins: Optional[str], candidates: Sequence[str]) -> List[str]:
    """The *candidates* that are the directory holding the *bins* folder, as recorded.

    The recorded path can come from another machine, so directories are compared on their
    trailing components and the longest match wins.
    """
    if not bins:
        return []
    wanted = [part for part in os.path.dirname(os.path.normpath(bins)).split("/") if part]
    best: List[str] = []
    best_depth = 0
    for candidate in candidates:
        parts = [part for part in os.path.abspath(candidate).split(os.sep) if part]
        depth = 0
        while depth < min(len(parts), len(wanted)) and parts[-1 - depth] == wanted[-1 - depth]:
            depth += 1
        if depth and depth > best_depth:
            best, best_depth = [candidate], depth
        elif depth and depth == best_depth:
            best.append(candidate)
    return best


def _table_scope(path: Optional[str], bin_sets: Sequence[BinSet]) -> Optional[int]:
    """Which bin set a study-wide table describes, from its module's ``run_config.json``.

    ``quant_bins`` and ``classify_bins`` record the bin folder they read. When that folder is in
    exactly one bin set's directory, the table describes that bin set; otherwise None.
    """
    if not path:
        return None
    directories = [
        os.path.dirname(os.path.abspath(bin_set.stats or bin_set.gunc or ""))
        for bin_set in bin_sets
    ]
    found = _matching_dirs(_recorded_bins(os.path.dirname(os.path.abspath(path))), directories)
    if len(found) != 1:
        return None
    return directories.index(found[0])


def _stats_stem(stats_path: str) -> str:
    """``.../metawrap_50_10_bins.stats.tsv`` -> ``metawrap_50_10_bins``."""
    base = os.path.basename(stats_path)
    for ending in _endings(STATS_SUFFIX):
        if base.endswith(ending):
            return base[: -len(ending)]
    return base


def find_contigs(stats_path: str) -> Optional[str]:
    """The contig-membership table for the same bin set as *stats_path*.

    Derived from the stats path so the contig counts are for the same bins as the rest of the row.
    """
    stem = _stats_stem(stats_path)
    stems = [stem]
    gated = PASSING_STEM.match(stem)
    if gated:
        # The gated copy has no contig table of its own; its bins keep their names and contents
        # from the refined set, whose table therefore covers them.
        stems.append(refined_bins_dirname(int(gated.group(1)), int(gated.group(2))))
    for name in stems:
        root = os.path.join(os.path.dirname(stats_path), name)
        for ending in _endings(CONTIGS_SUFFIX):
            if os.path.isfile(root + ending):
                return root + ending
    return None


def sample_of(stats_path: str) -> str:
    """The sample a bin set belongs to: the name of its stats table's directory."""
    return os.path.basename(os.path.dirname(os.path.abspath(stats_path)))


def discover(run_dirs: Sequence[str]) -> Inputs:
    """Find every bin set under *run_dirs*, plus the study-wide taxonomy and abundance tables."""
    bin_sets = tuple(
        BinSet(
            sample=sample_of(stats),
            stats=stats,
            contigs=find_contigs(stats),
            gunc=find_gunc(stats),
        )
        for stats in find_stats(run_dirs)
    )
    if not bin_sets:
        # No stats table, but GUNC may have run. With no bin set to mismatch, a broad search for
        # its report is safe here. Rows then come from any taxonomy or abundance table.
        found = _find_gunc_under(run_dirs)
        if found:
            bin_sets = (BinSet(sample=sample_of(found), gunc=found),)
    return Inputs(
        bin_sets=bin_sets,
        taxonomy=_named(run_dirs, TAXONOMY_NAME),
        abundance=_named(run_dirs, ABUNDANCE_NAME),
    )


def find_gunc(stats_path: str) -> Optional[str]:
    """GUNC's report for the same bins as *stats_path*, or None.

    Searched only in the stats table's directory (``bin_refinement`` leaves the report in that
    sample's ``work_files/gunc/``). A study-wide search would return one report for all samples,
    and since every sample numbers bins from ``bin_001`` the wrong verdicts would join.

    Uses :func:`metawrap2.gunc.find_report`, since the report filename contains the reference
    database version.
    """
    return _gunc.find_report(os.path.dirname(os.path.abspath(stats_path)))


def _find_gunc_under(dirs: Sequence[str]) -> Optional[str]:
    """Any GUNC report under *dirs*, for a run with no stats table to pair one with."""
    for root in dirs:
        if not os.path.isdir(root):
            continue
        # abspath so all paths printed in a report have the same form.
        found = _gunc.find_report(os.path.abspath(root))
        if found:
            return found
    return None


# ── reading each input ───────────────────────────────────────────────────────────────────────


def read_tsv(path: str) -> Iterator[List[str]]:
    """Non-empty tab-separated rows of *path*.

    Public so :mod:`metawrap2.report` reads the same tables the same way.
    """
    with open(path, newline="") as fh:
        for fields in csv.reader(fh, delimiter="\t"):
            if fields and any(field.strip() for field in fields):
                yield fields


def read_stats(path: str) -> Dict[str, Dict[str, str]]:
    """A ``.stats.tsv`` as ``genome -> column -> value``, keyed on :func:`bin_label`.

    Column names are lowercased (``GC`` and ``gc`` are one column). Every column is kept, including
    those ``gunc.annotate_stats`` and ``mimag.annotate_stats`` append, so this table reports the
    values already in the file.

    The yes/no columns in :data:`FLAG_COLUMNS` are the one exception: their cells are normalised to
    ``yes``/``no``, since a table MetaWrap2 did not write states them in other vocabularies, and a
    cell outside :data:`metawrap2.utils.FLAG_WORDS` raises
    :class:`metawrap2.utils.TableValueError`.

    File order is preserved (``checkm.write_stats`` sorts by completeness, descending).
    """
    out: Dict[str, Dict[str, str]] = {}
    rows = read_tsv(path)
    try:
        header = [cell.strip().lower() for cell in next(rows)]
    except StopIteration:
        return out
    for fields in rows:
        name = bin_label(fields[0].strip())
        if not name or is_unbinned_name(fields[0].strip()):
            # Skip the unbinned catch-all (e.g. `binning` writes concoct_bins/unbinned.fasta); it
            # is not a genome and would be counted in per-genome totals.
            continue
        row = {
            key: fields[i].strip() if i < len(fields) else BLANK
            for i, key in enumerate(header)
            if key
        }
        for column in FLAG_COLUMNS:
            if column in row:
                row[column] = flag_text(
                    parse_flag(row[column], path=path, column=column, row="bin %s" % name)
                )
        out[name] = row
    return out


def read_contig_counts(path: str) -> Dict[str, int]:
    """Contig count per genome, from the ``contig -> bin`` membership table."""
    counts: Dict[str, int] = {}
    for fields in read_tsv(path):
        if len(fields) < 2:
            continue
        name = bin_label(fields[1].strip())
        if not name or name.lower() in HEADER_WORDS:
            continue
        counts[name] = counts.get(name, 0) + 1
    return counts


#: A GTDB rank prefix: one letter and two underscores, as in ``d__Bacteria`` or an unassigned
#: ``s__``. GTDB-Tk's ``classification`` column is written this way at all seven ranks.
GTDB_RANK_PREFIX = re.compile(r"^[a-z]__")


def gtdb_lineage(lineage: str) -> Optional[str]:
    """*lineage* as bare names if it is in GTDB's prefixed alphabet, else None.

    ``bin_taxonomy.tsv`` arrives in two alphabets, because ``classify_bins`` has two classifiers.
    GTDB-Tk writes seven prefixed ranks and renders an unplaced rank as the bare prefix
    (``...;f__Tannerellaceae;g__;s__``); taxator-tk writes bare NCBI names and usually four ranks.
    Both are readable, so neither produced an empty column, but the cell meant two different
    things depending on which classifier ran.

    Two changes make one vocabulary of them. The prefixes come off, so a lineage reads the same
    whichever classifier produced it. And a rank with nothing after its prefix is dropped rather
    than kept as ``g__``, which looks like a placement and is the opposite: it is GTDB-Tk saying
    the bin was not placed at that rank, and the module's rule is that an absent measurement is
    blank and never a value.

    GTDB-Tk's own summary is left untouched under ``classify_bins``' ``gtdbtk_out/`` for anyone
    who wants the prefixed form.
    """
    ranks = [rank.strip() for rank in lineage.split(";")]
    if not any(GTDB_RANK_PREFIX.match(rank) for rank in ranks):
        return None
    named = [GTDB_RANK_PREFIX.sub("", rank) for rank in ranks if GTDB_RANK_PREFIX.match(rank)]
    return ";".join(rank for rank in named if rank)


def read_taxonomy(path: str) -> Dict[str, str]:
    """``classify_bins``' per-bin consensus lineage, keyed on :func:`bin_label`.

    An empty lineage is kept as :data:`BLANK`: ``classify_bins`` writes a row with no lineage for a
    bin it could not place, which differs from a bin that was not classified.

    A GTDB-Tk lineage is reduced to the same bare-name alphabet taxator-tk writes; see
    :func:`gtdb_lineage`.
    """
    out: Dict[str, str] = {}
    for fields in read_tsv(path):
        raw = fields[0].strip()
        if raw.lower() in HEADER_WORDS:
            continue
        name = bin_label(raw)
        if not name:
            continue
        lineage = fields[1].strip() if len(fields) > 1 else BLANK
        normalised = gtdb_lineage(lineage) if lineage else None
        out[name] = lineage if normalised is None else normalised or BLANK
    return out


def read_abundance(path: str) -> Tuple[List[str], Dict[str, Dict[str, str]]]:
    """``quant_bins``' matrix as ``(sample names, genome -> sample -> value)``.

    Values are kept as text so they match the matrix exactly (the four quantifiers write different
    precisions).

    Each sample keeps the column index it was found at. Reading the body by the position of the
    sample in the filtered name list instead meant one blank header cell shifted every later
    sample one column to the left, so the report stated a wrong abundance with nothing to show it.
    """
    rows = read_tsv(path)
    try:
        header = [cell.strip() for cell in next(rows)]
    except StopIteration:
        return [], {}
    columns = [(i + 1, cell) for i, cell in enumerate(header[1:]) if cell]
    samples = [cell for _column, cell in columns]
    values: Dict[str, Dict[str, str]] = {}
    for fields in rows:
        name = bin_label(fields[0].strip())
        if not name or name.lower() in HEADER_WORDS:
            continue
        values[name] = {
            sample: fields[column].strip() if column < len(fields) else BLANK
            for column, sample in columns
        }
    return samples, values


# ── the table ────────────────────────────────────────────────────────────────────────────────


def _number(raw: object) -> Optional[float]:
    """*raw* as a float, or None if it does not state one. ``""`` and ``NA`` are None, not 0."""
    if raw is None:
        return None
    text = str(raw).strip()
    if text.lower() in ("", "na", "n/a", "nan", "none", "-"):
        return None
    try:
        return float(text)
    except ValueError:
        return None


def quality_tier(completeness: Optional[float], contamination: Optional[float]) -> str:
    """The strongest :data:`metawrap2.benchmark.scoring.QUALITY_TIERS` tier a genome clears.

    Uses the same thresholds as the counts in ``docs/benchmarks.md``. ``bins_high_quality``
    (70/10) is this project's threshold, not a MIMAG tier; MIMAG is the separate ``mimag_tag``
    column, which also uses rRNA and tRNA evidence.

    One tier per genome, strongest first. ``scoring.quality_counts`` counts non-exclusively, which
    suits benchmarks but would put one genome in several bars of a chart.

    Either measurement missing gives :data:`BLANK`.
    """
    if completeness is None or contamination is None:
        return BLANK
    for name, min_completeness, max_contamination in QUALITY_TIERS:
        if completeness >= min_completeness and contamination <= max_contamination:
            return name[len("bins_") :]
    return BELOW_TIERS


def build(inputs: Inputs) -> Table:
    """Join whatever of *inputs* exists into one row per genome, across every bin set.

    Rows are built per bin set and appended, not keyed by genome name across bin sets, because
    every sample numbers its bins from ``bin_001`` (in the reference study, keying by name would
    collapse 62 genomes into 24).

    The taxonomy and abundance tables are study-wide, so with several bin sets a row of theirs is
    joined only where its key is unambiguous: qualified by the bin set (``<sample>__bin_001``), or
    a bare name that one bin set alone uses. A bare name several bin sets share is joined to none
    of them; their cells stay blank, the bin sets are named in :attr:`Table.unjoined` and the
    names in :attr:`Table.ambiguous`. Joining on the bare name gave every sample's ``bin_001`` the
    first sample's lineage and abundance.
    """
    taxonomy = read_taxonomy(inputs.taxonomy) if inputs.taxonomy else {}
    abundance_samples, abundance = (
        read_abundance(inputs.abundance) if inputs.abundance else ([], {})
    )

    many = len(inputs.bin_sets) > 1
    all_stats = [read_stats(bin_set.stats) if bin_set.stats else {} for bin_set in inputs.bin_sets]
    circular = any(COMPLETE_CIRCULAR_COLUMN in row for stats in all_stats for row in stats.values())
    base = list(BASE_COLUMNS)
    if circular:
        base.insert(base.index("quality_tier") + 1, COMPLETE_CIRCULAR_COLUMN)
    columns = (
        ([SAMPLE_COLUMN] if many else [])
        + base
        + [ABUNDANCE_PREFIX + sample for sample in abundance_samples]
    )
    rows: List[List[str]] = []
    unjoined: List[Tuple[str, str]] = []
    sources: Dict[str, str] = {}
    placed: set = set()

    contig_tables = [
        read_contig_counts(bin_set.contigs) if bin_set.contigs else {}
        for bin_set in inputs.bin_sets
    ]
    gunc_tables = [
        {
            bin_label(name): verdict
            for name, verdict in (_gunc.parse_report(bin_set.gunc) if bin_set.gunc else {}).items()
        }
        for bin_set in inputs.bin_sets
    ]
    # A gated set (PASSING_STEM) shares its directory's contig table and GUNC report with the
    # refined set it was copied from, and those also list the bins the gate left out.
    for index, bin_set in enumerate(inputs.bin_sets):
        if bin_set.stats and PASSING_STEM.match(_stats_stem(bin_set.stats)):
            kept = all_stats[index]
            contig_tables[index] = {k: v for k, v in contig_tables[index].items() if k in kept}
            gunc_tables[index] = {k: v for k, v in gunc_tables[index].items() if k in kept}
    names_per_set = [
        _genomes(stats, contigs, gunc)
        for stats, contigs, gunc in zip(all_stats, contig_tables, gunc_tables)
    ]
    # How many bin sets use each bare name; only a name one set uses can be joined bare.
    uses: Dict[str, int] = {}
    for names in names_per_set:
        for name in set(names):
            uses[name] = uses.get(name, 0) + 1
    # A table whose run_config.json names the bin folder it read describes that bin set alone.
    scopes = {
        "taxonomy": _table_scope(inputs.taxonomy, inputs.bin_sets) if many else None,
        "abundance": _table_scope(inputs.abundance, inputs.bin_sets) if many else None,
    }
    ambiguous: List[Tuple[str, str]] = []
    if many:
        for kind, table in (("taxonomy", taxonomy), ("abundance", abundance)):
            if scopes[kind] is None:
                ambiguous.extend((kind, name) for name in sorted(table) if uses.get(name, 0) > 1)

    ambiguous_keys = set(ambiguous)

    for index, (bin_set, stats, contigs, gunc, names) in enumerate(
        zip(inputs.bin_sets, all_stats, contig_tables, gunc_tables, names_per_set)
    ):
        # GUNC keys its report on the bin filenames it was given, which may differ from the stats
        # table's names (gzipped or other suffixes), so it is re-keyed through bin_label above.
        for kind, path in (
            ("stats", bin_set.stats),
            ("contigs", bin_set.contigs),
            ("gunc", bin_set.gunc),
        ):
            if path:
                sources.setdefault(kind, path)

        sample = bin_set.sample if many else None
        keys = {
            kind: {
                name: _study_key(name, sample, uses, table, scopes[kind], index) for name in names
            }
            for kind, table in (("taxonomy", taxonomy), ("abundance", abundance))
        }
        set_taxonomy = {
            name: taxonomy[key] for name, key in keys["taxonomy"].items() if key in taxonomy
        }
        set_abundance = {
            name: abundance[key] for name, key in keys["abundance"].items() if key in abundance
        }
        checks: List[Tuple[str, Mapping[str, object], Mapping[str, object]]] = [
            ("gunc", gunc, gunc),
            ("taxonomy", taxonomy, set_taxonomy),
            ("abundance", abundance, set_abundance),
        ]
        for kind, source, joined in checks:
            if not (source and names):
                continue
            shared = kind != "gunc" and any(
                (kind, name) in ambiguous_keys for name in names if name not in joined
            )
            if not joined or shared:
                unjoined.append((kind, bin_set.sample))
        prefix = [bin_set.sample] if many else []
        for name in names:
            rows.append(
                prefix
                + _row(
                    name,
                    stats.get(name, {}),
                    contigs,
                    gunc,
                    set_taxonomy,
                    abundance_samples,
                    set_abundance,
                    circular=circular,
                )
            )
        placed.update(names)
        placed.update(key for by_name in keys.values() for key in by_name.values() if key)

    # Genomes only in a study-wide table (e.g. every row of the abundance matrix after cohort
    # dereplication) are kept, with a blank sample cell since their bin set is unknown.
    for name in sorted((set(taxonomy) | set(abundance)) - placed):
        rows.append(
            ([BLANK] if many else [])
            + _row(name, {}, {}, {}, taxonomy, abundance_samples, abundance, circular=circular)
        )

    for kind, path in (("taxonomy", inputs.taxonomy), ("abundance", inputs.abundance)):
        if path:
            sources[kind] = path
    return Table(
        columns=columns,
        rows=rows,
        abundance_samples=abundance_samples,
        sources=sources,
        absent=[kind for kind in INPUT_KINDS if kind not in sources],
        unjoined=unjoined,
        bin_sets=len(inputs.bin_sets),
        ambiguous=tuple(ambiguous),
    )


def _study_key(
    name: str,
    sample: Optional[str],
    uses: Mapping[str, int],
    table: Mapping[str, object],
    scope: Optional[int],
    index: int,
) -> Optional[str]:
    """The key under which a study-wide *table* describes genome *name* of bin set *sample*.

    ``<sample>__<name>`` when the table has it. Otherwise *name* itself, when the table is known
    to describe this bin set (*scope* is its *index*), or when no other bin set uses the name.
    None when the row could belong to another bin set. With one bin set (*sample* None) the bare
    name is always unambiguous.
    """
    if sample is None:
        return name
    qualified = "%s%s%s" % (sample, QUALIFIER, name)
    if qualified in table:
        return qualified
    if scope is not None:
        return name if scope == index else None
    if uses.get(name, 0) > 1:
        return None
    return name


def _genomes(*tables: Mapping[str, object]) -> List[str]:
    """Every genome named by any of one bin set's files, in the stats table's order then the rest.

    The stats table's order comes first. Genomes only in a later file (e.g. the contig membership
    table) are appended, sorted.
    """
    first = tables[0] if tables else {}
    order = list(first)
    extra = {name for table in tables[1:] for name in table} - set(order)
    return order + sorted(extra)


def _row(
    name: str,
    stat: Dict[str, str],
    contigs: Dict[str, int],
    gunc: Dict[str, _gunc.Verdict],
    taxonomy: Dict[str, str],
    samples: Sequence[str],
    abundance: Dict[str, Dict[str, str]],
    circular: bool = False,
) -> List[str]:
    """One genome's row. Every cell is either copied from an input or :data:`BLANK`.

    With *circular*, the :data:`COMPLETE_CIRCULAR_COLUMN` cell follows ``quality_tier``.
    """
    completeness = _number(stat.get("completeness"))
    contamination = _number(stat.get("contamination"))
    verdict = gunc.get(name)
    # Tags already in the stats table (appended by `gunc` and `mimag`) take precedence over values
    # derived here, so the two files agree. read_stats has normalised that cell, so the column
    # holds yes/no whichever vocabulary the table used.
    gunc_pass = stat.get(FLAG_COLUMNS[0]) or flag_text(None if verdict is None else verdict.passed)
    gunc_css = stat.get("gunc_css") or (
        BLANK if verdict is None or verdict.css is None else "%.4f" % verdict.css
    )
    if gunc_css and _number(gunc_css) is None:
        # A stats table from before 2.1.12 wrote an unassessed bin as gunc_css=nan, gunc_pass=no.
        # GUNC could not assess it, so it is neither a pass nor a fail.
        gunc_css = gunc_pass = BLANK
    tag = stat.get(_mimag.STATS_COLUMNS[0]) or _mimag_tag(name, completeness, contamination)
    counted = contigs.get(name)
    row = [
        name,
        stat.get("size", BLANK),
        BLANK if counted is None else str(counted),
        stat.get("n50", BLANK),
        stat.get("gc", BLANK),
        stat.get("completeness", BLANK),
        stat.get("contamination", BLANK),
        quality_tier(completeness, contamination),
    ]
    if circular:
        row.append(stat.get(COMPLETE_CIRCULAR_COLUMN, BLANK))
    row += [
        tag,
        gunc_pass,
        gunc_css,
        taxonomy.get(name, BLANK),
    ]
    per_sample = abundance.get(name, {})
    return row + [per_sample.get(sample, BLANK) for sample in samples]


def _mimag_tag(name: str, completeness: Optional[float], contamination: Optional[float]) -> str:
    """:mod:`metawrap2.mimag`'s tag for a genome whose stats table was never tagged.

    Called without rRNA/tRNA evidence, since this module does not search ``annotate`` output for a
    16S. A genome that clears 90/5 is therefore tagged high quality unverified.
    """
    if completeness is None and contamination is None:
        # Blank instead of mimag's "unscored" tag, so unmeasured cells look the same everywhere.
        return BLANK
    return _mimag.assess(name, completeness, contamination).tag.value


def tier_counts(table: Table) -> List[Tuple[str, int]]:
    """How many genomes are in each tier, in :data:`TIER_ORDER`, for a distribution plot.

    Empty tiers are kept so charts of different runs have the same bars. The :data:`BLANK` tier is
    labelled :data:`NOT_MEASURED`.
    """
    at = table.columns.index("quality_tier")
    counts = {tier: 0 for tier in TIER_ORDER}
    for row in table.rows:
        tier = row[at] if row[at] in counts else BLANK
        counts[tier] += 1
    return [(tier or NOT_MEASURED, counts[tier]) for tier in TIER_ORDER]


def complete_circular_count(table: Table) -> Optional[int]:
    """How many genomes are complete circular, or None when the table has no such column."""
    if COMPLETE_CIRCULAR_COLUMN not in table.columns:
        return None
    at = table.columns.index(COMPLETE_CIRCULAR_COLUMN)
    return sum(1 for row in table.rows if row[at] == _circular.YES)


def write(table: Table, path: str) -> str:
    """Write *table* as a TSV and return the path."""
    directory = os.path.dirname(os.path.abspath(path))
    if directory:
        os.makedirs(directory, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\t".join(table.columns) + "\n")
        fh.writelines("\t".join(row) + "\n" for row in table.rows)
    return path
