"""GUNC helpers: chimerism detection for refined bins.

CheckM scores marker-gene completeness and redundancy. A bin made of halves of two different
genomes can still show a full, uncontaminated-looking marker set. GUNC maps the bin's genes against
a reference taxonomy and checks whether they agree on where the bin sits, so it complements CheckM
and both scores go in the same ``.stats.tsv``.

This module runs GUNC and merges its result into that table. It does not drop bins; filtering on
the GUNC columns is left to the caller.
"""

from __future__ import annotations

import csv
import math
import os
from typing import Dict, List, NamedTuple, Optional

from .cmdtemplate import fill_command
from .command import run, runner
from .constants import BIN_EXTENSION
from .logging import warning
from .utils import FLAG_MISSING as _FLAG_MISSING
from .utils import FLAG_WORDS as _FLAG_WORDS
from .utils import flag_text, write_rows_atomic

#: GUNC's clade-separation-score threshold; above it a bin is called chimeric. 0.45 is GUNC's
#: published cut-off (Orakov et al., Genome Biology 2021;22:178), kept for comparability.
CSS_THRESHOLD = 0.45

#: The report GUNC writes: one row per bin, at the taxonomic level that scored highest. Matched by
#: prefix and suffix because the middle carries the reference database version
#: (``GUNC.progenomes_2.1.maxCSS_level.tsv``).
REPORT_PREFIX = "GUNC."
REPORT_SUFFIX = ".maxCSS_level.tsv"

#: ``--file_suffix`` includes the leading dot. GUNC derives each genome's name with
#: ``basename.split(file_suffix)[0]``, so a suffix of "fasta" yields "bin_001.", which matches no
#: row in the stats table. ``--temp_dir`` is set because GUNC otherwise puts diamond's temporary
#: files in the working directory.
GUNC_RUN = (
    "gunc run --input_dir {bins} --file_suffix {ext} --db_file {db} "
    "--out_dir {out} --temp_dir {out} --threads {threads}"
)


def db_hint(skip_flag: str = "--skip-gunc") -> str:
    """Shown whenever GUNC cannot run: install the database, or skip the check.

    *skip_flag* is the calling module's flag for skipping GUNC (``bin_refinement --skip-gunc``,
    ``score --no-gunc``).
    """
    return (
        "GUNC needs its reference database; install it with 'metawrap2 install-db gunc' and point "
        "GUNC_DB at the .dmnd file, or pass %s." % skip_flag
    )


#: :func:`db_hint` for ``bin_refinement`` and the benchmark, which skip GUNC with --skip-gunc.
DB_HINT = db_hint()

__all__ = [
    "CSS_THRESHOLD",
    "DB_HINT",
    "STATS_COLUMNS",
    "Verdict",
    "annotate_stats",
    "chimeric",
    "db_hint",
    "find_report",
    "parse_report",
    "run_gunc",
    "unassessed",
]

#: The columns :func:`annotate_stats` appends to a ``.stats.tsv``. Exported, like
#: ``checkm.STATS_HEADER`` and ``mimag.STATS_COLUMNS``, for code that builds the full table header
#: (`metawrap2 score`).
STATS_COLUMNS: tuple = ("gunc_css", "gunc_pass")


class Verdict(NamedTuple):
    """GUNC's result for one bin.

    *passed* is None for a bin GUNC reported but could not assess (``pass.GUNC`` is ``nan``, or
    no verdict column and a ``nan`` clade separation score). Such a bin is neither a pass nor a
    fail: it is written with an empty ``gunc_pass`` cell and is never counted as clean or as
    chimeric. *css* is None when the score is not a finite number.
    """

    css: Optional[float]
    passed: Optional[bool]
    level: str


def chimeric(verdicts: Dict[str, Verdict]) -> List[str]:
    """The bins GUNC called chimeric, sorted. A bin it could not assess is not one of them."""
    return sorted(name for name, verdict in verdicts.items() if verdict.passed is False)


def unassessed(verdicts: Dict[str, Verdict]) -> List[str]:
    """The bins GUNC reported but could not assess, sorted."""
    return sorted(name for name, verdict in verdicts.items() if verdict.passed is None)


def _reports(out_dir: str) -> List[str]:
    """Every GUNC maxCSS table under *out_dir*. The database name is in the middle of the name."""
    return [
        os.path.join(base, name)
        for base, _dirs, names in os.walk(out_dir)
        for name in names
        if name.startswith(REPORT_PREFIX) and name.endswith(REPORT_SUFFIX)
    ]


def find_report(out_dir: str) -> Optional[str]:
    """GUNC's maxCSS table under *out_dir*, or None if it is not there.

    The newest one if there are several, as after a rerun with another GUNC database: the first in
    name order (``GUNC.gtdb_95...`` before ``GUNC.progenomes_2.1...``) could be the earlier run's.
    """
    found = _reports(out_dir)
    if not found:
        return None
    return max(sorted(found), key=os.path.getmtime)


def passed_value(raw: object) -> Optional[bool]:
    """GUNC's ``pass.GUNC`` cell as a verdict, or None when it does not state one.

    GUNC writes this column as ``True``/``False`` when pandas kept it boolean, and as
    ``1.0``/``0.0`` when a ``nan`` forced a float dtype. The same GUNC version produced both in one
    benchmark run. Accepting only the words gave a 166-bin set written as floats a GUNC pass
    fraction of 0.

    ``nan`` is None, not False: GUNC writes it when a bin has too little reference representation
    to be assessed.

    The words come from :data:`metawrap2.utils.FLAG_WORDS`, the vocabulary every yes/no column
    uses. Unlike :func:`metawrap2.utils.parse_flag` this returns None for anything else rather than
    raising; :func:`parse_report` then records the bin as not assessed.
    """
    if raw is None:
        return None
    text = str(raw).strip().lower()
    if text in _FLAG_MISSING:
        return None
    if text in _FLAG_WORDS:
        return _FLAG_WORDS[text]
    try:
        return float(text) != 0.0
    except ValueError:
        return None


def parse_report(path: str) -> Dict[str, Verdict]:
    """GUNC's verdict per bin, keyed by bin name.

    ``pass.GUNC`` is used whenever the report has that column, because it combines clade
    separation with whether the bin is represented well enough in the reference. A ``nan`` there
    is GUNC saying it could not assess the bin, so the verdict is None. Falling back to
    :data:`CSS_THRESHOLD` for those rows turned an unassessed bin with a low score into a pass
    and one with a ``nan`` score into a chimera. Only a report with no ``pass.GUNC`` column at all
    is judged on the score, and a non-finite score there is also None.
    """
    verdicts: Dict[str, Verdict] = {}
    with open(path, newline="") as fh:
        for record in csv.DictReader(fh, delimiter="\t"):
            columns = {key.strip().lower(): key for key in record if key}
            name = (record.get(columns.get("genome", ""), "") or "").strip()
            raw_css = record.get(columns.get("clade_separation_score", ""), "")
            if not name or raw_css in (None, ""):
                continue
            try:
                css: Optional[float] = float(raw_css)
            except ValueError:
                # A header repeated mid-file, or text where a score should be. The bin is left
                # unannotated ("not assessed").
                continue
            if css is not None and not math.isfinite(css):
                css = None
            passed: Optional[bool]
            if "pass.gunc" in columns:
                passed = passed_value(record.get(columns["pass.gunc"], ""))
            else:
                passed = None if css is None else css <= CSS_THRESHOLD
            level = (record.get(columns.get("taxonomic_level", ""), "") or "").strip()
            verdicts[name] = Verdict(css=css, passed=passed, level=level)
    return verdicts


def run_gunc(
    bins_dir: str,
    *,
    threads: int,
    db: str,
    env: Optional[str],
    out_dir: Optional[str] = None,
    log_path: Optional[str] = None,
    skip_flag: str = "--skip-gunc",
) -> Optional[str]:
    """Run GUNC over *bins_dir* and return its maxCSS table, or None under ``--dry-run``.

    *skip_flag* is named in the hint printed if GUNC fails (see :func:`db_hint`).
    """
    out = out_dir or (bins_dir + ".gunc")
    if not runner.dry_run:
        os.makedirs(out, exist_ok=True)  # gunc does not create its own --out_dir
        # A report left by an earlier run (another database names its file differently) would
        # otherwise be read back as this run's verdicts for bins that only share its bin names.
        for stale in _reports(out):
            os.remove(stale)
    run(
        fill_command(
            GUNC_RUN,
            bins=bins_dir,
            ext=BIN_EXTENSION,
            db=db,
            out=out,
            threads=threads,
        ),
        env=env,
        tool="gunc",
        log_path=log_path,
        hint=db_hint(skip_flag),
    )
    if runner.dry_run:
        return None
    report = find_report(out)
    if report is None:
        raise RuntimeError(
            "GUNC did not produce a %s*%s report in %s" % (REPORT_PREFIX, REPORT_SUFFIX, out)
        )
    return report


def annotate_stats(stats_path: str, verdicts: Dict[str, Verdict]) -> int:
    """Add ``gunc_css`` and ``gunc_pass`` to a ``.stats.tsv``; return how many rows were annotated.

    A bin GUNC did not score gets ``pending`` in ``gunc_pass`` and an empty ``gunc_css``, not a
    pass and not a fail: a reader testing for ``no`` would otherwise count an unscored bin as
    clean, which is how one campaign read 491 of 491 bins clean while GUNC was still running. The
    verdict is written with :func:`metawrap2.utils.flag_text`, the one spelling every reader of
    the column accepts, and ``pending`` is in :data:`metawrap2.utils.FLAG_MISSING`, so MetaWrap2
    reads it back as a row that states nothing. The table is replaced atomically, so a consumer
    reading it during this call sees either the table without these columns or the finished one.
    """
    if not os.path.isfile(stats_path):
        return 0
    with open(stats_path) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    if not rows:
        return 0

    # A column already in the header is overwritten rather than appended a second time, which is
    # what a --resume of this step needs. Each column is placed on its own, since a table that
    # carries one of the two made the lookup of the other raise KeyError.
    header = list(rows[0])
    placed = []
    for column in STATS_COLUMNS:
        if column in header:
            placed.append(header.index(column))
        else:
            placed.append(len(header))
            header.append(column)
    css_at, pass_at = placed

    width = len(header)
    out: List[List[str]] = [header]
    annotated = 0
    for row in rows[1:]:
        row = row + [""] * (width - len(row))
        verdict = verdicts.get(row[0])
        if verdict is not None:
            # An unassessed bin gets empty cells: flag_text(None) is blank, not "no".
            row[css_at] = "" if verdict.css is None else "%.4f" % verdict.css
            row[pass_at] = flag_text(verdict.passed)
            annotated += 1
        else:
            row[pass_at] = flag_text(None, pending=True)
        out.append(row)
    write_rows_atomic(stats_path, out)
    pending = len(out) - 1 - annotated
    if pending:
        warning(
            "%d of %d bins in %s have no GUNC verdict and are written gunc_pass=pending; a bin "
            "with that cell is not scored and must not be counted as clean"
            % (pending, len(out) - 1, os.path.basename(stats_path))
        )
    could_not = sum(1 for name in verdicts if verdicts[name].passed is None)
    if could_not:
        warning(
            "GUNC could not assess %d bin(s) in %s (too few genes mapped to its reference); their "
            "gunc_pass is empty, and they count neither as clean nor as chimeric"
            % (could_not, os.path.basename(stats_path))
        )
    return annotated
