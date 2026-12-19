"""The files each module must leave behind before its run can be recorded as successful.

A module records success in two places: a stage marker (:meth:`metawrap2.checkpoint.Checkpoint.done`)
and the end of the run (:func:`metawrap2.modules._common.finish_run`). Both consult the tables
here, so a step whose tool exited 0 but wrote nothing usable is recorded as failed, with the file
named, instead of as done.

:data:`MODULE_OUTPUTS` lists each module's result files, checked when the run finishes.
:data:`STEP_OUTPUTS` lists files a stage must have written before its marker is written, for a
stage whose later handling would otherwise read "nothing written" as "nothing found".

Each declaration is a :class:`Output`. By default a file must exist and be non-empty, a table
must also have at least one row below its header, and a directory must hold at least one entry.
A module that can legitimately finish with an empty result (no viral contig, no resistance gene)
says so with ``allow_empty`` and the reason, and a result that may not be written at all says so
with ``allow_absent``. The reason is part of the declaration so a reviewer can tell an accepted
empty result from a hole in the check.

Paths are relative to the module's ``-o`` and may be glob patterns. A pattern must match at least
one path, and every match is checked.

The file checks cannot see a tool that failed on every input when the module's result may
legitimately be empty: AMRFinderPlus failing on every genome leaves the same header-only
``amr.tsv`` as genomes with no resistance gene. A module that runs a tool per input with
``check=False`` therefore also counts its failures and calls :func:`require_some_succeeded`, which
stops the step when every input failed and warns, naming them, when some did.
"""

from __future__ import annotations

import glob
import gzip
import os
from dataclasses import dataclass
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

from . import logging as _log

FILE = "file"
TABLE = "table"
DIR = "dir"

#: ``when(params, output_dir)``: whether the declaration applies to this run. *params* are the
#: run's parsed arguments as a dict (``vars(args)``).
Condition = Callable[[Mapping[str, Any], str], bool]


@dataclass(frozen=True)
class Output:
    """One declared output of a module or stage."""

    path: str
    kind: str = FILE
    #: Leading column names of a table's first line. Empty for a headerless table.
    header: Tuple[str, ...] = ()
    #: Whether a table's first line is a header (so rows start on line two).
    has_header: bool = True
    #: Why this output may be an empty file, a header-only table or an empty directory. Empty
    #: means it may not.
    allow_empty: str = ""
    #: Why this output may be missing altogether. Empty means it must exist.
    allow_absent: str = ""
    #: Applies only to runs for which this returns True. None means every run.
    when: Optional[Condition] = None


def _flag(name: str) -> Condition:
    return lambda params, _out: bool(params.get(name))


def _not_flag(name: str) -> Condition:
    return lambda params, _out: not params.get(name)


def _nonempty_file(relative: str) -> Condition:
    def check(_params: Mapping[str, Any], output_dir: str) -> bool:
        path = os.path.join(output_dir, relative)
        return os.path.isfile(path) and os.path.getsize(path) > 0

    return check


def _strains_instrain(params: Mapping[str, Any], _out: str) -> bool:
    return params.get("backend", "instrain") in ("instrain", "both")


_NO_HITS = "a genome with no %s is a valid result; the table is still written with its header"

MODULE_OUTPUTS: Dict[str, List[Output]] = {
    "read_qc": [Output("final_pure_reads_1.fastq")],
    "filter_reads": [Output("filtered_1.fastq.gz"), Output("filtered_2.fastq.gz")],
    "assembly": [Output("final_assembly.fasta")],
    "kraken2": [Output("kronagram.html")],
    "blobology": [Output("*.blobplot", TABLE)],
    "binning": [
        Output(
            "*_bins",
            DIR,
            allow_empty="a binner can find no bin on a small or low-coverage assembly; "
            "bin_refinement handles an empty set",
        )
    ],
    "coverage": [
        Output("assemblies.tsv", TABLE, header=("label", "assembly")),
        Output("depth/*.txt", TABLE, header=("contigName",)),
    ],
    "group_samples": [Output("groups.tsv", TABLE, header=("sample", "group"))],
    "bin_refinement": [
        Output(
            "metawrap_*_bins",
            DIR,
            allow_empty="no bin of a single input set may reach -c/-x, and an all-empty input "
            "gives an empty refined set",
        ),
        Output(
            "metawrap_*_bins" + ".stats.tsv",
            TABLE,
            header=("bin", "completeness", "contamination"),
            allow_empty="written with its header when no refined bin is left",
            when=_flag("run_checkm"),
        ),
    ],
    "reassemble_bins": [
        Output("reassembled_bins", DIR),
        Output(
            "reassembled_bins.stats.tsv",
            TABLE,
            header=("bin", "completeness", "contamination"),
            when=_flag("run_checkm"),
        ),
    ],
    "quant_bins": [Output("bin_abundance_table.tsv", TABLE, header=("Genomic bins",))],
    "dereplicate": [
        Output("dereplicated_genomes", DIR),
        Output("clusters.tsv", TABLE, header=("cluster", "genome")),
    ],
    # Two columns, bin and lineage, with no header line. An empty file here is the failure this
    # table was added for.
    "classify_bins": [Output("bin_taxonomy.tsv", TABLE, has_header=False)],
    "annotate": [
        Output("genes.tsv", TABLE, header=("genome", "gene_id")),
        Output("genome_summary.tsv", TABLE, header=("genome",)),
        Output(
            "kos.tsv",
            TABLE,
            header=("genome", "gene_id", "ko"),
            allow_empty=_NO_HITS % "KO assignment",
            when=_flag("kofam"),
        ),
        Output(
            "pfam_domains.tsv",
            TABLE,
            header=("genome", "gene"),
            allow_empty=_NO_HITS % "Pfam domain",
            when=_flag("pfam"),
        ),
        Output(
            "cazymes.tsv",
            TABLE,
            header=("genome", "gene"),
            allow_empty=_NO_HITS % "CAZyme",
            when=_flag("cazy"),
        ),
        Output(
            "eggnog.tsv",
            TABLE,
            header=("genome", "gene"),
            allow_empty=_NO_HITS % "eggNOG hit",
            when=_flag("eggnog"),
        ),
        Output(
            "gene_clusters.tsv",
            TABLE,
            header=("genome", "contig"),
            allow_empty=_NO_HITS % "biosynthetic gene cluster",
            when=_flag("bgc"),
        ),
    ],
    "diff_abundance": [
        Output(
            "differential_abundance.tsv",
            TABLE,
            header=("feature",),
            allow_empty="no feature may pass the prevalence filter, and the table is then "
            "written with its header",
        )
    ],
    "catalogue": [
        Output("catalogue.ffn"),
        Output("members.tsv", TABLE, header=("representative", "member")),
    ],
    "quantify_function": [
        Output("assignable_fraction.tsv", TABLE, header=("sample",)),
    ],
    "viruses": [
        Output(
            "viruses.fasta",
            allow_empty="an input with no viral contig at the length cutoff is a valid result; "
            "geNomad's own summaries are checked when its stage finishes",
        ),
        Output(
            "viral_contigs.tsv",
            TABLE,
            header=("genome", "contig"),
            when=_nonempty_file("viruses.fasta"),
        ),
    ],
    "amr": [
        Output(
            "amr.tsv",
            TABLE,
            header=("genome", "contig"),
            allow_empty=_NO_HITS % "resistance gene",
        ),
        Output(
            "virulence.tsv",
            TABLE,
            header=("genome", "contig"),
            allow_empty=_NO_HITS % "virulence gene",
        ),
    ],
    "appraise": [
        Output("community_represented.tsv", TABLE, header=("sample", "domain")),
        Output(
            "unrepresented_lineages.tsv",
            TABLE,
            header=("taxonomy",),
            allow_empty="every marker may be accounted for by the bins or the assembly",
        ),
    ],
    "pangenome": [
        Output(
            "pangenomes.tsv",
            TABLE,
            header=("group", "genomes"),
            allow_absent="no species cluster may have --min-genomes members, and then there is "
            "no pangenome to build",
        )
    ],
    "phylogeny": [Output("trees.tsv", TABLE, header=("tree",))],
    "strains": [
        Output(
            "populations.tsv",
            TABLE,
            header=("sample", "genome"),
            when=_strains_instrain,
        )
    ],
    "nonpareil": [
        Output("diversity_coverage.tsv", TABLE, header=("sample",)),
        Output("diversity_curves.tsv", TABLE, header=("sample",)),
    ],
    "pathways": [
        Output(
            "modules.tsv",
            TABLE,
            header=("genome", "module"),
            allow_empty="no KEGG module may reach --min-completeness in any genome",
        )
    ],
    "annotate_bins": [Output("bin_funct_annotations", DIR)],
    # One row per input bin, eukaryotic or not, so an input with bins never leaves it empty.
    "eukaryotes": [Output("eukaryotic_bins.tsv", TABLE, header=("bin", "length"))],
}

#: Files a stage must have written before :meth:`Checkpoint.done` records it, keyed by
#: ``(module, stage)``. For a stage whose tool runs per input with ``check=False``: if it failed on
#: every input, the stage would otherwise be recorded as done and a ``--resume`` would skip it.
STEP_OUTPUTS: Dict[Tuple[str, str], List[Output]] = {
    # geNomad writes its virus summary, header and all, for an input with no viral contig, so a
    # missing summary for every input means geNomad did not run.
    ("viruses", "genomad"): [
        Output(
            "genomad/*/*_summary/*_virus_summary.tsv",
            TABLE,
            allow_empty="geNomad writes the header alone for an input with no viral contig",
        )
    ],
    # AMRFinderPlus writes a header-only report for a genome with no hit.
    ("amr", "amrfinder"): [
        Output(
            "amrfinder_reports/*.tsv",
            TABLE,
            allow_empty="AMRFinderPlus writes the header alone for a genome with no hit",
        )
    ],
}


def _first_lines(path: str, n: int) -> List[str]:
    """Up to *n* non-blank lines of *path*, read as text (gzip-aware)."""
    opener: Any = gzip.open if path.endswith(".gz") else open
    lines: List[str] = []
    with opener(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.strip():
                lines.append(line.rstrip("\r\n"))
                if len(lines) >= n:
                    break
    return lines


def _check_one(path: str, spec: Output) -> Optional[str]:
    """The problem with one existing path, or None."""
    if spec.kind == DIR:
        if not os.path.isdir(path):
            return "%s is not a directory" % path
        if not spec.allow_empty and not os.listdir(path):
            return "%s is empty" % path
        return None
    if not os.path.isfile(path):
        return "%s is not a file" % path
    if os.path.getsize(path) == 0:
        return None if spec.allow_empty and spec.kind == FILE else "%s is empty" % path
    if spec.kind != TABLE:
        return None
    try:
        lines = _first_lines(path, 2)
    except (OSError, EOFError, UnicodeError) as exc:
        return "%s could not be read (%s)" % (path, exc)
    if not lines:
        return "%s holds only blank lines" % path
    if spec.has_header:
        columns = lines[0].split("\t")
        want = list(spec.header)
        if want and columns[: len(want)] != want:
            return "%s does not start with the expected header (%s); its first line is: %s" % (
                path,
                "\t".join(want),
                lines[0][:200],
            )
        if len(lines) < 2 and not spec.allow_empty:
            return "%s has a header and no rows" % path
    return None


def check(
    specs: Sequence[Output], output_dir: str, params: Optional[Mapping[str, Any]] = None
) -> List[str]:
    """Every problem with *specs* under *output_dir*, as messages naming the file."""
    params = params or {}
    problems: List[str] = []
    for spec in specs:
        if spec.when is not None and not spec.when(params, output_dir):
            continue
        pattern = os.path.join(output_dir, spec.path)
        matches = sorted(glob.glob(pattern)) if glob.has_magic(spec.path) else [pattern]
        matches = [m for m in matches if os.path.lexists(m)]
        if not matches:
            if not spec.allow_absent:
                problems.append("%s was not written" % pattern)
            continue
        for path in matches:
            problem = _check_one(path, spec)
            if problem:
                problems.append(problem)
    return problems


def module_problems(
    module: str, output_dir: str, params: Optional[Mapping[str, Any]] = None
) -> List[str]:
    """Problems with *module*'s declared result files; empty when it may record success."""
    return check(MODULE_OUTPUTS.get(module, []), output_dir, params)


def step_problems(
    module: str, step: str, output_dir: str, params: Optional[Mapping[str, Any]] = None
) -> List[str]:
    """Problems with the files stage *step* of *module* must have written."""
    return check(STEP_OUTPUTS.get((module, step), []), output_dir, params)


def describe(problems: Sequence[str], what: str) -> str:
    """The error message for a run or stage that exited 0 and left *problems*."""
    return (
        "%s reported success, but its output is not usable:\n  %s\n"
        "The step is recorded as failed so a --resume runs it again. Its log is in the output "
        "directory." % (what, "\n  ".join(problems))
    )


#: How many failed inputs a warning names before it says "and N more".
_NAMED_FAILURES = 20


def _plural(count: int, unit: str) -> str:
    return "%d %s%s" % (count, unit, "" if count == 1 else "s")


def require_some_succeeded(
    what: str, attempted: int, failed: Sequence[str], unit: str = "input", cause: str = ""
) -> None:
    """Stop the step if *what* failed on every one of the *attempted* inputs; warn if on some.

    For a tool run once per input with ``check=False``, where one failing input is skipped and
    the rest go on. *failed* names the inputs it failed on. When it failed on all of them the
    failure has a common cause (a wrong database, a broken env) and the result would read as
    "nothing found", so this calls :func:`metawrap2.logging.error`. Call it before
    :meth:`~metawrap2.checkpoint.Checkpoint.done`, so no stage marker is written and a
    ``--resume`` runs the stage again. *cause* is appended to that message to say what to check.
    When only some inputs failed, one warning names them, so the gap in the tables is on record.
    Nothing happens when nothing failed or nothing was attempted.
    """
    if attempted <= 0 or not failed:
        return
    if len(failed) >= attempted:
        scope = "" if attempted == 1 else " on all %s" % _plural(attempted, unit)
        _log.error(
            "%s failed%s, so there is no result to report. The step is recorded as failed so a "
            "--resume runs it again.%s" % (what, scope, (" " + cause) if cause else "")
        )
    named = ", ".join(failed[:_NAMED_FAILURES])
    if len(failed) > _NAMED_FAILURES:
        named += " and %d more" % (len(failed) - _NAMED_FAILURES)
    _log.warning(
        "%s failed on %d of %s (%s); the output has no results for %s."
        % (
            what,
            len(failed),
            _plural(attempted, unit),
            named,
            "it" if len(failed) == 1 else "them",
        )
    )
