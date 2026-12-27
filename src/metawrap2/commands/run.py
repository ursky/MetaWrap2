"""`metawrap2 run <samples.yaml|toml> -o study/` - drive the whole pipeline from one file.

Without it, a study means chaining the modules by hand: creating intermediate directories,
moving ``final_pure_reads_*`` into ``CLEAN_READS``, concatenating reads for a co-assembly and
passing each bin directory to the next module. None of that is recorded in provenance or
resumable.

This command does that work. It takes the inputs, sets the layout, runs the steps in order with
independent samples in parallel, and skips steps that are already done.

    metawrap2 run samples.toml -o study/ -t 24
    metawrap2 run samples.toml -o study/ --dry-run     # print the plan, run nothing
    metawrap2 run samples.toml -o study/ --resume      # continue where it stopped
    metawrap2 run samples.toml -o study/ --executor slurm -j 8   # each step as a Slurm job

Each step is an ordinary ``metawrap2 <module>`` invocation built by :func:`plan_steps`, so every
step can also be run by hand; each command is the first line of its step's log in ``LOGS/`` and is
recorded in the manifest. Step state is
kept in ``<output>/.metawrap2/run_steps``, and ``--resume`` uses it to tell which steps finished.

The sample sheet is TOML, or YAML if PyYAML is installed:

    [settings]
    coassemble = true
    steps = ["read_qc", "assembly", "binning", "bin_refinement"]

    [[samples]]
    name = "ERR011347"
    r1 = "raw/ERR011347_1.fastq.gz"
    r2 = "raw/ERR011347_2.fastq.gz"

    [[samples]]
    name = "ERR011348"
    r1 = "raw/ERR011348_1.fastq.gz"
    r2 = "raw/ERR011348_2.fastq.gz"

``r2`` may be omitted for single-end data (set ``layout = "single"``) or interleaved data
(``layout = "interleaved"``). If you give a directory instead of a sample sheet, the reads in
it are paired up automatically using the conventions in :mod:`metawrap2.io.reads`.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import contextlib
import difflib
import hashlib
import json
import os
import re
import shlex
import shutil as _shutil
import subprocess
import sys
import threading
import time
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .. import cleanup as _cleanup
from .. import grouping as _grouping
from .. import interrupt as _interrupt
from .. import limits as _limits
from .. import logging as _log
from .. import progress as _progress
from .. import provenance as _provenance
from .. import readfilter as _readfilter
from .. import refinement as _refinement
from .. import runlock as _runlock
from .. import slurm as _slurm
from .. import usage as _usage
from ..cliformat import make_parser
from ..config import Settings, find_config, load_settings, slurm_options
from ..constants import BIN_EXTENSION, STATS_SUFFIX, refined_bins_dirname
from ..io import reads as _reads
from ..logfilter import duration as _duration
from ..logging import announcement, comm, error, warning
from ..manifest import COMPLETED, FAILED, INTERRUPTED, MANIFEST_NAME, Manifest, _key_difference
from ..modules import _common
from ..modules import binning as _binning
from ..modules import coverage as _coverage
from ..modules import dereplicate as _dereplicate
from ..modules import group_samples as _group_samples
from ..utils import write_text_atomic

if sys.version_info >= (3, 11):
    import tomllib as _toml
else:  # pragma: no cover - exercised on <3.11
    import tomli as _toml

#: Steps in pipeline order. Each is a module name; the driver knows how to wire each one.
ALL_STEPS: Tuple[str, ...] = (
    "read_qc",
    "group_samples",
    "assembly",
    "kraken2",
    "coverage",
    "binning",
    "bin_refinement",
    "reassemble_bins",
    "dereplicate",
    "quant_bins",
    "classify_bins",
    "annotate_bins",
    "blobology",
)

#: Steps that apply only when each sample is assembled separately: `group_samples` chooses which
#: samples share an assembly, `coverage` builds one depth table across the assemblies and
#: `dereplicate` merges the per-group bin sets into one catalogue.
COHORT_ONLY_STEPS = frozenset({"group_samples", "coverage", "dereplicate"})

#: What a cohort loses when each of those steps is left out of a pinned `steps` list.
COHORT_ONLY_LOSSES: Dict[str, str] = {
    "coverage": "one depth table across every sample",
    "dereplicate": "a non-redundant MAG catalogue",
}

#: Default steps: the genome-recovery path. kraken2, classify_bins and blobology need the largest
#: databases (~300 GB BLAST, ~90 GB Kraken2) and are opt-in via `steps`.
DEFAULT_STEPS: Tuple[str, ...] = (
    "read_qc",
    "assembly",
    "binning",
    "bin_refinement",
    "reassemble_bins",
    "quant_bins",
)

#: Default cohort steps: the same path plus the three cohort-only stages. `reassemble_bins` is left
#: out because it is the most expensive step and would run once per group; add it to `steps` if
#: wanted.
#:
#: `group_samples` is on by default because the measurement says so: on 50 gut metagenomes its
#: grouping recovered 89 dereplicated clean high-quality MAGs against 22 for one-assembly-per-sample,
#: for 19.3 GB of peak assembly memory against 1.8 GB. `--no-grouping` restores one assembly per
#: sample.
COHORT_STEPS: Tuple[str, ...] = (
    "read_qc",
    "group_samples",
    "assembly",
    "coverage",
    "binning",
    "bin_refinement",
    "dereplicate",
    "quant_bins",
)

#: Binner flags used when the sheet names none, taken from the binning module's default tier so the
#: two cannot diverge.
#:
#: CONCOCT was removed from the default on 2026-10-02 for cost. On cami2_gi it used 192 of the 213
#: CPU-hours of a three-binner run, for 10 extra GUNC-clean MAGs (74 against 64); metaBAT2+SemiBin2
#: reach 105 for much less. It is still available as --concoct. This pair is also the most chimeric
#: of the three consolidated sets measured (18.9%); see benchmarks/configurations.toml.
DEFAULT_BINNERS: Tuple[str, ...] = tuple(
    "--" + binner for binner in _binning.PRESETS[_binning.DEFAULT_PRESET]
)

#: Modules that accept -m/--memory in GB. The driver divides its budget between concurrent
#: steps and passes each one its share.
#:
#: `group_samples` is here because -m is what sizes its groups: it converts the memory grant into
#: the k-mer ceiling the largest group may hold, so `cohort -m 32` plans assemblies for 32 GB.
MEMORY_MODULES = frozenset(
    {"assembly", "binning", "bin_refinement", "reassemble_bins", "group_samples"}
)

#: Modules that take ``--cleanup``: the steps with large intermediates of their own to delete. The
#: flag is not passed to the others, which have nothing to remove, rather than being accepted and
#: ignored everywhere (`metawrap2.cleanup` says what each module removes).
#:
#: `coverage` takes the flag for one target, the catalogue-wide depth table, which is dead once the
#: per-label tables the binning steps read have been split out of it. Its BAMs are not a target:
#: `--split-bams` writes a declared output that every binning step of a cohort reads with
#: ``--bams``, so the cohort path's real disk peak is an output rather than an intermediate.
CLEANUP_MODULES = frozenset({"read_qc", "assembly", "binning", "reassemble_bins", "coverage"})

#: Fraction of its thread grant below which a step's use suggests a larger -j. It is the same
#: threshold as the mid-step warning in metawrap2.usage, so the two never disagree about what counts
#: as idle. read_qc on the three-sample tutorial cohort kept 1.2-2.0 cores busy of a large grant,
#: because its parts are largely serial (bmtagger is single-threaded, FastQC parallelises per file,
#: fastp stops scaling around 16 threads).
IDLE_GRANT_FRACTION = _usage.LOW_UTILISATION_FRACTION

#: The two study strategies, recorded in the manifest. `run` co-assembles all reads and bins the
#: result; `cohort` assembles each sample and dereplicates the per-sample bin sets. Their catalogues
#: are not comparable (genome counts, redundancy and per-genome coverage differ).
CO_ASSEMBLY = "co-assembly"
PER_SAMPLE = "per-sample"

#: Top-level key the strategy is recorded under in the study manifest.
STRATEGY_KEY = "study"

_STATE_DIR = os.path.join(".metawrap2", "run_steps")


# --- the sample sheet ---------------------------------------------------------------------


@dataclass
class Sample:
    name: str
    r1: str
    r2: Optional[str] = None
    layout: str = "paired"  # "paired" | "single" | "interleaved"

    @property
    def files(self) -> List[str]:
        return [f for f in (self.r1, self.r2) if f]

    def layout_flags(self) -> List[str]:
        if self.layout == "single":
            return ["--single-end"]
        if self.layout == "interleaved":
            return ["--interleaved"]
        return []


@dataclass
class Study:
    samples: List[Sample]
    coassemble: bool = True
    steps: Tuple[str, ...] = DEFAULT_STEPS
    module_options: Dict[str, List[str]] = field(default_factory=dict)
    #: sample name -> co-assembly group label. Empty means one assembly per sample. Filled either
    #: from a `group = ` key per `[[samples]]` in the sheet or by the `group_samples` module, which
    #: the driver runs before planning because the planner is static (see `plan_steps`).
    groups: Dict[str, str] = field(default_factory=dict)
    #: True when the sheet set `coassemble` either way, as opposed to taking the default.
    coassemble_chosen: bool = False
    #: True when the sheet named the steps. The default depends on the assembly mode, which can
    #: still change after the sheet is read (`--no-coassembly`).
    steps_chosen: bool = False
    #: True when read_qc is not in this run's steps but an earlier run of the study completed it
    #: for every sample, so the later steps read CLEAN_READS. Set by `adopt_earlier_read_qc`.
    qc_from_earlier_run: bool = False

    def extra(self, module: str) -> List[str]:
        """Extra command-line options the sheet specified for *module*."""
        return list(self.module_options.get(module, []))

    def default_steps(self) -> Tuple[str, ...]:
        """Return the default steps for the assembly mode."""
        return DEFAULT_STEPS if self.coassemble else COHORT_STEPS

    @property
    def reads_are_qcd(self) -> bool:
        """Whether the steps after read_qc read CLEAN_READS (QC'd reads) or the sheet's reads.

        True when read_qc is in this run's steps, or an earlier run completed it. Deciding this on
        ``read_qc in steps`` alone gave ``--steps binning quant_bins`` on a finished study the raw
        reads, adapters and host reads included.
        """
        return "read_qc" in self.steps or self.qc_from_earlier_run


def resolve_steps(study: Study, mode_final: bool = True) -> None:
    """Set *study*'s step list for its assembly mode.

    Called again after command-line parsing, since `--no-coassembly` changes the default. It is
    idempotent for explicitly named steps.

    *mode_final* is False when called from the sheet reader, where the mode may still change (for
    example under `metawrap2 cohort`). Then only the default is set and no steps are dropped.
    """
    if not study.steps_chosen:
        study.steps = study.default_steps()
    if study.coassemble and mode_final:
        dropped = [s for s in study.steps if s in COHORT_ONLY_STEPS]
        if dropped:
            # With one assembly and one bin set these steps do nothing useful at full cost.
            warning(
                "Co-assembling, so %s %s nothing to do (one assembly, one bin set); skipping. "
                "Set coassemble = false to run a cohort per sample."
                % (
                    ", ".join(dropped),
                    "has" if len(dropped) == 1 else "have",
                )
            )
            study.steps = tuple(s for s in study.steps if s not in COHORT_ONLY_STEPS)


def warn_if_cohort_steps_pinned(study: Study) -> None:
    """Warn when a cohort sheet's pinned `steps` omits the cohort-only stages.

    A sheet written for `metawrap2 run` usually omits `coverage` and `dereplicate`; used with
    `cohort`, it would produce per-sample bins and no catalogue.
    """
    if study.coassemble or not study.steps_chosen:
        return
    missing = [step for step in COHORT_ONLY_LOSSES if step not in study.steps]
    if not missing:
        return
    warning(
        "the sheet pins steps and omits %s, so this cohort will not produce %s. Remove `steps` "
        "from the sheet to use the cohort defaults (%s)."
        % (
            " and ".join(missing),
            " or ".join(COHORT_ONLY_LOSSES[step] for step in missing),
            " -> ".join(COHORT_STEPS),
        )
    )


#: Characters in a sheet label that make the paths built from it mean something else. The label
#: goes straight into ``READ_QC/<name>``, ``CLEAN_READS/<name>_1.fastq``, ``ASSEMBLY/<group>`` and
#: ``CLEAN_READS/GROUP_<group>_1.fastq``, so a separator writes outside the directory the label
#: belongs in and a leading dash is read as a flag by the module's parser. `SlurmRun.job_name`
#: already sanitises for the same reason.
_LABEL_ODD = re.compile(r"[\s'\"$`|;&<>()\\!*?]")

#: Sample-name prefixes that belong to the driver's own files: ``CLEAN_READS/ALL_READS_1.fastq``
#: (co-assembly) and ``CLEAN_READS/GROUP_<label>_1.fastq`` (a grouped cohort).
RESERVED_SAMPLE_PREFIXES = ("ALL_READS", "GROUP_")


def check_label(kind: str, value: str, where: str) -> None:
    """Refuse a sample or group label that would not stay inside its own directory.

    Only the spellings that change which file is written are refused; an unusual but harmless
    label is reported and kept, since every step is built as an argv list and never a shell
    string.
    """
    separators = [sep for sep in (os.sep, os.altsep) if sep]
    if any(sep in value for sep in separators) or value in (".", ".."):
        raise ValueError(
            "%s: the %s %r holds a path separator, so the directories built from it would be "
            "written outside the study. Use a plain label." % (where, kind, value)
        )
    if "\0" in value:
        raise ValueError("%s: the %s %r holds a null byte." % (where, kind, value))
    if value.startswith("-"):
        raise ValueError(
            "%s: the %s %r starts with a dash, which a module's own parser reads as an option. "
            "Use a plain label." % (where, kind, value)
        )
    if "=" in value:
        # `coverage -a <label>=<assembly>` splits on the first "=", so "pH=7" was read as "pH".
        raise ValueError(
            "%s: the %s %r holds '=', which the coverage step uses to separate a label from its "
            "assembly. Use a plain label." % (where, kind, value)
        )
    if kind == "sample name" and value.startswith(RESERVED_SAMPLE_PREFIXES):
        # CLEAN_READS/<sample>_1.fastq is a link into READ_QC; for these names it is the same
        # path as a concatenation, which then overwrote that sample's read_qc output.
        raise ValueError(
            "%s: the sample name %r starts with %s, which MetaWrap2 uses for the concatenated "
            "reads in CLEAN_READS. Use another name."
            % (where, value, " or ".join(RESERVED_SAMPLE_PREFIXES))
        )
    if _LABEL_ODD.search(value):
        warning(
            "the %s %r holds whitespace or a shell metacharacter. MetaWrap2 builds every step as "
            "an argument list, so it runs, but the paths under the study directory will hold it "
            "too." % (kind, value)
        )


def _as_option_list(value: object, module: str) -> List[str]:
    """Normalise a sheet's per-module options into an argv list."""
    if value is None:
        return []
    if isinstance(value, str):
        return shlex.split(value)
    if isinstance(value, (list, tuple)):
        return [str(v) for v in value]
    raise ValueError(
        "[modules.%s] options must be a string or a list, got %r" % (module, type(value).__name__)
    )


def load_sheet(path: str) -> Study:
    """Parse a sample sheet (TOML, or YAML when PyYAML is available)."""
    if path.lower().endswith((".yaml", ".yml")):
        try:
            import yaml
        except ImportError:
            raise ValueError(
                "%s looks like YAML but PyYAML is not installed. Either `pip install pyyaml` "
                "or write the sheet as TOML (see `metawrap2 run --example`)." % path
            ) from None
        with open(path) as fh:
            data = yaml.safe_load(fh) or {}
    else:
        with open(path, "rb") as fh:
            data = _toml.load(fh)

    raw_samples = data.get("samples") or []
    if not raw_samples:
        raise ValueError("%s defines no samples. See `metawrap2 run --example`." % path)

    samples: List[Sample] = []
    groups: Dict[str, str] = {}
    seen = set()
    for i, entry in enumerate(raw_samples, start=1):
        if not isinstance(entry, dict):
            raise TypeError("sample %d in %s is not a table/mapping" % (i, path))
        r1 = entry.get("r1") or entry.get("reads_1")
        if not r1:
            raise ValueError("sample %d in %s has no 'r1'" % (i, path))
        r2 = entry.get("r2") or entry.get("reads_2")
        layout = entry.get("layout") or ("paired" if r2 else "single")
        if layout not in ("paired", "single", "interleaved"):
            raise ValueError(
                "sample %d in %s: layout must be paired/single/interleaved, "
                "got %r" % (i, path, layout)
            )
        if layout == "paired" and not r2:
            raise ValueError(
                "sample %d in %s: layout is 'paired' but no 'r2' was given" % (i, path)
            )
        name = entry.get("name") or _reads.sample_name(r1)
        if name in seen:
            raise ValueError("%s uses the sample name %r more than once" % (path, name))
        check_label("sample name", str(name), "sample %d in %s" % (i, path))
        seen.add(name)
        samples.append(Sample(name=name, r1=r1, r2=r2, layout=layout))
        group = entry.get("group")
        if group is not None:
            if not str(group).strip():
                raise ValueError("sample %d in %s has an empty 'group'" % (i, path))
            check_label("group", str(group).strip(), "sample %d in %s" % (i, path))
            groups[name] = str(group).strip()

    # A sheet that groups some samples and not others would leave the rest in no assembly at all,
    # so it is an error rather than a partial grouping.
    if groups and len(groups) != len(samples):
        ungrouped = [s.name for s in samples if s.name not in groups]
        raise ValueError(
            "%s gives a 'group' for %d of its %d samples; %s %s none. Every sample needs a group, "
            "or none of them do (then `cohort` chooses the groups)."
            % (
                path,
                len(groups),
                len(samples),
                ", ".join(ungrouped[:5]),
                "has" if len(ungrouped) == 1 else "have",
            )
        )

    settings = data.get("settings") or {}
    chosen = bool(settings.get("steps"))
    coassemble = bool(settings.get("coassemble", True))
    coassemble_chosen = "coassemble" in settings
    steps = tuple(settings.get("steps") or (DEFAULT_STEPS if coassemble else COHORT_STEPS))
    unknown = [s for s in steps if s not in ALL_STEPS]
    if unknown:
        raise ValueError(
            "unknown step(s) %s in %s. Known steps: %s"
            % (", ".join(unknown), path, ", ".join(ALL_STEPS))
        )

    modules = data.get("modules") or {}
    # A misspelt key used to be kept and never read, so the study ran on the module's defaults.
    unknown_modules = [str(m) for m in modules if m not in ALL_STEPS]
    if unknown_modules:
        hints = []
        for name in unknown_modules:
            close = difflib.get_close_matches(name, ALL_STEPS, n=1)
            hints.append("%s (did you mean %s?)" % (name, close[0]) if close else name)
        raise ValueError(
            "unknown step(s) under [modules] in %s: %s. Options are given per step, so each key "
            "must be one of: %s" % (path, ", ".join(hints), ", ".join(ALL_STEPS))
        )
    module_options = {m: _as_option_list(v, m) for m, v in modules.items()}

    study = Study(
        samples=samples,
        coassemble=coassemble,
        coassemble_chosen=coassemble_chosen,
        steps=steps,
        module_options=module_options,
        steps_chosen=chosen,
        groups=groups,
    )
    resolve_steps(study, mode_final=False)
    return study


def study_from_directory(directory: str) -> Study:
    """Build a study by pairing up every read file in *directory*."""
    files = [os.path.join(directory, f) for f in sorted(os.listdir(directory))]
    pairs = _reads.collect_pairs(files)  # raises with an actionable message if none
    for name, r1, _r2 in pairs:
        check_label("sample name", str(name), r1)
    return Study(samples=[Sample(name=name, r1=r1, r2=r2) for name, r1, r2 in pairs])


def write_directory_sheet(directory: str, destination: str, *, coassemble: bool) -> None:
    """Write an editable TOML sheet holding the same read pairs a directory run would use.

    The point is to get at the per-module options, which a directory run has nowhere to put: the
    sheet records what the discovery found, and editing it is how a run changes a module's flags
    without re-deriving the pairs by hand. Nothing is assembled and no job is submitted.

    Paths are absolute, so the sheet can be read from any working directory. The file is opened
    "x", so an existing sheet is never overwritten: a hand-edited study is worth more than the
    convenience of regenerating one.

    Contributed in pull request 14 by Matthew Nguyen, adapted here: the filter comment names
    `--no-filter-reads`, because `run` and `cohort` ask for the filter by default from 2.1.11,
    where that pull request was written against a release that did not.
    """
    study = study_from_directory(os.path.abspath(directory))

    def quote(value: str) -> str:
        # TOML basic strings take JSON escapes, and require DEL to be escaped where JSON does not.
        return json.dumps(value, ensure_ascii=False).replace("\x7f", "\\u007f")

    lines = [
        "[settings]",
        "coassemble = %s" % ("true" if coassemble else "false"),
        "",
        "[modules]",
        "# Options passed to a module, as you would type them. The read filter is on by default",
        "# for this command; uncomment the line below to assemble every read instead.",
        '# assembly = ["%s"]' % _readfilter.OFF_FLAG,
    ]
    for sample in study.samples:
        lines += ["", "[[samples]]", "name = %s" % quote(sample.name), "r1 = %s" % quote(sample.r1)]
        if sample.r2 is not None:
            lines.append("r2 = %s" % quote(sample.r2))
    with open(destination, "x", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


#: The sheet `--example` prints. The binning tier comes from the binning module's default (the
#: sheet once listed the former `fast` preset's binners as the default), and `coassemble` matches
#: the command that printed it.
EXAMPLE_SHEET = """\
# MetaWrap2 sample sheet. Run it with:  metawrap2 %(command)s samples.toml -o study/ -t 24
# The sheet is read once, when the run starts: edits take effect on the next --resume. [limits]
# in metawrap2.toml is re-read by every step.

[settings]
# Co-assemble all samples together (true) or assemble each sample separately (false).
# `metawrap2 run` honours this line; `metawrap2 cohort` always assembles each sample separately.
coassemble = %(coassemble)s
# There is no `steps` line. The defaults are the genome-recovery path, and which steps that
# means depends on the mode: `metawrap2 cohort` adds the coverage and dereplicate stages that
# only exist when each sample is assembled on its own, and pinning a list here would switch them
# off without saying so. Use --steps/--skip to change the plan for one run. kraken2,
# classify_bins and blobology are opt-in either way, because of the databases they need.

# Extra options passed through to a module, exactly as you would type them. `binning` names the
# default tier instead of spelling out its binners, so it still means the default if the tiers
# change; `metawrap2 binning -h` lists them (--preset deep adds COMEBin and wants a GPU).
# Naming a binner (--metabat2 --semibin2 --concoct) replaces the tier rather than adding
# to it. The refinement thresholds are bin_refinement's own, written out because every MAG count
# this project reports uses them.
[modules]
binning = "--preset %(preset)s"
bin_refinement = "-c 70 -x 10"

[[samples]]
name = "ERR011347"
r1 = "RAW_READS/ERR011347_1.fastq.gz"
r2 = "RAW_READS/ERR011347_2.fastq.gz"

[[samples]]
name = "ERR011348"
r1 = "RAW_READS/ERR011348_1.fastq.gz"
r2 = "RAW_READS/ERR011348_2.fastq.gz"

# Single-end or interleaved samples set `layout` and omit r2:
# [[samples]]
# name = "SRR999"
# r1 = "RAW_READS/SRR999.fastq.gz"
# layout = "single"

# `metawrap2 cohort` chooses which samples are co-assembled together (`group_samples`). To decide
# that yourself instead, give every sample a `group` key and the step does not run:
#   group = "G1"
"""


def example_sheet(cohort: bool = False) -> str:
    """Return the example sheet for `run` or `cohort`.

    The cohort sheet sets `coassemble = false`, so `metawrap2 cohort` on it prints no override
    warning.
    """
    return EXAMPLE_SHEET % {
        "command": "cohort" if cohort else "run",
        "coassemble": "false" if cohort else "true",
        "preset": _binning.DEFAULT_PRESET,
    }


# --- the layout the driver owns -----------------------------------------------------------


class Layout:
    """Paths inside the study directory.

    Every path the driver passes to or expects from a module is defined here.
    """

    def __init__(self, root: str):
        self.root = os.path.abspath(root)

    def _p(self, *parts: str) -> str:
        return os.path.join(self.root, *parts)

    @property
    def clean_reads(self) -> str:
        return self._p("CLEAN_READS")

    def read_qc(self, sample: str) -> str:
        return self._p("READ_QC", sample)

    def clean_pair(self, sample: str) -> Tuple[str, str]:
        return (
            os.path.join(self.clean_reads, "%s_1.fastq" % sample),
            os.path.join(self.clean_reads, "%s_2.fastq" % sample),
        )

    def clean_single(self, sample: str) -> str:
        return os.path.join(self.clean_reads, "%s.fastq" % sample)

    @property
    def assembly_dir(self) -> str:
        return self._p("ASSEMBLY")

    @property
    def assembly(self) -> str:
        return os.path.join(self.assembly_dir, "final_assembly.fasta")

    def sample_assembly_dir(self, sample: str) -> str:
        return self._p("ASSEMBLY", sample)

    def sample_assembly(self, sample: str) -> str:
        return os.path.join(self.sample_assembly_dir(sample), "final_assembly.fasta")

    def group_assembly_dir(self, group: str) -> str:
        """Where one co-assembly group's assembly goes.

        The same place a single sample's assembly goes, because a group of one is a sample: a
        cohort without grouping keeps the directory names it has today.
        """
        return self._p("ASSEMBLY", group)

    def group_assembly(self, group: str) -> str:
        return os.path.join(self.group_assembly_dir(group), "final_assembly.fasta")

    def group_pair(self, group: str) -> Tuple[str, str]:
        """The concatenated reads of a multi-sample group, built by `_before_group`."""
        return (
            os.path.join(self.clean_reads, "GROUP_%s_1.fastq" % group),
            os.path.join(self.clean_reads, "GROUP_%s_2.fastq" % group),
        )

    @property
    def grouping_dir(self) -> str:
        return self._p("SAMPLE_GROUPS")

    @property
    def groups_table(self) -> str:
        return os.path.join(self.grouping_dir, _group_samples.GROUPS_TABLE)

    @property
    def coverage_dir(self) -> str:
        return self._p("COVERAGE")

    def coverage_depth(self, sample: str) -> str:
        """Return the per-sample depth table `coverage` writes for *sample*."""
        return os.path.join(self.coverage_dir, _coverage.DEPTH_DIR, "%s.txt" % sample)

    def coverage_bams(self, sample: str) -> str:
        """Return the directory where `coverage --split-bams` writes one assembly's BAMs.

        Named for the assembly (one per sample in a cohort), it holds a BAM of every sample's reads
        against that assembly, for the binners that read alignments.
        """
        return os.path.join(self.coverage_dir, _coverage.BAMS_DIR, sample)

    @property
    def binning_dir(self) -> str:
        return self._p("INITIAL_BINNING")

    def binner_bins(self, binner: str) -> str:
        return os.path.join(self.binning_dir, "%s_bins" % binner)

    def sample_binning_dir(self, sample: str) -> str:
        return self._p("INITIAL_BINNING", sample)

    def sample_binner_bins(self, sample: str, binner: str) -> str:
        return os.path.join(self.sample_binning_dir(sample), "%s_bins" % binner)

    @property
    def refinement_dir(self) -> str:
        return self._p("BIN_REFINEMENT")

    def refined_bins(self, completeness: float, contamination: float) -> str:
        return os.path.join(self.refinement_dir, refined_bins_dirname(completeness, contamination))

    def passing_bins(self, completeness: float, contamination: float) -> str:
        """The gated subset of `refined_bins` that the steps after refinement read.

        bin_refinement delivers every bin its consolidator chose, and the default consolidator
        applies no completeness gate, so its folder can hold bins no MAG analysis would use. The
        driver writes this folder beside it (`gate_refined_bins`) and passes it on, leaving the
        module's own folder and its name untouched.
        """
        return os.path.join(
            self.refinement_dir, "passing_%d_%d_bins" % (completeness, contamination)
        )

    def sample_refinement_dir(self, sample: str) -> str:
        return self._p("BIN_REFINEMENT", sample)

    def sample_refined_bins(self, sample: str, completeness: float, contamination: float) -> str:
        return os.path.join(
            self.sample_refinement_dir(sample),
            refined_bins_dirname(completeness, contamination),
        )

    def sample_passing_bins(self, sample: str, completeness: float, contamination: float) -> str:
        """`passing_bins` for one co-assembly group of a cohort."""
        return os.path.join(
            self.sample_refinement_dir(sample),
            "passing_%d_%d_bins" % (completeness, contamination),
        )

    @property
    def reassembly_dir(self) -> str:
        return self._p("BIN_REASSEMBLY")

    @property
    def reassembled_bins(self) -> str:
        return os.path.join(self.reassembly_dir, "reassembled_bins")

    def sample_reassembly_dir(self, sample: str) -> str:
        return self._p("BIN_REASSEMBLY", sample)

    def sample_reassembled_bins(self, sample: str) -> str:
        return os.path.join(self.sample_reassembly_dir(sample), "reassembled_bins")

    @property
    def catalogue_dir(self) -> str:
        return self._p("MAG_CATALOGUE")

    @property
    def catalogue_genomes(self) -> str:
        return os.path.join(self.catalogue_dir, _dereplicate.CATALOGUE_DIR)

    @property
    def kraken_dir(self) -> str:
        return self._p("KRAKEN")

    def sample_kraken_dir(self, sample: str) -> str:
        return self._p("KRAKEN", sample)

    def sample_blobology_dir(self, sample: str) -> str:
        return self._p("BLOBOLOGY", sample)

    @property
    def quant_dir(self) -> str:
        return self._p("QUANT_BINS")

    @property
    def classify_dir(self) -> str:
        return self._p("BIN_CLASSIFICATION")

    @property
    def annotate_dir(self) -> str:
        return self._p("FUNCT_ANNOT")

    @property
    def blobology_dir(self) -> str:
        return self._p("BLOBOLOGY")

    @property
    def state_dir(self) -> str:
        return self._p(_STATE_DIR)

    @property
    def log_dir(self) -> str:
        return self._p("LOGS")

    #: Top-level entries the driver writes itself, excluded from the end-of-run audit of
    #: undeclared outputs.
    DRIVER_OWNED = (
        "LOGS",
        "CLEAN_READS",
        "SAMPLE_GROUPS",
        "manifest.json",
        "run_config.json",
        "provenance.txt",
        "metawrap2.log",
    )


# --- steps -------------------------------------------------------------------------------


@dataclass
class Step:
    """One module invocation the driver will make."""

    name: str  # unique step id, e.g. "read_qc:ERR011347"
    module: str
    argv: List[str]
    parallel_group: Optional[str] = None  # steps sharing a group may run concurrently
    #: What this step reads and must produce, so --resume can check that outputs still exist and
    #: inputs have not changed (see metawrap2.manifest).
    inputs: List[str] = field(default_factory=list)
    outputs: List[str] = field(default_factory=list)

    def command(
        self,
        threads: int,
        config: Optional[str],
        global_flags: Sequence[str],
        memory_gb: Optional[int] = None,
    ) -> List[str]:
        argv = [sys.executable, "-m", "metawrap2.cli"] + list(global_flags) + [self.module]
        argv += self.argv + ["-t", str(threads)]
        # Modules that take -m get their share of the budget; N concurrent steps each given the
        # full -m could request N times the machine's RAM. A sheet that asks for a module's memory
        # itself keeps its value, in every spelling argparse accepts: checking only for "-m" let
        # the driver's share be appended after `--memory 500` and win on the shared dest.
        if (
            memory_gb is not None
            and self.module in MEMORY_MODULES
            and not _names_option(self.argv, "-m", "--memory")
        ):
            argv += ["-m", str(memory_gb)]
        if config:
            argv += ["--config", config]
        return argv

    @property
    def resume_key(self) -> List[str]:
        """What this step asks the module to do, for a resume to compare with the recorded run.

        The module and its own options, without the thread and memory shares, the GPU pinning,
        the config path and the global flags, all of which the driver chooses per run and which
        change with ``-j`` or the machine. A resume that compared the whole command would re-run
        every step whenever ``-j`` changed; one that compared nothing reused a bin set refined at
        other ``-c/-x`` thresholds. See :meth:`metawrap2.manifest.Manifest.can_skip`.

        ``--cleanup`` is left out for the same reason: it changes which intermediates survive the
        step, not what the step produces, so adding it to a ``--resume`` of a finished study must
        not re-run every assembly.
        """
        return [self.module] + [arg for arg in self.argv if arg != _cleanup.FLAG]


def step_log_path(layout: Layout, step: Step) -> str:
    """Return the path of a step's live log.

    Used by the runner and by the opening and failure banners.
    """
    return os.path.join(layout.log_dir, "%s.log" % step.name.replace(":", "_"))


# --- GPUs for concurrent steps -------------------------------------------------------------

#: Binners that train on the device ``--device`` names. The others never use a GPU.
LEARNED_BINNERS = frozenset({"semibin2", "vamb", "comebin"})


def _option_value(argv: Sequence[str], *flags: str) -> Optional[str]:
    """The value argparse would take for any of *flags* in *argv*, or None.

    Every spelling argparse accepts is read, and the last occurrence wins, as argparse does. The
    driver predicts output paths from a module's own option list (``[modules]`` in the sheet), and
    a spelling it failed to read gave it a path the module never wrote: ``--completeness 50``
    named ``metawrap_70_10_bins`` while bin_refinement wrote ``metawrap_50_5_bins``.
    """
    value = None
    for index, arg in enumerate(argv):
        for flag in flags:
            if arg == flag and index + 1 < len(argv):
                value = argv[index + 1]
            elif arg.startswith(flag + "="):
                value = arg.split("=", 1)[1]
            elif (
                _is_short(flag)
                and not arg.startswith("--")
                and arg.startswith(flag)
                and arg != flag
            ):
                # An attached short option, as in `-c50`.
                value = arg[len(flag) :]
    return value


def _is_short(flag: str) -> bool:
    return len(flag) == 2 and flag.startswith("-") and flag[1] != "-"


def _names_option(argv: Sequence[str], *flags: str) -> bool:
    """Whether *argv* carries any of *flags* at all, with or without a value."""
    for arg in argv:
        for flag in flags:
            if arg == flag or arg.startswith(flag + "="):
                return True
            if (
                _is_short(flag)
                and not arg.startswith("--")
                and arg.startswith(flag)
                and arg != flag
            ):
                return True
    return False


def step_device(step: Step) -> Optional[str]:
    """The ``--device`` a step's learned binners train on, or None if the step uses no GPU.

    Mirrors the binning module's ``_apply_preset``: an explicit ``--device`` wins, otherwise
    ``--preset deep`` without named binners means ``cuda`` and everything else the CPU.
    """
    if step.module != "binning":
        return None
    if not LEARNED_BINNERS.intersection(selected_binners(step.argv)):
        return None
    device = _option_value(step.argv, "--device")
    if device is not None:
        # In the module's own spelling, so `--device gpu` or `CUDA` is given a card as `cuda` is.
        # A value it refuses is left for the module to report.
        try:
            device = _binning.device_name(device)
        except argparse.ArgumentTypeError:
            return None
    if device is None:
        named = any("--" + b in step.argv for b in _binning.BINNERS)
        preset = _binning.resolve_preset(_option_value(step.argv, "--preset"))
        use_gpu = (preset or _binning.DEFAULT_PRESET) in _binning.GPU_PRESETS and not named
        device = "cuda" if use_gpu else _binning.DEFAULT_LEARNED_DEVICE
    return device if device.startswith("cuda") or device == "auto" else None


def assignable(step: Step) -> bool:
    """Whether the driver may choose the card for *step*.

    True for ``--device cuda`` and ``--device auto``; a step that names a card (``cuda:N``) keeps
    it.
    """
    return step_device(step) in ("cuda", "auto")


def gpu_cards(count: int) -> List[str]:
    """The ids of the first *count* cards this process may use, as ``CUDA_VISIBLE_DEVICES`` names
    them: the entries of an inherited ``CUDA_VISIBLE_DEVICES``, else ``0..count-1``.
    """
    visible = os.environ.get("CUDA_VISIBLE_DEVICES")
    if visible is not None:
        cards = [token.strip() for token in visible.split(",") if token.strip()]
        if cards == ["-1"]:
            return []
        return cards[: max(0, count)]
    return [str(index) for index in range(max(0, count))]


def card_name(card: str) -> str:
    return "cuda:%s" % card if card.isdigit() else card


class CardAllocator:
    """Gives each concurrent GPU step the least-used card, so N steps on N cards get one each.

    With more steps at a time than cards, cards are shared as evenly as possible.
    """

    def __init__(self, cards: Sequence[str]):
        self._users: Dict[str, int] = {card: 0 for card in cards}
        self._lock = threading.Lock()

    def acquire(self) -> Optional[str]:
        with self._lock:
            if not self._users:
                return None
            card = min(self._users, key=lambda c: self._users[c])  # first card among ties
            self._users[card] += 1
            return card

    def release(self, card: Optional[str]) -> None:
        if card is None:
            return
        with self._lock:
            if self._users.get(card, 0) > 0:
                self._users[card] -= 1


def pin_to_card(argv: List[str], env: Dict[str, str], device: Optional[str], card: str) -> None:
    """Point a step at *card*, in place, through ``CUDA_VISIBLE_DEVICES``.

    The step's ``--device`` is left as it is (``cuda`` or ``auto``, so ``auto`` keeps its CPU
    fallback) and the card is chosen by the environment. The child then sees one card, which its
    framework numbers 0, and `limits.gpu_preflight` reads the same variable to find the card to
    probe.

    ``--device cuda`` used to be rewritten to ``--device cuda:N`` with the environment left
    alone. ``gpu_cards`` takes its ids from an inherited ``CUDA_VISIBLE_DEVICES``, which are
    physical ids, while an index in ``--device cuda:N`` is a position in the list the child can
    see. With ``CUDA_VISIBLE_DEVICES=2,3`` and two concurrent steps, the steps were launched with
    ``--device cuda:2`` and ``--device cuda:3`` while only indices 0 and 1 existed inside each
    child, so both failed their GPU preflight (or, with a longer list, trained on the wrong card).
    """
    env["CUDA_VISIBLE_DEVICES"] = card


def gpu_share(steps: Sequence[Step], workers: int, gpus: int) -> List[str]:
    """The cards the driver hands out to a group of concurrent steps, or ``[]`` if none.

    Empty unless several steps run at once, at least one leaves the card to the driver, and the
    budget allows a GPU. With fewer cards than steps at a time, every card is listed and shared.
    """
    if workers < 2 or not any(assignable(s) for s in steps):
        return []
    return gpu_cards(gpus)[:workers]


def group_banner(count: int, module: str, workers: int, threads: int, memory_gb, cards) -> str:
    """The banner for *count* concurrent steps, e.g. ``RUNNING 2 x binning (2 at a time, 16
    threads, 60GB and 1 GPU each: cuda:0, cuda:1)``."""
    shares = ["%d threads" % threads]
    if memory_gb:
        shares.append("%dGB" % memory_gb)
    if cards:
        shares.append("1 GPU" if len(cards) >= workers else "1 of %d GPUs" % len(cards))
    each = shares[0] if len(shares) == 1 else "%s and %s" % (", ".join(shares[:-1]), shares[-1])
    names = ": " + ", ".join(card_name(c) for c in cards) if cards else ""
    return "RUNNING %d x %s (%d at a time, %s each%s)" % (count, module, workers, each, names)


def _qc_output_reads(layout: Layout, sample: Sample) -> List[str]:
    """Return read_qc's cleaned reads for *sample*, before the driver links them."""
    out = layout.read_qc(sample.name)
    if sample.layout == "single":
        return [os.path.join(out, "final_pure_reads_1.fastq")]
    return [
        os.path.join(out, "final_pure_reads_1.fastq"),
        os.path.join(out, "final_pure_reads_2.fastq"),
    ]


def clean_reads_for(layout: Layout, study: Study, sample: Sample, ran_read_qc: bool) -> List[str]:
    """Return the reads later steps use for *sample*: QC'd if read_qc ran, else the input."""
    if not ran_read_qc:
        return list(sample.files)
    if sample.layout == "single":
        return [layout.clean_single(sample.name)]
    return list(layout.clean_pair(sample.name))


def assembly_groups(study: Study) -> List[Tuple[str, List[Sample]]]:
    """The co-assembly groups, as ``(label, samples)`` in label order.

    With no grouping every sample is its own group, labelled with its own name, so the plan is the
    one a cohort has today. With grouping, a label names several samples whose reads are
    concatenated before assembly.
    """
    if not study.groups:
        return [(sample.name, [sample]) for sample in study.samples]
    members: Dict[str, List[Sample]] = {}
    for sample in study.samples:
        members.setdefault(study.groups[sample.name], []).append(sample)
    return [(label, members[label]) for label in sorted(members)]


def group_reads_for(
    layout: Layout, study: Study, group: str, samples: Sequence[Sample], ran_read_qc: bool
) -> List[str]:
    """The reads a group's assembly is given.

    A group of one is assembled from that sample's own reads, with nothing copied. A larger group
    reads the concatenation `_before_group` builds, which is the same arrangement the co-assembly
    path uses for ALL_READS.
    """
    if len(samples) == 1:
        return clean_reads_for(layout, study, samples[0], ran_read_qc)
    per_sample = [clean_reads_for(layout, study, s, ran_read_qc) for s in samples]
    pair = layout.group_pair(group)
    return list(pair) if all(len(reads) > 1 for reads in per_sample) else [pair[0]]


def coassembly_is_paired(layout: Layout, study: Study) -> bool:
    """Whether the co-assembly's ALL_READS files are a pair.

    Decided over every sample, so one single-end sample makes the whole co-assembly single-end.
    ``concatenate_for_coassembly`` then writes ALL_READS_1 alone, and both `assembly` and
    `reassemble_bins` are given ``-1`` alone. Sizing this from the first sample gave
    `reassemble_bins` an ``ALL_READS_2`` holding only the paired samples' R2, with a different
    record count and order from ALL_READS_1.
    """
    ran_read_qc = study.reads_are_qcd
    per_sample = [clean_reads_for(layout, study, s, ran_read_qc) for s in study.samples]
    return all(len(reads) > 1 for reads in per_sample)


#: The steps whose module reads a short-read pair and refuses anything else: `assembly` needs both
#: mates, and `reassemble_bins` requires -1 and -2.
PAIRED_ONLY_STEPS = ("assembly", "reassemble_bins")


def unpaired_samples_problem(study: Study) -> Optional[str]:
    """Why this study cannot run its assembly or reassembly steps, or None if it can.

    A single-end sample, and an interleaved one when read_qc (which splits it into two mates) is
    not in the steps, reach those modules as one read file. Both refuse that, so the plan would
    fail at the assembly step after hours of read_qc, and on every --resume after. The
    co-assembly also dropped every paired sample's R2 to match. Refused here instead, before
    anything runs.
    """
    wanted = [step for step in PAIRED_ONLY_STEPS if step in study.steps]
    if not wanted:
        return None
    ran_read_qc = study.reads_are_qcd
    single = [s.name for s in study.samples if s.layout == "single"]
    interleaved = [s.name for s in study.samples if s.layout == "interleaved" and not ran_read_qc]
    if not single and not interleaved:
        return None
    lines = [
        "the %s step%s need%s paired-end reads (a forward and a reverse file per sample), and "
        "this study has:"
        % (" and ".join(wanted), "s" if len(wanted) > 1 else "", "" if len(wanted) > 1 else "s")
    ]
    if single:
        lines.append(
            "  single-end sample(s): %s. MetaWrap2 assembles and reassembles paired reads only."
            % ", ".join(single[:10])
        )
    if interleaved:
        lines.append(
            "  interleaved sample(s) with read_qc not in the steps: %s. read_qc splits an "
            "interleaved file into two mates; add read_qc to the steps, or split the file and "
            "give r1 and r2 in the sheet." % ", ".join(interleaved[:10])
        )
    lines.append("Nothing was run. Remove those samples from the sheet or give them as pairs.")
    return "\n".join(lines)


def plan_steps(study: Study, layout: Layout) -> List[Step]:
    """Turn a study into the ordered list of module invocations to make.

    It touches no files, so ``--dry-run`` shows the plan a real run would execute. Group membership
    is therefore decided before planning, by `compute_groups` in :func:`main`.
    """
    steps: List[Step] = []
    ran_read_qc = study.reads_are_qcd
    all_reads: List[str] = []
    for sample in study.samples:
        all_reads += clean_reads_for(layout, study, sample, ran_read_qc)

    if "read_qc" in study.steps:
        for sample in study.samples:
            argv = ["-1", sample.r1]
            if sample.r2:
                argv += ["-2", sample.r2]
            argv += sample.layout_flags()
            argv += ["-o", layout.read_qc(sample.name)]
            steps.append(
                Step(
                    name="read_qc:%s" % sample.name,
                    module="read_qc",
                    argv=argv + study.extra("read_qc"),
                    parallel_group="read_qc",
                    inputs=sample.files,
                    outputs=_qc_output_reads(layout, sample),
                )
            )

    if "assembly" in study.steps:
        if study.coassemble:
            paired_coassembly = coassembly_is_paired(layout, study)
            argv = ["-1", os.path.join(layout.clean_reads, "ALL_READS_1.fastq")]
            if paired_coassembly:
                argv += ["-2", os.path.join(layout.clean_reads, "ALL_READS_2.fastq")]
            argv += ["-o", layout.assembly_dir]
            steps.append(
                Step(
                    name="assembly",
                    module="assembly",
                    argv=argv + study.extra("assembly"),
                    inputs=[os.path.join(layout.clean_reads, "ALL_READS_1.fastq")],
                    outputs=[layout.assembly],
                )
            )
        else:
            for group, members in assembly_groups(study):
                reads = group_reads_for(layout, study, group, members, ran_read_qc)
                argv = ["-1", reads[0]]
                if len(reads) > 1:
                    argv += ["-2", reads[1]]
                argv += ["-o", layout.group_assembly_dir(group)]
                # On by default for a grouped study: the filtered pair goes to the assembler and
                # nothing else, which is the only case the filter was measured on. Put before the
                # sheet's own options below, so `[modules] assembly = ["--no-filter-reads"]` wins.
                argv += _readfilter.assembly_step_flags(len(reads) > 1)
                steps.append(
                    Step(
                        name="assembly:%s" % group,
                        module="assembly",
                        argv=argv + study.extra("assembly"),
                        parallel_group="assembly",
                        inputs=reads,
                        outputs=[layout.group_assembly(group)],
                    )
                )

    binning_opts = binning_options(study)
    comp, cont = _quality_thresholds(study)
    if study.coassemble:
        steps += _coassembly_steps(study, layout, all_reads, binning_opts, comp, cont)
    else:
        steps += _cohort_steps(study, layout, ran_read_qc, all_reads, binning_opts, comp, cont)
    return steps


def _final_bins(study: Study, layout: Layout, binning_opts: Sequence[str]) -> str:
    """Return the bin folder later steps read in a co-assembly study: the last one produced.

    After refinement that is the gated folder, not the module's own: see `gate_refined_bins`.
    """
    comp, cont = _quality_thresholds(study)
    if "reassemble_bins" in study.steps:
        return layout.reassembled_bins
    if "bin_refinement" in study.steps:
        return layout.passing_bins(comp, cont)
    return layout.binner_bins(selected_binners(binning_opts)[0])


def _sample_final_bins(
    study: Study, layout: Layout, sample: str, binning_opts: Sequence[str]
) -> str:
    """Return the bin folder later steps read for one sample of a cohort.

    After refinement that is the gated folder, not the module's own: see `gate_refined_bins`.
    """
    comp, cont = _quality_thresholds(study)
    if "reassemble_bins" in study.steps:
        return layout.sample_reassembled_bins(sample)
    if "bin_refinement" in study.steps:
        return layout.sample_passing_bins(sample, comp, cont)
    return layout.sample_binner_bins(sample, selected_binners(binning_opts)[0])


def _coassembly_steps(
    study: Study,
    layout: Layout,
    all_reads: List[str],
    binning_opts: List[str],
    comp: float,
    cont: float,
) -> List[Step]:
    """Plan the steps after assembly when all samples are co-assembled.

    One assembly and one bin set, so one of each downstream step.
    """
    steps: List[Step] = []
    if "kraken2" in study.steps:
        steps.append(
            Step(
                name="kraken2",
                module="kraken2",
                argv=["-o", layout.kraken_dir]
                + study.extra("kraken2")
                + all_reads
                + [layout.assembly],
                inputs=all_reads + [layout.assembly],
                outputs=[os.path.join(layout.kraken_dir, "kronagram.html")],
            )
        )

    if "binning" in study.steps:
        steps.append(
            Step(
                name="binning",
                module="binning",
                argv=["-a", layout.assembly, "-o", layout.binning_dir] + binning_opts + all_reads,
                inputs=[layout.assembly] + all_reads,
                outputs=[layout.binner_bins(b) for b in selected_binners(binning_opts)],
            )
        )

    if "bin_refinement" in study.steps:
        # Pass only the bin sets binning produces, one -b each, so a path is never split on a
        # comma. A fixed -A/-B/-C failed when other binners were selected.
        selected = selected_binners(binning_opts)
        argv = ["-o", layout.refinement_dir]
        for binner in selected:
            argv += ["-b", layout.binner_bins(binner)]
        steps.append(
            Step(
                name="bin_refinement",
                module="bin_refinement",
                argv=argv + study.extra("bin_refinement"),
                inputs=[layout.binner_bins(b) for b in selected],
                outputs=[layout.refined_bins(comp, cont)],
            )
        )

    # The refined set gated on -c/-x (`gate_refined_bins`); without refinement, the first binner
    # that was run.
    best_bins = (
        layout.passing_bins(comp, cont)
        if "bin_refinement" in study.steps
        else layout.binner_bins(selected_binners(binning_opts)[0])
    )

    if "reassemble_bins" in study.steps:
        argv = [
            "-b",
            best_bins,
            "-o",
            layout.reassembly_dir,
            "-1",
            os.path.join(layout.clean_reads, "ALL_READS_1.fastq"),
        ]
        if coassembly_is_paired(layout, study):
            argv += ["-2", os.path.join(layout.clean_reads, "ALL_READS_2.fastq")]
        steps.append(
            Step(
                name="reassemble_bins",
                module="reassemble_bins",
                argv=argv + study.extra("reassemble_bins"),
                inputs=[best_bins, os.path.join(layout.clean_reads, "ALL_READS_1.fastq")],
                outputs=[layout.reassembled_bins],
            )
        )
    final_bins = _final_bins(study, layout, binning_opts)

    if "quant_bins" in study.steps:
        steps.append(
            Step(
                name="quant_bins",
                module="quant_bins",
                argv=["-b", final_bins, "-a", layout.assembly, "-o", layout.quant_dir]
                + study.extra("quant_bins")
                + all_reads,
                inputs=[final_bins, layout.assembly] + all_reads,
                outputs=[os.path.join(layout.quant_dir, "bin_abundance_table.tsv")],
            )
        )

    steps += _bin_annotation_steps(study, layout, final_bins)

    if "blobology" in study.steps:
        steps.append(
            Step(
                name="blobology",
                module="blobology",
                argv=["-a", layout.assembly, "-o", layout.blobology_dir, "--bins", final_bins]
                + study.extra("blobology")
                + all_reads,
                inputs=[layout.assembly, final_bins] + all_reads,
                outputs=[os.path.join(layout.blobology_dir, "blobplot_figures")],
            )
        )
    return steps


def _bin_annotation_steps(study: Study, layout: Layout, bins: str) -> List[Step]:
    """Plan classify_bins and annotate_bins, which take only a folder of bins.

    Shared by both modes, which differ only in the folder: the catalogue or the single bin set.
    """
    steps: List[Step] = []
    if "classify_bins" in study.steps:
        steps.append(
            Step(
                name="classify_bins",
                module="classify_bins",
                argv=["-b", bins, "-o", layout.classify_dir] + study.extra("classify_bins"),
                inputs=[bins],
                outputs=[os.path.join(layout.classify_dir, "bin_taxonomy.tsv")],
            )
        )
    if "annotate_bins" in study.steps:
        steps.append(
            Step(
                name="annotate_bins",
                module="annotate_bins",
                argv=["-b", bins, "-o", layout.annotate_dir] + study.extra("annotate_bins"),
                inputs=[bins],
                outputs=[os.path.join(layout.annotate_dir, "bin_funct_annotations")],
            )
        )
    return steps


def _cohort_steps(
    study: Study,
    layout: Layout,
    ran_read_qc: bool,
    all_reads: List[str],
    binning_opts: List[str],
    comp: float,
    cont: float,
) -> List[Step]:
    """Plan the steps after assembly when the samples are not all co-assembled together.

    One coverage pass across all assemblies, per-assembly binning on that depth table, per-assembly
    refinement, then one dereplication into a catalogue used by quantification and annotation.

    Everything after assembly is keyed by co-assembly group, not by sample. Without grouping each
    group is one sample and the plan is unchanged, which is why the per-group paths come from the
    same ``Layout.sample_*`` methods: a group of one is a sample, under the sample's own name.
    Coverage is the exception, and stays per sample: its columns are samples, so every sample's
    reads are mapped against the catalogue of group assemblies.

    Each per-group stage is a parallel group, so groups run through a stage together and the
    driver divides the thread budget between them.
    """
    steps: List[Step] = []
    grouped = assembly_groups(study)
    groups = [label for label, _members in grouped]
    reads_of = {
        label: group_reads_for(layout, study, label, members, ran_read_qc)
        for label, members in grouped
    }

    if "kraken2" in study.steps:
        for group in groups:
            steps.append(
                Step(
                    name="kraken2:%s" % group,
                    module="kraken2",
                    argv=["-o", layout.sample_kraken_dir(group)]
                    + study.extra("kraken2")
                    + reads_of[group]
                    + [layout.group_assembly(group)],
                    parallel_group="kraken2",
                    inputs=reads_of[group] + [layout.group_assembly(group)],
                    outputs=[os.path.join(layout.sample_kraken_dir(group), "kronagram.html")],
                )
            )

    # One coverage pass for the cohort: every sample's reads against the concatenation of all
    # assemblies. That is N alignments instead of N per assembly.
    cohort_coverage = "coverage" in study.steps
    # metaBAT2 and MaxBin2 use a depth table; SemiBin2, VAMB, COMEBin and CONCOCT read alignments
    # and refuse `--depth`. If any of those is selected (the default includes SemiBin2), coverage
    # must also write per-assembly BAMs.
    needs_bams = [b for b in selected_binners(binning_opts) if b in _binning.BAM_BINNERS]
    if cohort_coverage:
        argv: List[str] = []
        for group in groups:
            argv += ["-a", "%s=%s" % (group, layout.group_assembly(group))]
        argv += ["-o", layout.coverage_dir]
        outputs = [layout.coverage_depth(g) for g in groups]
        if needs_bams and "binning" in study.steps:
            argv += ["--split-bams"]
            # Declared as outputs, so a resume notices them deleted to reclaim disk. Without
            # this, coverage was skipped on its intact depth tables and every binning step was
            # handed a --bams directory that was gone.
            outputs += [layout.coverage_bams(g) for g in groups]
            comm(
                "%s %s the alignments, not a coverage table, so the coverage stage also splits the "
                "catalogue BAMs into one set per assembly"
                % (
                    ", ".join("--" + b for b in needs_bams),
                    "read" if len(needs_bams) > 1 else "reads",
                )
            )
        steps.append(
            Step(
                name="coverage",
                module="coverage",
                argv=argv + study.extra("coverage") + all_reads,
                inputs=[layout.group_assembly(g) for g in groups] + all_reads,
                outputs=outputs,
            )
        )

    if "binning" in study.steps:
        for group in groups:
            argv = ["-a", layout.group_assembly(group), "-o", layout.sample_binning_dir(group)]
            if cohort_coverage:
                # This assembly's contigs with every sample's depths; no alignment in this step.
                argv += ["--depth", layout.coverage_depth(group)]
                inputs = [layout.group_assembly(group), layout.coverage_depth(group)]
                if needs_bams:
                    # BAMs for the binners that need alignments; the table still serves metaBAT2
                    # and MaxBin2.
                    argv += ["--bams", layout.coverage_bams(group)]
            else:
                # Without the coverage stage, binning uses this group's own coverage.
                argv += reads_of[group]
                inputs = [layout.group_assembly(group)] + reads_of[group]
            steps.append(
                Step(
                    name="binning:%s" % group,
                    module="binning",
                    argv=argv + binning_opts,
                    parallel_group="binning",
                    inputs=inputs,
                    outputs=[
                        layout.sample_binner_bins(group, b) for b in selected_binners(binning_opts)
                    ],
                )
            )

    if "bin_refinement" in study.steps:
        selected = selected_binners(binning_opts)
        for group in groups:
            argv = ["-o", layout.sample_refinement_dir(group)]
            for binner in selected:
                argv += ["-b", layout.sample_binner_bins(group, binner)]
            steps.append(
                Step(
                    name="bin_refinement:%s" % group,
                    module="bin_refinement",
                    argv=argv + study.extra("bin_refinement"),
                    parallel_group="bin_refinement",
                    inputs=[layout.sample_binner_bins(group, b) for b in selected],
                    outputs=[layout.sample_refined_bins(group, comp, cont)],
                )
            )

    if "reassemble_bins" in study.steps:
        for group in groups:
            bins = (
                layout.sample_passing_bins(group, comp, cont)
                if "bin_refinement" in study.steps
                else layout.sample_binner_bins(group, selected_binners(binning_opts)[0])
            )
            reads = reads_of[group]
            argv = ["-b", bins, "-o", layout.sample_reassembly_dir(group), "-1", reads[0]]
            if len(reads) > 1:
                argv += ["-2", reads[1]]
            steps.append(
                Step(
                    name="reassemble_bins:%s" % group,
                    module="reassemble_bins",
                    argv=argv + study.extra("reassemble_bins"),
                    parallel_group="reassemble_bins",
                    inputs=[bins] + reads,
                    outputs=[layout.sample_reassembled_bins(group)],
                )
            )

    per_sample_bins = [_sample_final_bins(study, layout, g, binning_opts) for g in groups]
    catalogue = layout.catalogue_genomes
    if "dereplicate" in study.steps:
        argv = []
        for bins in per_sample_bins:
            argv += ["-b", bins]
        argv += ["-o", layout.catalogue_dir]
        steps.append(
            Step(
                name="dereplicate",
                module="dereplicate",
                argv=argv + study.extra("dereplicate"),
                inputs=per_sample_bins,
                outputs=[catalogue],
            )
        )
    # Without dereplication there is no single cohort bin folder, so the first sample's is used.
    final_bins = catalogue if "dereplicate" in study.steps else per_sample_bins[0]

    if "quant_bins" in study.steps:
        # Against the catalogue, with no -a: near-identical MAGs from different samples would
        # split reads, and there is no single assembly.
        steps.append(
            Step(
                name="quant_bins",
                module="quant_bins",
                argv=["-b", final_bins, "-o", layout.quant_dir]
                + study.extra("quant_bins")
                + all_reads,
                inputs=[final_bins] + all_reads,
                outputs=[os.path.join(layout.quant_dir, "bin_abundance_table.tsv")],
            )
        )

    steps += _bin_annotation_steps(study, layout, final_bins)

    if "blobology" in study.steps:
        for group, bins in zip(groups, per_sample_bins):
            steps.append(
                Step(
                    name="blobology:%s" % group,
                    module="blobology",
                    argv=[
                        "-a",
                        layout.group_assembly(group),
                        "-o",
                        layout.sample_blobology_dir(group),
                        "--bins",
                        bins,
                    ]
                    + study.extra("blobology")
                    + reads_of[group],
                    parallel_group="blobology",
                    inputs=[layout.group_assembly(group), bins] + reads_of[group],
                    outputs=[os.path.join(layout.sample_blobology_dir(group), "blobplot_figures")],
                )
            )
    return steps


def with_cleanup(steps: Sequence[Step]) -> List[Step]:
    """Add ``--cleanup`` to the planned steps whose module takes it, in place.

    Kept out of `plan_steps`, which is what ``--dry-run`` prints and what the tests read, so the
    plan is the same shape either way. A module not in :data:`CLEANUP_MODULES` is left alone
    instead of being handed a flag it does not have.

    The driver deletes nothing itself: each step removes its own intermediates, inside its own
    output directory. The concatenated ``CLEAN_READS/ALL_READS_*`` and ``GROUP_*`` files are the
    driver's and stay, because they are declared inputs of the assembly and reassembly steps and a
    resume re-runs a step whose declared input is missing.
    """
    for step in steps:
        if step.module in CLEANUP_MODULES and _cleanup.FLAG not in step.argv:
            step.argv = step.argv + [_cleanup.FLAG]
    return list(steps)


def selected_binners(binning_options: Sequence[str]) -> List[str]:
    """Return the binners a set of `binning` options selects, in the order refinement gets them.

    The order comes from the binning module's ``BINNERS``, so new binners need no edit here.
    ``--preset`` is resolved from the binning module's table with the same precedence: named
    binners win, and the preset is used only when none is named.
    """
    selected = [b for b in _binning.BINNERS if "--" + b in binning_options]
    if selected:
        return selected
    named_preset = _option_value(binning_options, "--preset")
    if named_preset is not None:
        preset = _binning.PRESETS.get(_binning.resolve_preset(named_preset) or "")
        if preset:
            return [b for b in _binning.BINNERS if b in preset]
    return [b.lstrip("-") for b in DEFAULT_BINNERS]


def binning_options(study: Study) -> List[str]:
    """The `binning` options every binning step gets.

    The sheet's options are added to the default binners rather than replacing them, unless they
    name binners or a preset themselves. ``binning = "-l 2500"`` otherwise left the module with no
    binner at all ("You must select at least one binning method"), while the plan and the declared
    outputs still said metaBAT2 + SemiBin2.
    """
    opts = study.extra("binning")
    if not opts:
        return list(DEFAULT_BINNERS)
    if any("--" + binner in opts for binner in _binning.BINNERS):
        return opts
    if _names_option(opts, "--preset"):
        return opts
    return opts + list(DEFAULT_BINNERS)


def _quality_thresholds(study: Study) -> Tuple[float, float]:
    """Return the -c/-x the refinement step will use, which name its output directory.

    bin_refinement writes ``metawrap_<c>_<x>_bins``, and the driver passes that path on.

    The values stay as given (``-c 72.5`` is 72.5), because `gate_refined_bins` selects on them
    and bin_refinement reads them as floats. Only the directory names drop the fraction, the same
    way `refined_bins_dirname` does. Truncating here gated ``-c 72.5 -x 7.5`` at 72/7.
    """
    comp, cont = 70.0, 10.0  # bin_refinement's own defaults
    opts = study.extra("bin_refinement")
    for flags, default in ((("-c", "--completeness"), comp), (("-x", "--contamination"), cont)):
        raw = _option_value(opts, *flags)
        try:
            value = default if raw is None else float(raw)
        except ValueError:
            value = default
        if flags[0] == "-c":
            comp = value
        else:
            cont = value
    return comp, cont


# --- step state ---------------------------------------------------------------------------


class StepState:
    """Decide what a resume may skip, using the study's manifest.

    The manifest records each step's command, timing, declared inputs and outputs with content
    fingerprints, and its outcome. A step re-runs when its outputs are missing or its inputs
    have changed.
    """

    def __init__(self, layout: Layout, resume: bool, strict_fingerprints: bool = False):
        self.manifest = Manifest(os.path.join(layout.state_dir, MANIFEST_NAME))
        self.resume = resume
        self.strict = strict_fingerprints

    def skip_reason(self, step: Step) -> Optional[str]:
        """Return why *step* may be skipped, or None if it must run."""
        if not self.resume:
            return None
        ok, reason = self.manifest.can_skip(step.name, whole_file=self.strict, key=step.resume_key)
        return reason if ok else None

    def rerun_reason(self, step: Step) -> str:
        """Return why a step is re-run despite --resume, for a message."""
        _ok, reason = self.manifest.can_skip(step.name, whole_file=self.strict, key=step.resume_key)
        changed = self._changed_since_last_attempt(step)
        if changed and changed not in reason:
            reason = "%s, and %s" % (reason, changed)
        return reason

    def _changed_since_last_attempt(self, step: Step) -> Optional[str]:
        """Why the last attempt of an unfinished *step* worked on something else, or None.

        Its options (the resume key) or its inputs differ from the ones recorded when it started.
        """
        record = self.manifest.step(step.name)
        if record is None or record.status == COMPLETED:
            return None
        recorded_key = record.resume_key
        if recorded_key is not None and recorded_key != step.resume_key:
            return "it ran with different options (%s)" % _key_difference(
                recorded_key, step.resume_key
            )
        return record.inputs_unchanged(whole_file=self.strict)

    def redo_from_scratch(self, step: Step) -> bool:
        """Whether a re-run of *step* must discard the stages its last attempt finished.

        True when the last attempt completed and the driver is re-running it anyway, which means
        its inputs, its outputs or its options changed. The step's own stage markers then describe
        work done on something else, so the child is given ``--force`` instead of ``--resume``.

        Also True when the last attempt failed or was interrupted but ran with other options or
        on other inputs. Giving that one ``--resume`` let the child reuse the stages it had
        finished under the old options (a binning step's metaBAT2 bins at the old ``-l``, beside
        new SemiBin2 bins), and the manifest then recorded the mixture under the new options.

        False when the step never ran, or its last attempt failed or was interrupted with the same
        options and inputs: there the markers are the point of ``--resume``, and the child
        continues at the stage it stopped on.
        """
        record = self.manifest.step(step.name)
        if record is None:
            return False
        return record.status == COMPLETED or self._changed_since_last_attempt(step) is not None

    def start(
        self,
        step: Step,
        command: Sequence[str],
        grant: Optional[Dict[str, Any]] = None,
        key: Optional[Sequence[str]] = None,
    ) -> float:
        return self.manifest.start(step.name, command, step.inputs, grant=grant, key=key)

    def finish(
        self,
        step: Step,
        started: float,
        status: str,
        log: Optional[str] = None,
        usage: Optional[Dict[str, Any]] = None,
    ) -> None:
        self.manifest.finish(step.name, started, status, outputs=step.outputs, log=log, usage=usage)


def strategy_record(study: Study) -> Dict[str, Any]:
    """Return how this study's catalogue was built: strategy, sample count, and dereplication.

    A per-sample study without `dereplicate` keeps redundant per-sample bin sets, so its genome
    count is not comparable with a co-assembly's.
    """
    return {
        "strategy": CO_ASSEMBLY if study.coassemble else PER_SAMPLE,
        "samples": len(study.samples),
        "dereplicated": "dereplicate" in study.steps,
        # Genome counts are not comparable across group counts either: two samples pooled recover
        # organisms neither recovers alone, so the number of assemblies belongs in the record.
        "assemblies": 1 if study.coassemble else len(assembly_groups(study)),
    }


def record_strategy(state: StepState, study: Study) -> Dict[str, Any]:
    """Record the strategy in the study manifest under a top-level `study` key.

    `metawrap2 status <study> --json` prints it. No schema change is needed: older manifests have
    no `study` block, and readers use `data["steps"]`.
    """
    record = strategy_record(study)
    state.manifest.data[STRATEGY_KEY] = record
    state.manifest.save()
    return record


def _step_order(name: str) -> Tuple[int, str]:
    """Sort key putting a step name in pipeline order, then by sample or group label.

    A step id is ``<module>`` or ``<module>:<label>``; an unknown module sorts last so a future
    step is still listed.
    """
    module = name.split(":", 1)[0]
    index = ALL_STEPS.index(module) if module in ALL_STEPS else len(ALL_STEPS)
    return index, name


def write_study_provenance(state: StepState, layout: Layout, study: Study) -> str:
    """Write the study's ``provenance.txt``: the catalogue strategy, each step, and the total cost.

    Totals cover the completed steps in the manifest, including those a ``--resume`` skipped, so
    they describe the whole study. Wall-clock is the span from the first step's start to the
    last one's finish; the summed step time is also given, since parallel steps overlap. Peak
    memory is the largest single step. Each step's own provenance.txt is in its output directory.
    Returns the path written.
    """
    from .. import __version__

    strategy = state.manifest.data.get(STRATEGY_KEY) or strategy_record(study)
    rows = state.manifest.completed_usage()
    total = _provenance.total_usage([usage for _name, usage in rows])
    lines = ["MetaWrap2 study provenance", "=" * 60, ""]
    lines.append("study:              %s" % layout.root)
    lines.append("MetaWrap2:          %s" % __version__)
    lines.append("written:            %s" % time.strftime("%Y-%m-%dT%H:%M:%S"))
    lines.append(
        "catalogue strategy: %s, %d sample(s), dereplication %s"
        % (
            strategy.get("strategy", "?"),
            strategy.get("samples", 0),
            "on" if strategy.get("dereplicated") else "off",
        )
    )
    lines.append("")
    lines.append("Steps (from %s):" % os.path.join(_STATE_DIR, MANIFEST_NAME))
    width = max([len(name) for name in state.manifest.data["steps"]] + [4])
    # `Manifest.summary` gives insertion order, and the manifest is saved with sorted keys, so a
    # fresh run listed the steps in pipeline order and every resume listed them alphabetically.
    for record in sorted(state.manifest.summary(), key=lambda r: _step_order(str(r["name"]))):
        cost = (
            _provenance.describe_cost(record.get("usage") or {})
            if record.get("status") == COMPLETED
            else ""
        )
        row = "  %-*s  %-11s  %s" % (width, record["name"], record.get("status", "?"), cost)
        lines.append(row.rstrip())
    lines.append("")
    if rows:
        span = state.manifest.completed_span_seconds()
        lines.append("Total over %d completed step(s):" % len(rows))
        cpu = _provenance.cpu_seconds(total)
        if cpu is not None:
            lines.append("  CPU-hours:    %.2f" % (cpu / 3600.0))
        if span is not None:
            lines.append(
                "  wall-clock:   %s (first step start to last step finish)" % _duration(span)
            )
        lines.append(
            "  step time:    %s (summed over steps)" % _duration(total.get("wall_seconds", 0))
        )
        if total.get("peak_rss_bytes"):
            peak_step = max(rows, key=lambda row: row[1].get("peak_rss_bytes") or 0)[0]
            lines.append(
                "  peak memory:  %s (%s)" % (_usage.human(total["peak_rss_bytes"]), peak_step)
            )
    else:
        lines.append("No step has completed yet.")
    lines.append("")
    lines.append("Each step's provenance.txt, run_config.json and run_commands.txt are in its")
    lines.append("output directory; its log is in LOGS/.")
    lines.append("")
    path = os.path.join(layout.root, _provenance.PROVENANCE_NAME)
    # Written atomically: this runs from run_study's `finally`, during the unwind of an interrupt,
    # which is when a second signal arrives.
    write_text_atomic(path, "\n".join(lines))
    return path


# --- the driver ---------------------------------------------------------------------------


def _link_or_copy(src: str, dest: str) -> None:
    """Symlink *dest* to *src*, or copy if symlinks are not supported."""
    if os.path.lexists(dest):
        os.remove(dest)
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    try:
        os.symlink(os.path.abspath(src), dest)
    except OSError:  # e.g. a filesystem with no symlink support
        import shutil

        shutil.copyfile(src, dest)


def collect_clean_reads(layout: Layout, study: Study, dry_run: bool) -> None:
    """Expose read_qc's output as CLEAN_READS/<sample>_1.fastq etc. for the later steps.

    Uses symlinks (the tutorial uses ``mv``), so the QC output directory stays intact for its
    provenance record and for --resume.
    """
    for sample in study.samples:
        produced = _qc_output_reads(layout, sample)
        if sample.layout == "single":
            targets = [layout.clean_single(sample.name)]
        else:
            targets = list(layout.clean_pair(sample.name))
        for src, dest in zip(produced, targets):
            if dry_run:
                comm("(dry run) would link %s -> %s" % (dest, src))
                continue
            if not os.path.isfile(src):
                error(
                    "read_qc did not produce %s.\nThe %s step must have failed; look at "
                    "%s."
                    % (
                        src,
                        sample.name,
                        os.path.join(layout.log_dir, "read_qc_%s.log" % sample.name),
                    )
                )
            _link_or_copy(src, dest)


def concatenate_for_coassembly(layout: Layout, study: Study, dry_run: bool) -> None:
    """Build the ALL_READS files a co-assembly needs, skipping the work if they are current."""
    groups: List[Tuple[str, List[str]]] = []
    # One file when any sample is single-end, so ALL_READS_1 and ALL_READS_2 never hold different
    # sets of samples. See `coassembly_is_paired`.
    for index in range(2 if coassembly_is_paired(layout, study) else 1):
        sources = []
        for sample in study.samples:
            reads = clean_reads_for(layout, study, sample, study.reads_are_qcd)
            if index < len(reads):
                sources.append(reads[index])
        groups.append(
            (os.path.join(layout.clean_reads, "ALL_READS_%d.fastq" % (index + 1)), sources)
        )

    for dest, sources in groups:
        _concatenate(dest, sources, dry_run)


def concatenate_for_groups(layout: Layout, study: Study, dry_run: bool) -> None:
    """Build the GROUP_<label>_{1,2}.fastq files each multi-sample co-assembly reads.

    The per-group form of :func:`concatenate_for_coassembly`, with the same freshness check, so a
    --resume does not rewrite reads that are already current. A group of one sample is assembled
    from its own reads and nothing is written for it.
    """
    ran_read_qc = study.reads_are_qcd
    for group, members in assembly_groups(study):
        if len(members) == 1:
            continue
        per_sample = [clean_reads_for(layout, study, s, ran_read_qc) for s in members]
        pair = layout.group_pair(group)
        for index in range(1 if any(len(r) == 1 for r in per_sample) else 2):
            sources = [reads[index] for reads in per_sample if index < len(reads)]
            _concatenate(pair[index], sources, dry_run)


#: Suffix of the record kept beside each concatenated read file, naming what went into it.
SOURCES_SUFFIX = ".sources.json"


def sources_record_path(dest: str) -> str:
    """Where the record of *dest*'s sources is kept: a hidden file beside it."""
    return os.path.join(os.path.dirname(dest), "." + os.path.basename(dest) + SOURCES_SUFFIX)


def describe_sources(sources: Sequence[str]) -> List[Dict[str, Any]]:
    """Each source in order, with the size and modification time of the file it resolves to."""
    described: List[Dict[str, Any]] = []
    for source in sources:
        entry: Dict[str, Any] = {"path": os.path.abspath(source)}
        try:
            info = os.stat(source)
        except OSError:
            entry["missing"] = True
        else:
            entry["size"] = info.st_size
            entry["mtime_ns"] = info.st_mtime_ns
        described.append(entry)
    return described


def _concatenate(dest: str, sources: List[str], dry_run: bool) -> None:
    """Concatenate *sources* into *dest*, unless *dest* already holds exactly those sources.

    Written to a temporary name and renamed into place, so a run stopped part-way leaves no
    truncated *dest* for a ``--resume`` to take as finished. The sources (paths, sizes and
    modification times, in order) are recorded beside *dest* after the rename; a resume rebuilds
    *dest* whenever they differ, which is what happens when a regroup or an edited sheet changes
    the samples behind a ``GROUP_<label>`` or ``ALL_READS`` file.
    """
    if dry_run:
        comm("(dry run) would concatenate %d file(s) into %s" % (len(sources), dest))
        return
    if _is_current(dest, sources):
        comm("%s is already up to date" % dest)
        return
    comm("concatenating %d file(s) into %s" % (len(sources), dest))
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    record = sources_record_path(dest)
    if os.path.lexists(record):
        os.remove(record)
    temporary = "%s.tmp.%d" % (dest, os.getpid())
    try:
        with open(temporary, "wb") as out:
            for src in sources:
                with open(src, "rb") as fh:
                    # copyfileobj streams, so the reads are not held in memory
                    _shutil.copyfileobj(fh, out, length=1024 * 1024)
        # Replaces a symlink at *dest* instead of writing through it into the file it points to.
        os.replace(temporary, dest)
    finally:
        if os.path.lexists(temporary):
            os.remove(temporary)
    write_text_atomic(record, json.dumps(describe_sources(sources), indent=1) + "\n")


def _is_current(dest: str, sources: List[str]) -> bool:
    """Return True if *dest* exists, is non-empty, and was built from exactly *sources*.

    The sources are compared with the record :func:`_concatenate` wrote beside *dest*. A file with
    no record (from a version that kept none, or left by a run stopped before the rename) is
    rebuilt once. Comparing modification times alone took a half-written file as current, and
    took a file built from other samples as current whenever the new set of sources was older.
    """
    if not os.path.isfile(dest) or not os.path.getsize(dest):
        return False
    try:
        with open(sources_record_path(dest)) as fh:
            recorded = json.load(fh)
    except (OSError, ValueError):
        return False
    return bool(recorded == describe_sources(sources)) and all(os.path.isfile(s) for s in sources)


class Cancellation:
    """Stop a stage: no queued step starts, and the children already running are terminated.

    A KeyboardInterrupt (and, through :mod:`metawrap2.interrupt`, a scheduler's SIGTERM) is
    delivered to the main thread only, while the steps run on a thread pool whose queue is
    drained when the pool is left. The main thread calls :meth:`cancel`, which blocks the steps
    that have not started and SIGTERMs the children of those that have. Each child is a
    ``metawrap2 <module>`` process with its own signal handlers, so it unwinds, kills its tool
    tree and records its own outcome.

    Ctrl-C used to run the whole rest of the stage to completion (hours, for a `read_qc` stage of
    ten samples at ``-j 2``) and record the steps it stopped as ``failed``.
    """

    def __init__(self) -> None:
        self._event = threading.Event()
        self._children: List[subprocess.Popen] = []
        self._lock = threading.Lock()

    @property
    def cancelled(self) -> bool:
        return self._event.is_set()

    def register(self, child: subprocess.Popen) -> None:
        """Track *child*, or terminate it now if the stage was cancelled while it was starting."""
        with self._lock:
            if not self._event.is_set():
                self._children.append(child)
                return
        _terminate_child(child)

    def forget(self, child: subprocess.Popen) -> None:
        with self._lock:
            if child in self._children:
                self._children.remove(child)

    def cancel(self) -> None:
        with self._lock:
            self._event.set()
            children = list(self._children)
            self._children.clear()
        for child in children:
            _terminate_child(child)


def _terminate_child(child: subprocess.Popen) -> None:
    """SIGTERM one step's process.

    Only the step process, not its process group: the children share the driver's group, so
    killing the group would kill the driver with them. The step's own handlers then stop its
    tools, which `metawrap2.command` starts in sessions of their own.
    """
    try:
        child.terminate()
    except OSError:
        pass  # already gone


#: How long the driver waits for a step it stopped to unwind (stop its tools, record its outcome
#: and release its lock) before it exits itself.
STOP_WAIT_SECONDS = 60


def _stop_child(child: subprocess.Popen) -> None:
    """SIGTERM a step's process that is still running, and wait for it to exit."""
    if child.poll() is not None:
        return
    _terminate_child(child)
    try:
        child.wait(timeout=STOP_WAIT_SECONDS)
    except subprocess.TimeoutExpired:
        warning(
            "step process %d did not exit within %d seconds of being stopped"
            % (child.pid, STOP_WAIT_SECONDS)
        )


def run_step(
    step: Step,
    layout: Layout,
    threads: int,
    config: Optional[str],
    global_flags: Sequence[str],
    dry_run: bool,
    state: Optional[StepState] = None,
    memory_gb: Optional[int] = None,
    cards: Optional[CardAllocator] = None,
    cancellation: Optional[Cancellation] = None,
) -> Tuple[Step, str, str]:
    """Run one step as its own ``metawrap2 <module>`` process.

    With *cards*, a GPU step that leaves the card to the driver gets one for its run (see
    :func:`pin_to_card`).

    Returns ``(step, status, log path)`` where status is one of the manifest's
    ``completed`` / ``failed`` / ``interrupted``. An interrupted step's outputs are in an unknown
    state, so ``--resume`` always re-runs it; a failed step's log may show the reason.

    With *cancellation*, a step whose stage was already stopped does not start and is reported
    interrupted, as the Slurm executor does.
    """
    if cancellation is not None and cancellation.cancelled:
        return step, INTERRUPTED, step_log_path(layout, step)
    if not dry_run:
        os.makedirs(layout.log_dir, exist_ok=True)
    argv = step.command(threads, config, global_flags, memory_gb=memory_gb)
    step_env = dict(os.environ)
    card = cards.acquire() if cards is not None and assignable(step) else None
    try:
        if card is not None:
            pin_to_card(argv, step_env, step_device(step), card)
        return _run_step_process(
            step, layout, argv, step_env, threads, dry_run, state, memory_gb, card, cancellation
        )
    finally:
        # A dry run keeps its card, so the printed plan shows the round-robin a real run gets.
        if cards is not None and not dry_run:
            cards.release(card)


def _run_step_process(
    step: Step,
    layout: Layout,
    argv: List[str],
    step_env: Dict[str, str],
    threads: int,
    dry_run: bool,
    state: Optional[StepState],
    memory_gb: Optional[int],
    card: Optional[str],
    cancellation: Optional[Cancellation] = None,
) -> Tuple[Step, str, str]:
    """:func:`run_step` once the command and environment are final."""
    log_path = step_log_path(layout, step)
    if dry_run:
        visible = step_env.get("CUDA_VISIBLE_DEVICES")
        pinned = (
            "CUDA_VISIBLE_DEVICES=%s " % visible
            if visible != os.environ.get("CUDA_VISIBLE_DEVICES")
            else ""
        )
        print("[plan] %s%s" % (pinned, " ".join(shlex.quote(a) for a in argv)))
        return step, COMPLETED, log_path

    grant: Dict[str, Any] = {"threads": threads}
    if memory_gb is not None:
        grant["memory_gb"] = memory_gb
    if card is not None:
        grant["gpu"] = card_name(card)
    started = (
        state.start(step, argv, grant=grant, key=step.resume_key)
        if state is not None
        else time.time()
    )
    status = FAILED
    usage: Dict[str, Any] = {}
    # The step's child, so the stage's cancellation stops tracking it once it has exited.
    children: List[subprocess.Popen] = []

    def started_child(child: subprocess.Popen) -> None:
        children.append(child)
        if cancellation is not None:
            cancellation.register(child)

    try:
        with open(log_path, "w") as log:
            log.write("$ %s\n\n" % " ".join(shlex.quote(a) for a in argv))
            log.flush()
            # Measure peak memory and CPU time (see metawrap2.usage), which `calibrate` uses.
            # The driver writes the cost line, so the child is told it runs under `run` and does
            # not print its own. The variable is set only in the child's environment.
            step_env[_common.DRIVEN_BY_RUN_ENV] = "1"
            # Pass threads and step so the utilisation warning names the step, which matters when
            # several samples run at once.
            rc, usage = _usage.run_measured(
                argv,
                stdout=log,
                stderr=subprocess.STDOUT,
                env=step_env,
                threads=threads,
                step=step.name,
                on_child=started_child,
            )
            log.write("\n[metawrap2] %s\n" % _usage.summarise(usage))
        # A child the driver terminated exits non-zero; the stage was stopped, so it is recorded
        # as interrupted and --resume redoes it, rather than as a failure the user has to read a
        # log for.
        if cancellation is not None and cancellation.cancelled:
            status = INTERRUPTED
        else:
            status = COMPLETED if rc == 0 else FAILED
    except KeyboardInterrupt:
        # Ctrl-C leaves outputs half-written; record it so --resume redoes the step.
        status = INTERRUPTED
        # Only a step run on the main thread gets here (`compute_groups` runs group_samples that
        # way); a stage's steps run on worker threads and are stopped by their Cancellation. A
        # SIGTERM sent to the driver alone used to leave this child running after the driver had
        # released the study lock.
        for child in children:
            _stop_child(child)
        raise
    finally:
        if cancellation is not None:
            for child in children:
                cancellation.forget(child)
        if state is not None:
            state.finish(step, started, status, log=log_path, usage=usage)
    return step, status, log_path


# --- the Slurm executor -----------------------------------------------------------------------

#: CPUs and memory of a Slurm job when neither the command line nor ``[slurm]`` sets them.
DEFAULT_SLURM_THREADS = 8
DEFAULT_SLURM_MEMORY_GB = 32


@dataclass
class SlurmRun:
    """The study-wide settings for submitting steps as Slurm jobs."""

    settings: Settings
    #: Command-line values (``-t``, ``-m``, ``--slurm-*``), which win over ``[slurm]``.
    overrides: Dict[str, Any]
    #: Short tag of the output directory, in every job name, so --resume can find a job by name.
    tag: str
    #: The working directory jobs start in, so relative paths mean what they meant here.
    cwd: str
    #: Set on Ctrl-C. Each waiting step then cancels its job.
    stop: threading.Event = field(default_factory=threading.Event)

    def resources(self, step: Step) -> Tuple[int, int, _slurm.SlurmJob]:
        """The CPUs, memory in GB and scheduling options of *step*'s job.

        A step that trains a learned binner on ``--device cuda`` asks for one GPU unless the
        config already requests GPUs for it.
        """
        opts = slurm_options(self.settings, step.module, self.overrides)
        threads = int(opts.get("threads") or self.settings.threads or DEFAULT_SLURM_THREADS)
        memory_gb = int(opts.get("memory_gb") or DEFAULT_SLURM_MEMORY_GB)
        gres = opts.get("gres")
        gpus = None if opts.get("gpus") is None else str(opts["gpus"])
        device = step_device(step)
        if not gres and not gpus and device is not None and device.startswith("cuda"):
            gres = "gpu:1"
        job = _slurm.SlurmJob(
            partition=opts.get("partition"),
            account=opts.get("account"),
            qos=opts.get("qos"),
            constraint=opts.get("constraint"),
            time=opts.get("time"),
            gres=gres,
            gpus=gpus,
            extra_args=tuple(opts.get("extra_args") or ()),
            poll_seconds=int(self.settings.slurm.get("poll_seconds") or _slurm.POLL_SECONDS),
        )
        return threads, memory_gb, job

    def job_name(self, step: Step) -> str:
        """E.g. ``mw2-3f9a1c-read_qc_A``: one word, so squeue --name finds it."""
        return "mw2-%s-%s" % (self.tag, re.sub(r"[^A-Za-z0-9_.-]", "_", step.name))


def study_tag(layout: Layout) -> str:
    """Six hex digits that identify the study directory."""
    return hashlib.sha1(os.path.abspath(layout.root).encode("utf-8")).hexdigest()[:6]


def slurm_script_path(layout: Layout, step: Step) -> str:
    return os.path.join(layout.state_dir, "slurm", "%s.sh" % step.name.replace(":", "_"))


def describe_slurm_job(threads: int, memory_gb: int, job: _slurm.SlurmJob) -> str:
    """E.g. ``16 CPUs, 64 GB, partition bigmem, gres gpu:1``."""
    parts = ["%d CPUs" % threads, "%d GB" % memory_gb]
    parts.append("partition %s" % job.partition if job.partition else "default partition")
    for label, value in (("gres", job.gres), ("gpus", job.gpus), ("time", job.time)):
        if value:
            parts.append("%s %s" % (label, value))
    return ", ".join(parts)


def slurm_job_on_record(state: StepState, step: Step) -> Optional[Dict[str, Any]]:
    """The manifest record of *step* if an earlier run left it running under Slurm."""
    record = state.manifest.step(step.name)
    if record is None or record.status != "running" or record.data.get("executor") != "slurm":
        return None
    return record.data


#: Flags the driver re-derives for every run, so two runs of the same step differ in them without
#: asking the step to do anything different. ``--max-threads``/``--max-memory-gb`` follow the job's
#: allocation (see :func:`allocation_flags`), which changes when ``[slurm] threads`` is edited.
_PER_RUN_FLAGS = ("--max-threads", "--max-memory-gb")


def _resume_form(command: Sequence[str]) -> List[str]:
    """*command* without the flags a resumed run adds, drops or re-derives.

    Compared when reconnecting to a job an earlier driver left running, to tell a resume of the
    same work from a step whose parameters changed under it.
    """
    form: List[str] = []
    skip_value = False
    for arg in command:
        if skip_value:
            skip_value = False
            continue
        if arg in ("--resume", "--force"):
            continue
        if arg in _PER_RUN_FLAGS:
            skip_value = True
            continue
        if any(arg.startswith(flag + "=") for flag in _PER_RUN_FLAGS):
            continue
        form.append(arg)
    return form


def _started_epoch(record: Dict[str, Any]) -> float:
    try:
        return time.mktime(time.strptime(str(record.get("started")), "%Y-%m-%dT%H:%M:%S"))
    except ValueError:
        return time.time()


def reconnect_slurm_job(
    step: Step, argv: Sequence[str], state: StepState
) -> Optional[Tuple[str, float]]:
    """On --resume, the Slurm job an earlier run left running for *step*, and its start time.

    None when the step must be submitted: there is no such job, or it ran a different command
    and has finished. Raises :class:`metawrap2.slurm.SlurmError` when a job with a different
    command is still running, since two jobs would write the same outputs.
    """
    record = slurm_job_on_record(state, step) if state.resume else None
    if record is None:
        return None
    job_id = record.get("scheduler_job_id")
    if not job_id:
        # The driver stopped between sbatch and recording the ID; look the job up by name.
        name = (record.get("grant") or {}).get("job_name")
        job_id = _slurm.find_job(name, since=record.get("started")) if name else None
        if job_id is None:
            comm("no Slurm job of %s was found; submitting it again" % step.name)
            return None
        state.manifest.record_scheduler_job(step.name, "slurm", job_id)
    if _resume_form(record.get("command") or []) != _resume_form(argv):
        if not _slurm.job_finished(job_id):
            raise _slurm.SlurmError(
                "Slurm job %s is still running %s with a different command. Wait for it to "
                "finish or cancel it (scancel %s), then resume." % (job_id, step.name, job_id)
            )
        return None
    comm("reconnecting %s to Slurm job %s" % (step.name, job_id))
    return job_id, _started_epoch(record)


def allocation_flags(global_flags: Sequence[str], threads: int, memory_gb: int) -> List[str]:
    """*global_flags* with the budget pinned to a Slurm job's own allocation.

    The job is given ``--cpus-per-task`` CPUs and ``-t`` threads, but inside the job
    ``metawrap2.limits`` re-derives the budget from the compute node, and ``machine_cores()``
    reads the CPUs Slurm's affinity plugin left visible. With the default 0.5 thread fraction a
    job allocated 16 CPUs capped its own step to 8 and advised the user to raise
    ``max_thread_fraction``. Absolute ceilings take precedence over the fractions, so the
    allocation is passed as one.

    A ``--max-threads`` or ``--max-memory-gb`` the user typed is left alone: they asked for it.
    """
    flags = list(global_flags)
    for flag, value in (("--max-threads", threads), ("--max-memory-gb", memory_gb)):
        if flag not in flags and not any(f.startswith(flag + "=") for f in flags):
            flags += [flag, str(value)]
    return flags


def run_slurm_step(
    step: Step,
    layout: Layout,
    config: Optional[str],
    global_flags: Sequence[str],
    dry_run: bool,
    state: Optional[StepState],
    slurm: SlurmRun,
) -> Tuple[Step, str, str]:
    """Run one step as a Slurm job and wait for it. Returns ``(step, status, log path)``.

    The job ID is recorded in the manifest before the wait, so a driver that stops (a lost
    login session) leaves the step running with its job; ``--resume`` then waits for that job
    instead of submitting another. On Ctrl-C (:attr:`SlurmRun.stop`) the job is cancelled and
    the step recorded as interrupted. Raises :class:`metawrap2.slurm.SlurmError` when the job's
    outcome cannot be determined; the step then stays running in the manifest.
    """
    threads, memory_gb, job = slurm.resources(step)
    argv = step.command(
        threads, config, allocation_flags(global_flags, threads, memory_gb), memory_gb=memory_gb
    )
    log_path = os.path.abspath(step_log_path(layout, step))
    script = os.path.abspath(slurm_script_path(layout, step))
    name = slurm.job_name(step)
    sbatch = _slurm.sbatch_command(
        script, name=name, threads=threads, memory_gb=memory_gb, log=log_path, job=job
    )
    if dry_run:
        print("[plan] %s" % " ".join(shlex.quote(a) for a in sbatch))
        print("[plan]   job runs: %s" % " ".join(shlex.quote(a) for a in argv))
        return step, COMPLETED, log_path
    if slurm.stop.is_set():
        return step, INTERRUPTED, log_path
    os.makedirs(layout.log_dir, exist_ok=True)

    grant: Dict[str, Any] = {
        "threads": threads,
        "memory_gb": memory_gb,
        "executor": "slurm",
        "job_name": name,
    }
    for key in ("partition", "gres", "gpus"):
        if getattr(job, key):
            grant[key] = getattr(job, key)

    def on_state(job_state: str) -> None:
        comm("%s (Slurm job %s): %s" % (step.name, job_id, job_state))

    found = reconnect_slurm_job(step, argv, state) if state is not None else None
    job_id, started = found if found else (None, time.time())
    fresh = found is None
    while True:
        if job_id is None:
            started = (
                state.start(step, argv, grant=grant, key=step.resume_key)
                if state is not None
                else time.time()
            )
            with open(log_path, "w") as log:
                log.write("$ %s\n" % " ".join(shlex.quote(a) for a in argv))
                log.write("# submitted with: %s\n\n" % " ".join(shlex.quote(a) for a in sbatch))
            _slurm.write_script(script, _slurm.batch_script(argv, step.name, slurm.cwd, threads))
            try:
                job_id = _slurm.submit_job(sbatch)
            except _slurm.SubmissionRejected as exc:
                with open(log_path, "a") as log:
                    log.write("[metawrap2] %s\n" % exc)
                warning("%s was not submitted: %s" % (step.name, exc))
                if state is not None:
                    state.finish(step, started, FAILED, log=log_path)
                return step, FAILED, log_path
            # Any other SlurmError leaves the step running with its job name, so a resume can
            # find the job if sbatch did submit it.
            if state is not None:
                state.manifest.record_scheduler_job(step.name, "slurm", job_id)
            comm("submitted %s as Slurm job %s (%s)" % (step.name, job_id, name))
            fresh = True
        try:
            result = _slurm.wait_for_job(
                job_id, job.poll_seconds, stop=slurm.stop, on_state=on_state
            )
        except _slurm.JobInterrupted:
            try:
                _slurm.cancel_job(job_id)
                comm("cancelled Slurm job %s (%s)" % (job_id, step.name))
            except _slurm.SlurmError as exc:
                # The job may still be pending or running, so the step keeps its "running"
                # record and job ID. Recording it as interrupted lost the ID, and --resume then
                # submitted a second job for the same outputs instead of reconnecting.
                warning(
                    "could not cancel Slurm job %s: %s. It may still run. %s stays recorded as "
                    "running with this job, so --resume waits for it instead of submitting "
                    "another; cancel it with scancel %s if you do not want it."
                    % (job_id, exc, step.name, job_id)
                )
                return step, INTERRUPTED, log_path
            if state is not None:
                state.finish(step, started, INTERRUPTED, log=log_path)
            return step, INTERRUPTED, log_path
        if result.ok or fresh:
            break
        # The job an earlier run left behind failed; run the step again, as a resume does.
        comm("%s; submitting %s again" % (result.describe(), step.name))
        job_id = None
    status = COMPLETED if result.ok else FAILED
    with open(log_path, "a") as log:
        summary = (", " + _usage.summarise(result.usage)) if result.usage else ""
        log.write("\n[metawrap2] %s%s\n" % (result.describe(), summary))
    if not result.ok:
        warning("%s: %s" % (step.name, result.describe()))
    if state is not None:
        state.finish(step, started, status, log=log_path, usage=result.usage)
    return step, status, log_path


def cores_busy(usage: Dict[str, Any]) -> Optional[float]:
    """Return the mean busy cores for a step: CPU seconds over wall seconds.

    The same figure ``metawrap2.usage.summarise`` prints. None when CPU time was not measured.
    """
    if "user_seconds" not in usage:
        return None
    wall = float(usage.get("wall_seconds") or 0)
    if wall <= 0:
        return None
    return (float(usage.get("user_seconds", 0)) + float(usage.get("system_seconds", 0))) / wall


def parallelism_advice(
    module: str, busy: float, threads: int, samples: int, workers: int
) -> Optional[str]:
    """Return a ``-j`` suggestion for a per-sample step that left most of its threads idle, or None.

    For example, read_qc using 1.7 cores of a large grant at ``-j 1`` over three samples takes
    three times the wall time it needs. This is only advice: a larger -j also multiplies peak
    memory, which has not been measured for concurrent runs.
    """
    if busy > threads * IDLE_GRANT_FRACTION:
        return None
    # Do not suggest more concurrent steps than the grant can supply at the measured usage.
    fits = max(1, int(threads // max(1.0, busy)))
    suggest = min(samples, fits)
    if suggest <= workers:
        return None
    return (
        "%s used %.1f of its %d granted cores; with %d sample(s) to run, -j %d would spend the "
        "same CPU in less wall time." % (module, busy, threads, samples, suggest)
    )


def execute(
    steps: List[Step],
    layout: Layout,
    study: Study,
    threads: int,
    jobs: int,
    config: Optional[str],
    global_flags: Sequence[str],
    state: StepState,
    dry_run: bool,
    memory_gb: Optional[int] = None,
    gpus: int = 0,
    slurm: Optional[SlurmRun] = None,
) -> int:
    """Run the planned steps in order, grouping the parallelisable ones. Returns an exit code.

    *gpus* is the budget's GPU count. Concurrent GPU steps that do not name a card get one each,
    round-robin over the first *gpus* cards.

    With *slurm*, each step is a Slurm job with its own CPUs, memory and GPUs, and *jobs* is how
    many jobs of a stage are in the queue at once; *threads*, *memory_gb* and *gpus* are unused.
    """
    index = 0
    completed = 0
    advised = False  # whether the -j suggestion has already been made for this run
    while index < len(steps):
        step = steps[index]
        # Gather a run of consecutive steps that share a parallel group.
        group = [step]
        if step.parallel_group:
            while (
                index + len(group) < len(steps)
                and steps[index + len(group)].parallel_group == step.parallel_group
            ):
                group.append(steps[index + len(group)])
        index += len(group)

        pending = []
        for s in group:
            reason = state.skip_reason(s)
            if reason:
                comm("skipping %s - %s" % (s.name, reason))
                completed += 1
            else:
                on_slurm = slurm_job_on_record(state, s) if state.resume else None
                if on_slurm is not None and slurm is not None:
                    comm("checking %s - it was left running under Slurm" % s.name)
                elif on_slurm is not None:
                    warning(
                        "%s was submitted to Slurm by an earlier run (job %s). Check that the job "
                        "has ended (squeue) before this run writes the same outputs."
                        % (s.name, on_slurm.get("scheduler_job_id") or "ID not recorded")
                    )
                elif state.resume and state.manifest.step(s.name) is not None:
                    # Say why --resume is re-running this step.
                    comm("re-running %s - %s" % (s.name, state.rerun_reason(s)))
                pending.append(s)

        if not pending:
            _after_group(group[0], layout, study, dry_run)
            continue

        _before_group(group[0], layout, study, dry_run)

        workers = max(1, min(jobs, len(pending)))
        if slurm is not None:
            return_code = _execute_slurm_group(
                pending, layout, config, global_flags, state, dry_run, workers, slurm
            )
            if return_code:
                return return_code
            completed += len(pending)
            _after_group(group[0], layout, study, dry_run)
            continue
        # Divide the memory budget like the threads, so N concurrent steps (e.g. SPAdes) do not
        # each request the whole budget. Both through limits.share, which is also what
        # Budget.per_worker uses, so the driver and the budget cannot divide differently.
        per_step_threads = _limits.share(threads, workers)
        per_step_memory = _limits.share(memory_gb, workers) if memory_gb else None
        # Without this, every concurrent learned binner on bare `--device cuda` trains on card 0.
        cards = gpu_share(pending, workers, gpus)
        allocator = CardAllocator(cards) if cards else None
        if len(pending) > 1:
            announcement(
                group_banner(
                    len(pending), group[0].module, workers, per_step_threads, per_step_memory, cards
                )
            )
        else:
            announcement("RUNNING %s" % pending[0].name.upper())
        # Print the live log path before the step starts, since the console is quiet during long
        # steps.
        if len(pending) == 1:
            comm("live log: %s" % step_log_path(layout, pending[0]))
        else:
            comm("live logs: %s" % os.path.join(layout.log_dir, "<step>.log"))

        failures = []
        interrupted = False
        cancellation = Cancellation()
        futures: List[concurrent.futures.Future] = []
        # A count of finished steps gives an ETA only when they run in more than one wave; with
        # every step running at once they all finish near the end. The steps' own progress is in
        # their logs.
        stage = _progress.start(
            "run: %s steps" % group[0].module,
            total=len(pending) if len(pending) > workers and not dry_run else 1,
            unit=" step",
        )
        try:
            with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
                try:
                    futures = [
                        pool.submit(
                            run_step,
                            s,
                            layout,
                            per_step_threads,
                            config,
                            step_flags(global_flags, state.redo_from_scratch(s)),
                            dry_run,
                            state,
                            per_step_memory,
                            allocator,
                            cancellation,
                        )
                        for s in pending
                    ]
                    for future in concurrent.futures.as_completed(futures):
                        s, status, log_path = future.result()
                        stage.update()
                        if status == COMPLETED:
                            completed += 1
                            record = state.manifest.step(s.name)
                            cost = (record.data.get("usage") or {}) if record else {}
                            comm(
                                "finished %s (%s)" % (s.name, _usage.summarise(cost))
                                if cost
                                else "finished %s" % s.name
                            )
                            # Advise once per run; later steps of a stage would repeat it.
                            busy = cores_busy(cost) if not advised and len(pending) > 1 else None
                            if busy is not None:
                                advice = parallelism_advice(
                                    s.module, busy, per_step_threads, len(pending), workers
                                )
                                if advice:
                                    comm(advice)
                                    advised = True
                        elif status == INTERRUPTED:
                            interrupted = True
                        else:
                            failures.append((s, log_path))
                except KeyboardInterrupt:
                    # Stop the steps that have not started and terminate the children of those
                    # that have, before leaving the pool drains the rest of the queue.
                    cancellation.cancel()
                    for future in futures:
                        future.cancel()
                    raise
        except KeyboardInterrupt:
            interrupted = True
        finally:
            stage.close(complete=not interrupted and not failures)
        if interrupted:
            warning(
                "Interrupted. The running steps were stopped and are recorded as interrupted, "
                "and the queued steps of this stage did not start. Re-run the same command with "
                "--resume to continue: those steps are redone and finished steps are skipped."
            )
            return _interrupt.exit_code()

        if failures:
            for s, log_path in failures:
                warning("%s failed. Its log is %s" % (s.name, log_path))
            error(
                "%d of %d step(s) failed; stopping.\n"
                "Fix the cause and re-run the same command with --resume to continue from "
                "this point." % (len(failures), len(pending))
            )
            # error() raises SystemExit; returned so a stage with failed steps can never be read
            # as a success if that changes.
            return 1

        _after_group(group[0], layout, study, dry_run)

    announcement("STUDY COMPLETE - %d step(s) finished" % completed)
    if not dry_run:
        audit_outputs(state, layout)
    comm("results are under %s" % layout.root)
    return 0


def _execute_slurm_group(
    pending: List[Step],
    layout: Layout,
    config: Optional[str],
    global_flags: Sequence[str],
    state: StepState,
    dry_run: bool,
    workers: int,
    slurm: SlurmRun,
) -> int:
    """Run one stage's steps as Slurm jobs, *workers* at a time. Returns 0 or an exit code.

    Every job of the stage is waited for before this returns, also when one fails, so no job is
    left unwatched. A failed step stops the study, as with the local executor.
    """
    threads, memory_gb, job = slurm.resources(pending[0])
    module = pending[0].module
    if len(pending) > 1:
        announcement("SUBMITTING %d x %s TO SLURM (%d at a time)" % (len(pending), module, workers))
    else:
        announcement("SUBMITTING %s TO SLURM" % pending[0].name.upper())
    comm("each job: %s" % describe_slurm_job(threads, memory_gb, job))
    if len(pending) == 1:
        comm("live log: %s" % step_log_path(layout, pending[0]))
    else:
        comm("live logs: %s" % os.path.join(layout.log_dir, "<step>.log"))

    failures: List[Tuple[Step, str]] = []
    interrupted = False
    unresolved: List[Tuple[Step, BaseException]] = []
    try:
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            try:
                futures = {
                    pool.submit(
                        run_slurm_step,
                        s,
                        layout,
                        config,
                        step_flags(global_flags, state.redo_from_scratch(s)),
                        dry_run,
                        state,
                        slurm,
                    ): s
                    for s in pending
                }
                for future in concurrent.futures.as_completed(futures):
                    try:
                        s, status, log_path = future.result()
                    except (_slurm.SlurmError, OSError) as exc:
                        unresolved.append((futures[future], exc))
                        continue
                    if status == COMPLETED:
                        record = state.manifest.step(s.name)
                        cost = (record.data.get("usage") or {}) if record else {}
                        comm(
                            "finished %s (%s)" % (s.name, _usage.summarise(cost))
                            if cost
                            else "finished %s" % s.name
                        )
                    elif status == INTERRUPTED:
                        interrupted = True
                    else:
                        failures.append((s, log_path))
            except KeyboardInterrupt:
                # The waiting steps see this, cancel their jobs and record themselves as
                # interrupted; leaving the pool waits for them to do so.
                slurm.stop.set()
                raise
    except KeyboardInterrupt:
        interrupted = True
    if interrupted:
        warning(
            "Interrupted. The running Slurm jobs were cancelled and their steps are recorded as "
            "interrupted. Re-run the same command with --resume to continue: those steps are "
            "redone and finished steps are skipped."
        )
        return _interrupt.exit_code()
    if unresolved:
        for s, problem in unresolved:
            warning("%s: %s" % (s.name, problem))
        warning(
            "Slurm execution stopped: the outcome of %d job(s) is unknown. Their steps stay "
            "recorded as running; once Slurm answers again, re-run the same command with "
            "--resume to reconnect to the jobs." % len(unresolved)
        )
        return 1
    if failures:
        for s, log_path in failures:
            warning("%s failed. Its log is %s" % (s.name, log_path))
        error(
            "%d of %d step(s) failed; stopping.\n"
            "Fix the cause and re-run the same command with --resume to continue from "
            "this point." % (len(failures), len(pending))
        )
        # error() raises SystemExit; returned so a stage with failed jobs can never be read as a
        # success if that changes.
        return 1
    return 0


def audit_outputs(state: StepState, layout: Layout) -> None:
    """Check at the end of a run that the manifest matches what is on disk.

    ``--resume`` relies on the manifest, so mismatches are reported now. They are warnings, not
    errors, since every step reported success.
    """
    problems = state.manifest.audit(layout.root, ignore=Layout.DRIVER_OWNED)
    for path in problems["missing"]:
        warning("a step reported success but its output is missing: %s" % path)
    for path in problems["empty"]:
        warning("a step reported success but its output is empty: %s" % path)
    for name in problems["no_outputs"]:
        warning(
            "%s declared no outputs, so --resume cannot verify it and will always re-run it" % name
        )
    for path in problems["undeclared"]:
        comm("note: %s was written but no step declared it as an output" % path)
    if not any(problems.values()):
        comm("output audit: every recorded output is present and non-empty")


def _before_group(step: Step, layout: Layout, study: Study, dry_run: bool) -> None:
    """Prepare inputs a step needs before it runs.

    A co-assembly reads ``ALL_READS_1.fastq``. It is built here so that a study without read_qc
    also gets it (from the raw reads); after read_qc the files are already current and this is a
    no-op.
    """
    if step.module == "assembly" and study.coassemble:
        announcement("CONCATENATING READS FOR THE CO-ASSEMBLY")
        concatenate_for_coassembly(layout, study, dry_run)
    if step.module == "assembly" and not study.coassemble and study.groups:
        announcement("CONCATENATING EACH GROUP'S READS")
        concatenate_for_groups(layout, study, dry_run)


def refined_bin_folders(layout: Layout, study: Study) -> List[Tuple[str, str]]:
    """``(what bin_refinement delivered, what the next steps read)`` for each refined set.

    One pair for a co-assembly, one per co-assembly group for a cohort, which is the same keying
    the refinement steps themselves use.
    """
    comp, cont = _quality_thresholds(study)
    if study.coassemble:
        return [(layout.refined_bins(comp, cont), layout.passing_bins(comp, cont))]
    return [
        (
            layout.sample_refined_bins(label, comp, cont),
            layout.sample_passing_bins(label, comp, cont),
        )
        for label, _members in assembly_groups(study)
    ]


def gate_refined_bins(layout: Layout, study: Study, dry_run: bool) -> None:
    """Select the bins meeting -c/-x out of each refined set, for the steps that follow it.

    bin_refinement delivers every bin its consolidator chose. The default consolidator applies no
    completeness gate, by design, so its folder holds bins below -c, and handing that folder
    straight to `reassemble_bins`, `quant_bins` and `dereplicate` would silently change what a
    pipeline run reassembles, quantifies and dereplicates. The gate lives here rather than in the
    module so that the module's own folder still holds the full set, under its own name, for
    anyone who wants it.

    Run after the whole refinement stage, including on a `--resume` that skipped it, so the gated
    folder is rebuilt from whatever the refined set now holds.
    """
    comp, cont = _quality_thresholds(study)
    for src, dest in refined_bin_folders(layout, study):
        if dry_run:
            comm(
                "(dry run) would pass on the bins in %s with at least %g%% completeness and at "
                "most %g%% contamination, as %s" % (src, comp, cont, dest)
            )
            continue
        if not os.path.isdir(src):
            continue
        stats = src + STATS_SUFFIX
        if not os.path.isfile(stats):
            # Nothing scored the bins (--skip-checkm), so there is nothing to gate on. The whole
            # set is passed on, which is what the pipeline did before this gate existed; the
            # downstream steps read the same path either way.
            warning(
                "%s has no %s, so the bins cannot be selected on quality; the next steps read the "
                "refined set as it is." % (src, STATS_SUFFIX)
            )
            if os.path.isdir(dest):
                _shutil.rmtree(dest)
            _shutil.copytree(src, dest)
            continue
        total = len([f for f in os.listdir(src) if f.endswith(BIN_EXTENSION)])
        # `copy_passing` tests `refinement.passes`, which is inclusive on both bounds like
        # bin_refinement's own cut, and is given -c/-x unrounded, as bin_refinement reads them.
        kept = _refinement.copy_passing(src, stats, dest, comp, cont)
        comm(
            "%d of %d bin(s) in %s have at least %g%% completeness and at most %g%% "
            "contamination; the next steps read %s"
            % (kept, total, os.path.basename(src), comp, cont, dest)
        )


def _after_group(step: Step, layout: Layout, study: Study, dry_run: bool) -> None:
    """Do the file handling between steps that the tutorial does with ``mv`` and ``cat``."""
    if step.module == "read_qc":
        announcement("COLLECTING THE QC'ED READS")
        collect_clean_reads(layout, study, dry_run)
    if step.module == "bin_refinement":
        announcement("SELECTING THE REFINED BINS THAT MEET -c/-x FOR THE NEXT STEPS")
        gate_refined_bins(layout, study, dry_run)
    if step.module == "read_qc" and study.coassemble:
        concatenate_for_coassembly(layout, study, dry_run)
    if step.module == "read_qc" and not study.coassemble and study.groups:
        concatenate_for_groups(layout, study, dry_run)


def grouping_reads(layout: Layout, study: Study) -> Tuple[List[str], bool]:
    """The reads `group_samples` sketches, and whether they are the QC'd ones.

    The measured results sketched QC'd reads, and this step has to run before the plan is built -
    so before read_qc, on the first pass. The QC'd reads are used when they are already there (a
    --resume, or a study whose read_qc ran in an earlier command) and the raw reads otherwise.
    """
    if study.reads_are_qcd:
        clean = [
            path
            for sample in study.samples
            for path in clean_reads_for(layout, study, sample, True)
        ]
        if clean and all(os.path.isfile(path) for path in clean):
            return clean, True
    return [path for sample in study.samples for path in sample.files], False


def _grouping_layout_flags(study: Study) -> Optional[List[str]]:
    """``--single-end``/``--interleaved`` for the cohort, or None if its samples disagree.

    `group_samples` sketches every sample in one call, so one layout has to cover the cohort.
    """
    layouts = {sample.layout for sample in study.samples}
    if len(layouts) > 1:
        return None
    # Sample.layout_flags is the one place a layout becomes a flag; every other step uses it too.
    return study.samples[0].layout_flags()


def compute_groups(
    study: Study,
    layout: Layout,
    threads: int,
    memory_gb: int,
    config: Optional[str],
    global_flags: Sequence[str],
    dry_run: bool,
    grouper: Optional[str] = None,
    state: Optional[StepState] = None,
    no_grouping: bool = False,
    jobs: int = 1,
) -> None:
    """Decide which samples share an assembly, before :func:`plan_steps` is called.

    `plan_steps` is static and touches no files, so a step whose *output* decides later steps'
    argv cannot be a planned step. Grouping is therefore run here, eagerly, as its own
    ``metawrap2 group_samples`` process - the same process a user runs by hand, with the same
    logging, provenance and checkpoints - and its ``groups.tsv`` is read back into *study*.

    Does nothing when the study co-assembles everything (there is one group by definition) or when
    the sheet already gave every sample a ``group``. An existing ``groups.tsv`` is adopted when
    `group_samples` is not in the steps, so the two-command form this module recommends
    (``--steps read_qc`` first, then the rest with ``--resume``) and ``--skip group_samples`` keep
    the groups of the run that chose them. Without that, `assembly_groups` fell back to one group
    per sample and every later step was pointed at ``ASSEMBLY/<sample>/`` paths that do not exist.

    With *state* the grouping is recorded in the study manifest like any other step, so
    `metawrap2 status` lists it, the study's provenance counts its cost, and an interrupt during
    it is recorded.

    *no_grouping* (``--no-grouping``) means one assembly per sample, so an earlier run's
    ``groups.tsv`` is not adopted. Dropping group_samples from the steps was the only thing the flag
    did, and that is the condition under which the table was adopted.

    *jobs* (``-j``) is how many assemblies may run at once. Each is then given its share of
    *memory_gb*, so the groups are sized for that share.
    """
    if study.coassemble:
        return
    if no_grouping:
        note_ignored_groups_table(layout)
        return
    if "group_samples" not in study.steps:
        if not study.groups and os.path.isfile(layout.groups_table):
            comm(
                "group_samples is not in this run's steps, and %s is there from an earlier run; "
                "using those groups" % layout.groups_table
            )
            adopt_groups(study, layout)
        return
    if study.groups:
        comm(
            "the sheet groups the samples itself: %d group(s) over %d sample(s); not running "
            "group_samples" % (len(set(study.groups.values())), len(study.groups))
        )
        return
    if grouper == "none":
        # `--grouper none` means "use the groups I gave you", and the sheet gave none.
        error(
            "--grouper none takes the groups from the sheet, and no `[[samples]]` entry has a "
            "`group = ` key. Add one per sample, choose another --grouper, or pass --no-grouping "
            "to assemble each sample on its own."
        )

    flags = _grouping_layout_flags(study)
    if flags is None:
        warning(
            "this cohort mixes paired, single-end and/or interleaved samples, and group_samples "
            "sketches them all in one call, so it cannot run. Assembling one sample at a time. "
            "Give each `[[samples]]` entry a `group = ` key to group them yourself."
        )
        return

    reads, qced = grouping_reads(layout, study)
    comm("sketching the %s reads of %d sample(s)" % ("QC'd" if qced else "raw", len(study.samples)))
    if not qced:
        # Not a warning: on a first run there is nothing else to sketch, because the groups decide
        # the assembly steps' argv and so must be known before the plan exists. Adapters and host
        # reads add noise to the distance; the measured arms sketched QC'd reads.
        comm(
            "read_qc has not run in this directory yet, so the raw reads are sketched. The "
            "measured arms sketched QC'd reads: to do the same, run `--steps read_qc` first and "
            "then the full command with --resume, which sketches CLEAN_READS."
        )
    assembly_memory_gb = _limits.share(memory_gb, max(1, jobs))
    argv = ["-o", layout.grouping_dir, "-m", str(assembly_memory_gb)]
    if grouper:
        argv += ["--grouper", grouper]
    argv += flags + study.extra("group_samples") + reads
    # -m is written into the step's argv, where `Step.command` leaves it alone and
    # `Step.resume_key` can see it, rather than being appended as this step's memory share. For
    # every other module -m is a resource grant and is kept out of the resume key, so a resume
    # with a different -j reuses what it can; here it is the k-mer ceiling that sizes the groups,
    # so a resume under a different ceiling that kept the old partition would plan assemblies for
    # the first ceiling. The ceiling is one assembly's memory: with -j N the assemblies run N at a
    # time on budget/N each, and a group sized for the whole budget left its assembler N times
    # short. Grouping itself runs alone, so its own grant below is still the whole budget.
    step = Step(
        name="group_samples",
        module="group_samples",
        argv=argv,
        inputs=list(reads),
        outputs=[layout.groups_table],
    )
    if state is not None:
        reason = state.skip_reason(step)
        if reason:
            comm("skipping group_samples - %s" % reason)
            adopt_groups(study, layout)
            return
    announcement("CHOOSING WHICH SAMPLES ARE CO-ASSEMBLED TOGETHER")
    _step, status, log_path = run_step(
        step,
        layout,
        threads,
        config,
        global_flags if state is None else step_flags(global_flags, state.redo_from_scratch(step)),
        dry_run,
        state=state,
        memory_gb=memory_gb,
    )
    if dry_run:
        comm(
            "(dry run) the groups are chosen when this runs for real, so the plan below shows "
            "one assembly per sample. The real plan has one assembly per group."
        )
        return
    if status != COMPLETED:
        error(
            "group_samples %s; its log is %s.\nFix the cause and re-run with --resume, or pass "
            "--no-grouping to assemble each sample on its own." % (status, log_path)
        )
    adopt_groups(study, layout)


def note_ignored_groups_table(layout: Layout) -> None:
    """Say that ``--no-grouping`` leaves an earlier run's groups.tsv unused."""
    if os.path.isfile(layout.groups_table):
        comm(
            "--no-grouping: assembling each sample on its own; the groups in %s from an earlier "
            "run are not used" % layout.groups_table
        )


def adopt_groups(study: Study, layout: Layout) -> None:
    """Read ``SAMPLE_GROUPS/groups.tsv`` into *study*, and say what it holds."""
    try:
        labels = _grouping.read_groups(layout.groups_table)
    except (OSError, ValueError) as exc:
        error("could not read the groups in %s: %s" % (layout.groups_table, exc))
    missing = [sample.name for sample in study.samples if sample.name not in labels]
    if missing:
        error(
            "%s has no group for %s. Every sample must be assembled exactly once; re-run "
            "group_samples, or pass --no-grouping." % (layout.groups_table, ", ".join(missing[:5]))
        )
    # The labels name ASSEMBLY/<group> and CLEAN_READS/GROUP_<group>_1.fastq, so they are checked
    # the same way the sheet's own labels are.
    try:
        for label in sorted(set(labels.values())):
            check_label("group", str(label), layout.groups_table)
    except ValueError as exc:
        error(str(exc))
    study.groups = {sample.name: labels[sample.name] for sample in study.samples}
    sizes: Dict[str, int] = {}
    for label in study.groups.values():
        sizes[label] = sizes.get(label, 0) + 1
    comm(
        "%d group(s) of %s sample(s); membership in %s"
        % (
            len(sizes),
            "/".join(str(sizes[label]) for label in sorted(sizes)),
            layout.groups_table,
        )
    )


def adopt_earlier_read_qc(state: StepState, layout: Layout, study: Study) -> None:
    """Point the later steps at CLEAN_READS when read_qc is left out but already ran.

    ``--steps binning quant_bins`` on a finished study used to hand those steps the sheet's raw
    reads, because whether the reads were QC'd was decided on ``read_qc in steps``. Now the QC'd
    reads are used when the manifest records read_qc as completed for every sample and its reads
    are in CLEAN_READS. When only some samples have them, nothing is mixed: every step reads the
    raw reads, and the run says so.
    """
    if "read_qc" in study.steps:
        return
    done: List[str] = []
    missing: List[str] = []
    for sample in study.samples:
        record = state.manifest.step("read_qc:%s" % sample.name)
        present = all(os.path.isfile(p) for p in clean_reads_for(layout, study, sample, True))
        (done if record is not None and record.status == COMPLETED and present else missing).append(
            sample.name
        )
    if not done:
        return
    if not missing:
        study.qc_from_earlier_run = True
        comm(
            "read_qc is not in this run's steps; an earlier run completed it for every sample, so "
            "the later steps read the QC'd reads in %s" % layout.clean_reads
        )
        return
    warning(
        "read_qc is not in this run's steps. An earlier run completed it for %d of the %d "
        "samples, but not for %s, so every step reads the raw reads named in the sheet. Add "
        "read_qc to the steps to use QC'd reads; with --resume it runs only for the samples "
        "that need it." % (len(done), len(study.samples), ", ".join(missing[:5]))
    )


def check_study_state(state: StepState, layout: Layout, study: Study) -> None:
    """What both executors check against the study's manifest before grouping and planning.

    The paired-reads check comes after `adopt_earlier_read_qc`, since an interleaved sample whose
    read_qc already ran has its two mates in CLEAN_READS.
    """
    adopt_earlier_read_qc(state, layout, study)
    unpaired = unpaired_samples_problem(study)
    if unpaired:
        error(unpaired)
    warn_if_bins_come_from_an_earlier_set(state, study)


#: The cohort steps that read one bin folder for the whole cohort.
CATALOGUE_STEPS = ("quant_bins", "classify_bins", "annotate_bins")


def warn_if_catalogue_steps_lack_dereplicate(study: Study) -> None:
    """Warn when a cohort's catalogue steps would read the first group's bins alone.

    Without `dereplicate` there is no cohort catalogue, so `_cohort_steps` gives quant_bins,
    classify_bins and annotate_bins the first group's bin set, and the other groups' bins are in
    none of their tables. `warn_if_bins_come_from_an_earlier_set` covers only a study whose
    dereplicate had completed before, so a fresh ``cohort --skip dereplicate`` said nothing.
    """
    if study.coassemble or "dereplicate" in study.steps:
        return
    affected = [step for step in CATALOGUE_STEPS if step in study.steps]
    groups = assembly_groups(study)
    if not affected or len(groups) < 2:
        return
    warning(
        "dereplicate is not in this run's steps, so there is no cohort catalogue and %s %s only "
        "the bins of %s, the first of %d assemblies. Add dereplicate to the steps to use every "
        "group's bins."
        % (
            " and ".join(affected),
            "reads" if len(affected) == 1 else "read",
            groups[0][0],
            len(groups),
        )
    )


#: Steps that produce the bin set the ones after them read, in the order each supersedes the last.
#: Leaving one out of a run does not remove its output from the study, so the plan silently points
#: the remaining steps at an earlier set.
BIN_PRODUCING_STEPS = ("bin_refinement", "reassemble_bins", "dereplicate")


def warn_if_bins_come_from_an_earlier_set(state: StepState, study: Study) -> None:
    """Say so when this run's steps read a different bin set than the study already holds.

    ``study.steps`` is both "what to run" and "what exists upstream", so
    ``--steps quant_bins`` on a finished study plans ``quant_bins -b INITIAL_BINNING/metabat2_bins``
    (the raw binner output) and ``--skip dereplicate`` on a cohort points quant_bins and the
    annotation steps at the first group's bins alone. The table is produced for a different
    genome set than the one the study's reports describe, with nothing said.

    `warn_if_cohort_steps_pinned` covers only steps pinned in the sheet, and runs before ``--skip``
    is applied, so neither case reached it.
    """
    dropped = [
        step
        for step in BIN_PRODUCING_STEPS
        if step not in study.steps
        and any(
            name == step or name.startswith(step + ":")
            for name, data in state.manifest.data.get("steps", {}).items()
            if data.get("status") == COMPLETED
        )
    ]
    if not dropped:
        return
    warning(
        "this run leaves out %s, which an earlier run of this study completed. The steps after "
        "it read the bin set that is left, so their results describe a different set of genomes "
        "than the study's reports. Add %s to --steps to use the same set."
        % (", ".join(dropped), " and ".join(dropped))
    )


def preflight_databases(steps: Sequence[Step], settings, dry_run: bool) -> None:
    """Stop before the first step if a planned step needs a database that is not ready.

    Each step's module and flags (the sheet's ``[modules]`` options included) are resolved to the
    databases they read, as `check` does. Only paths are checked; no tool runs. Under --dry-run a
    problem is a warning, so the plan is still printed.
    """
    from .. import dbcheck as _dbcheck

    errors, warnings = _dbcheck.preflight(settings, [(step.module, step.argv) for step in steps])
    for message in warnings:
        warning(message)
    if not errors:
        return
    message = "The planned steps need databases that are not ready:\n    %s" % "\n    ".join(errors)
    if dry_run:
        warning(message + "\nA run without --dry-run stops here.")
        return
    error(
        message + "\nInstall them, or remove the steps or sheet flags that need them. "
        "'metawrap2 check <module>' shows each module's databases."
    )


@contextlib.contextmanager
def study_log(layout: Layout, dry_run: bool):
    """Record everything the driver says in ``<study>/metawrap2.log``.

    Each step has its own log in ``LOGS/``, but nothing under the study directory recorded what
    the driver itself decided: the plan, the group choices, "re-running X because ...", the
    failure banner and the output audit existed on the terminal only. For a long unattended run
    that is the trail that says why the study stopped.
    """
    if dry_run:
        yield None
        return
    path = os.path.join(layout.root, _log.RUN_LOG_NAME)
    _log.configure_run_log(path)
    try:
        yield path
    finally:
        _log.configure_run_log(None)


@contextlib.contextmanager
def study_lock(layout: Layout, force: bool, dry_run: bool):
    """Hold the study directory against a second driver, as each module holds its own ``-o``.

    The manifest, ``CLEAN_READS/ALL_READS_*`` and ``run_config.json`` belong to the driver, and
    `Manifest`'s lock is per process. Two ``metawrap2 run -o study`` invocations both planned,
    both wrote the manifest (the loser's updates lost to the atomic replace) and both rebuilt the
    concatenated reads, colliding only once they reached the same module directory.

    Not taken under ``--dry-run``, which writes nothing under *-o*.
    """
    lock = _runlock.RunLock(layout.root, force=force, enabled=not dry_run)
    try:
        note = lock.acquire()
    except _runlock.LockHeld as exc:
        error(str(exc))
    if note:
        warning(note)
    try:
        yield lock
    finally:
        lock.release()


# --- entry point --------------------------------------------------------------------------


def main(argv: List[str], prog: str = "metawrap2 run", cohort: bool = False) -> int:
    """Plan and execute a study.

    `metawrap2 cohort` passes *cohort* to force per-sample assembly with the same planner.
    """
    ap = make_parser(
        prog=prog,
        description=(
            "Assemble and bin each sample of a cohort separately, then collapse the results "
            "into one non-redundant genome catalogue."
            if cohort
            else "Run the whole MetaWrap2 pipeline for a study described by a sample sheet."
        ),
    )
    ap.add_argument(
        "sheet", nargs="?", help="sample sheet (.toml/.yaml), or a directory of read files"
    )
    ap.add_argument("-o", "--output", help="study output directory")
    ap.add_argument(
        "--write-sheet",
        metavar="FILE.toml",
        help="discover read pairs in the input directory, write a TOML sample sheet, and exit",
    )
    ap.add_argument(
        "-t",
        "--threads",
        type=int,
        default=None,
        help="total threads to use, divided between concurrent steps "
        "(default: [settings] threads in metawrap2.toml, else the [limits] budget); "
        "with --executor slurm, the CPUs of each job",
    )
    ap.add_argument(
        "-j",
        "--jobs",
        type=int,
        default=1,
        help="how many independent samples to process at once; the thread budget "
        "is divided between them (default 1); with --executor slurm, how many jobs "
        "are submitted at once",
    )
    ap.add_argument(
        "--steps", nargs="+", choices=ALL_STEPS, help="override the steps from the sheet"
    )
    ap.add_argument(
        "--skip", nargs="+", choices=ALL_STEPS, default=(), help="drop these steps from the plan"
    )
    ap.add_argument(
        "--no-coassembly",
        action="store_true",
        help=(
            argparse.SUPPRESS
            if cohort
            else "assemble each sample separately instead of co-assembling"
        ),
    )
    ap.add_argument(
        "--grouper",
        choices=_group_samples.GROUPERS,
        default=None,
        help="how `group_samples` chooses the co-assembly groups (default %s; see `metawrap2 "
        "group_samples -h`). Pass group_samples' other flags, such as --max-group-kmers, under "
        "[modules] in the sheet. Not submitted by --executor slurm: run `metawrap2 group_samples` "
        "as its own job first, or group in the sheet" % _group_samples.DEFAULT_GROUPER,
    )
    ap.add_argument(
        "--no-grouping",
        action="store_true",
        help="assemble each sample on its own instead of grouping samples into co-assemblies "
        "(drops the group_samples step)",
    )
    ap.add_argument(
        "--dry-run",
        action="store_true",
        help="print the plan (every module command) and run nothing",
    )
    ap.add_argument(
        "--resume",
        action="store_true",
        help="skip steps that already finished in this output directory",
    )
    ap.add_argument(
        "--force",
        action="store_true",
        help="pass --force to each module, overwriting existing output",
    )
    ap.add_argument(
        "--cleanup",
        action="store_true",
        help="pass --cleanup to each step that has large intermediates of its own (%s), so a "
        "study can run without filling the disk. Off by default; each step says what it removed "
        "and how much that freed. A step a --resume skips is not cleaned, since it does not run"
        % ", ".join(sorted(CLEANUP_MODULES)),
    )
    ap.add_argument(
        "-m",
        "--memory",
        type=int,
        default=None,
        help="total memory budget in GB, divided between concurrent steps "
        "(default: the [limits] budget); with --executor slurm, the memory of each job",
    )
    ap.add_argument(
        "--strict-fingerprints",
        action="store_true",
        help="hash whole files when deciding whether a --resume may skip a step, "
        "instead of sampling their ends (slower, exact)",
    )
    ap.add_argument("--config", help="path to metawrap2.toml")
    ap.add_argument("--example", action="store_true", help="print an example sample sheet and exit")
    ap.add_argument(
        "--executor",
        choices=("local", "slurm"),
        default="local",
        help="run the steps on this machine (local, the default) or submit each as a Slurm "
        "job (slurm; options under [slurm] in metawrap2.toml)",
    )
    for option, what in SLURM_CLI_OPTIONS:
        ap.add_argument(
            "--slurm-" + option,
            dest="slurm_" + option,
            metavar=option.upper(),
            help="sbatch --%s for every job, overriding [slurm] (with --executor slurm)" % what,
        )
    args = ap.parse_args(argv)

    if args.example:
        print(example_sheet(cohort=cohort))
        return 0
    if args.write_sheet is not None:
        # Before the -o check below, because writing a sheet runs nothing and needs no output
        # directory, and before any workflow setup, so a bad sheet path costs nothing.
        if not args.sheet or not os.path.isdir(args.sheet):
            ap.error("--write-sheet requires a directory of read files as input")
        if not args.write_sheet.lower().endswith(".toml"):
            ap.error("--write-sheet requires an output filename ending in .toml")
        try:
            write_directory_sheet(
                args.sheet,
                args.write_sheet,
                coassemble=not (cohort or args.no_coassembly),
            )
        except FileExistsError:
            ap.error("sample sheet already exists: %s" % args.write_sheet)
        except (OSError, ValueError) as exc:
            ap.error(str(exc))
        print("Wrote sample sheet to %s" % args.write_sheet)
        return 0
    if not args.sheet or not args.output:
        ap.error(
            "a sample sheet (or directory) and -o/--output are required; "
            "see `metawrap2 run --example`"
        )

    try:
        study = (
            study_from_directory(args.sheet)
            if os.path.isdir(args.sheet)
            else load_sheet(args.sheet)
        )
    except (OSError, ValueError, TypeError) as exc:
        # Report a malformed sheet as a user error, not a traceback (a non-mapping sample entry
        # raises TypeError).
        error(str(exc))

    if args.steps:
        study.steps = tuple(args.steps)
        study.steps_chosen = True
    if args.no_coassembly or cohort:
        if cohort and study.coassemble_chosen and study.coassemble:
            # The sheet asks for a co-assembly but the command is `cohort`; the command wins,
            # with a warning.
            warning(
                "the sheet sets coassemble = true, but `metawrap2 cohort` assembles each sample "
                "separately; running per-sample. Use `metawrap2 run` to honour the sheet."
            )
        study.coassemble = False
    # Resolve after the mode is final, since --no-coassembly changes the default steps and --skip
    # applies to the result.
    resolve_steps(study)
    if not args.steps:
        # Only for steps pinned in the sheet, not for `--steps` on the command line.
        warn_if_cohort_steps_pinned(study)
    if args.skip:
        study.steps = tuple(s for s in study.steps if s not in args.skip)
    if args.no_grouping:
        if args.grouper:
            error("give --grouper or --no-grouping, not both.")
        study.steps = tuple(s for s in study.steps if s != "group_samples")
        if study.groups and not study.coassemble:
            comm(
                "--no-grouping: assembling each sample on its own, so the sheet's `group = ` "
                "keys are not used"
            )
        study.groups = {}
    if not study.steps:
        error("no steps left to run.")

    # metawrap2.cli strips the global --dry-run/--force/--resume and applies them to the shared
    # runner, so accept them from either place: `metawrap2 --dry-run run ...` and
    # `metawrap2 run ... --dry-run` behave the same.
    from .. import command as _command

    dry_run = bool(args.dry_run or _command.runner.dry_run)
    resume = bool(args.resume or _command.runner.resume)
    force = bool(args.force or _command.runner.force)

    # A scheduler's SIGTERM (wall clock, memory limit) or a dropped SSH session's SIGHUP unwinds
    # like Ctrl-C, so the steps in flight are stopped and recorded instead of being orphaned with
    # the manifest left saying they are running. Every module does this in `start_run`; the driver
    # is the process a user submits to a scheduler, so it needs it most.
    _interrupt.install_handlers()

    # Checked on both executors. `-t 0` used to fall through to the budget here and be refused
    # under --executor slurm.
    for value, flag in ((args.threads, "-t"), (args.memory, "-m"), (args.jobs, "-j")):
        if value is not None and value < 1:
            error("%s must be at least 1 (got %s)." % (flag, value))
    overridden = sorted(
        module
        for module, opts in study.module_options.items()
        if _names_option(opts, "-t", "--threads")
    )
    if overridden:
        warning(
            "the sheet sets threads for %s, and the driver divides its own -t between the steps "
            "that run at once, so the sheet's value is replaced. Use `run -t` to change the "
            "total." % ", ".join(overridden)
        )

    settings = load_settings(args.config)
    if args.executor == "slurm":
        return _main_slurm(args, study, settings, dry_run, resume, force)
    # The driver knows how many steps run at once, so it resolves the budget and divides it;
    # otherwise each concurrent module would claim the whole budget. See metawrap2.limits.
    budget = _limits.resolve(settings.limits)
    threads = args.threads or settings.threads or budget.threads
    if threads > budget.threads:
        if args.threads is not None:
            warning(
                "Asked for %d threads but the budget allows %d of this machine's %d cores; "
                "using %d. Raise [limits] max_thread_fraction or max_threads to use more."
                % (threads, budget.threads, budget.machine_cores, budget.threads)
            )
        threads = budget.threads
    memory_gb = args.memory or max(1, int(budget.memory_gb))
    if memory_gb > budget.memory_gb:
        if args.memory is not None:
            warning(
                "Asked for %d GB but the budget allows %d GB of this machine's %s; using %d. "
                "Raise [limits] max_memory_fraction or max_memory_gb to use more."
                % (
                    memory_gb,
                    int(budget.memory_gb),
                    _limits.human(budget.machine_memory_bytes),
                    int(budget.memory_gb),
                )
            )
        memory_gb = max(1, int(budget.memory_gb))
    layout = Layout(args.output)
    # A dry run only prints the plan: it creates no directory and writes nothing under -o.
    if not dry_run:
        os.makedirs(layout.root, exist_ok=True)
    global_flags = study_global_flags(force, resume, dry_run)
    with study_lock(layout, force=force, dry_run=dry_run), study_log(layout, dry_run):
        state = StepState(layout, resume=resume, strict_fingerprints=args.strict_fingerprints)
        check_study_state(state, layout, study)
        # Before the plan, because the plan is static and the groups decide the assembly steps'
        # argv.
        compute_groups(
            study,
            layout,
            threads,
            memory_gb,
            args.config,
            global_flags,
            dry_run,
            grouper=args.grouper,
            state=state,
            no_grouping=args.no_grouping,
            jobs=args.jobs,
        )
        warn_if_catalogue_steps_lack_dereplicate(study)
        steps = plan_steps(study, layout)
        if args.cleanup:
            steps = with_cleanup(steps)
        announce_study(
            study,
            layout,
            steps,
            "%d threads total, %d job(s) at a time" % (threads, args.jobs),
        )
        comm("Resource budget: %s" % budget.describe())
        overrides = _limits.overrides()
        if overrides:
            comm(
                "Budget overridden on the command line: %s"
                % ", ".join(
                    "--%s %s" % (k.replace("_", "-"), v) for k, v in sorted(overrides.items())
                )
            )

        return run_study(
            study,
            layout,
            steps,
            state,
            settings,
            dry_run,
            lambda: execute(
                steps,
                layout,
                study,
                threads,
                args.jobs,
                args.config,
                global_flags,
                state,
                dry_run,
                memory_gb=memory_gb,
                gpus=budget.gpus,
            ),
        )


def step_flags(global_flags: Sequence[str], from_scratch: bool) -> List[str]:
    """The study's global flags as one step's process should get them.

    ``--resume`` is the one global flag whose right value differs per step. The driver's own skip
    decision fingerprints a step's inputs; a step's ``.metawrap2/steps/*.done`` markers do not, so
    a child given ``--resume`` skipped every stage whose marker existed and exited 0 without
    recomputing anything. The study was then recorded as up to date against inputs it never ran
    on. A step the driver redoes from scratch is given ``--force`` instead, which is what
    overwriting its previous output means.
    """
    if not from_scratch:
        return list(global_flags)
    flags = [flag for flag in global_flags if flag != "--resume"]
    if "--force" not in flags:
        flags.append("--force")
    return flags


def study_global_flags(force: bool, resume: bool, dry_run: bool) -> List[str]:
    """The global flags every step's process gets.

    Every global flag reaches each step, which runs as its own process; --force, --resume and
    --dry-run may also have been given after `run`.
    """
    from ..cli import inherited_global_flags

    global_flags: List[str] = inherited_global_flags()
    for wanted, flag in ((force, "--force"), (resume, "--resume"), (dry_run, "--dry-run")):
        if wanted and flag not in global_flags:
            global_flags.append(flag)
    return global_flags


def announce_study(study: Study, layout: Layout, steps: Sequence[Step], resources: str) -> None:
    """Print the study banner: samples, steps, mode, resources, output and strategy."""
    announcement("METAWRAP2 STUDY: %d SAMPLE(S), %d STEP(S)" % (len(study.samples), len(steps)))
    comm("samples: %s" % ", ".join(s.name for s in study.samples))
    # In execution order, which is ALL_STEPS order: `plan_steps` reads `study.steps` as a set, so
    # `--steps quant_bins read_qc` printed the user's order and then ran read_qc first.
    comm("steps: %s" % " -> ".join(s for s in ALL_STEPS if s in study.steps))
    comm("%s assembly; %s" % ("co-" if study.coassemble else "per-sample", resources))
    if study.groups:
        comm(
            "co-assembly groups: %d over %d sample(s)"
            % (len(assembly_groups(study)), len(study.samples))
        )
    comm("output: %s" % layout.root)
    strategy = strategy_record(study)
    comm(
        "catalogue strategy: %s, %d sample(s), dereplication %s"
        % (
            strategy["strategy"],
            strategy["samples"],
            "on" if strategy["dereplicated"] else "off",
        )
    )


def run_study(
    study: Study,
    layout: Layout,
    steps: Sequence[Step],
    state: StepState,
    settings: Settings,
    dry_run: bool,
    run: Any,
) -> int:
    """Check databases, record the strategy, call *run* and write the study's provenance."""
    # Steps a --resume will skip need no databases now.
    preflight_databases([s for s in steps if state.skip_reason(s) is None], settings, dry_run)
    # Written before the first step, so a failed or interrupted study still records its strategy.
    # Not written under --dry-run.
    if not dry_run:
        record_strategy(state, study)
    try:
        return int(run())
    finally:
        # Also after a failed or interrupted study, so the cost of the finished steps is kept.
        if not dry_run:
            try:
                write_study_provenance(state, layout, study)
            except OSError as exc:
                warning("could not write the study's provenance.txt: %s" % exc)


#: ``--slurm-<option>`` flags of `run`, with the sbatch option each sets.
SLURM_CLI_OPTIONS = (
    ("partition", "partition"),
    ("account", "account"),
    ("time", "time"),
    ("qos", "qos"),
    ("constraint", "constraint"),
    ("gres", "gres"),
    ("gpus", "gpus"),
)


def _main_slurm(
    args: argparse.Namespace,
    study: Study,
    settings: Settings,
    dry_run: bool,
    resume: bool,
    force: bool,
) -> int:
    """:func:`main` for ``--executor slurm``.

    Each job gets its own CPUs and memory from ``-t``/``-m`` or ``[slurm]``, so this machine's
    ``[limits]`` budget does not cap them; the budget flags still reach every step.
    """
    if not dry_run:
        missing = _slurm.missing_commands()
        if missing:
            error(
                "--executor slurm needs the Slurm client commands on PATH; not found: %s"
                % ", ".join(missing)
            )
    overrides: Dict[str, Any] = {
        option: getattr(args, "slurm_" + option) for option, _what in SLURM_CLI_OPTIONS
    }
    if overrides["gres"] and overrides["gpus"]:
        error("give --slurm-gres or --slurm-gpus, not both")
    overrides.update(threads=args.threads, memory_gb=args.memory)
    layout = Layout(args.output)
    if not dry_run:
        os.makedirs(layout.root, exist_ok=True)
    slurm = SlurmRun(settings, overrides, tag=study_tag(layout), cwd=os.getcwd())
    # Jobs may start on a node without this machine's home directory, so each step is given the
    # config file this driver read, by absolute path.
    config = find_config(args.config)
    config = os.path.abspath(config) if config else None
    global_flags = study_global_flags(force, resume, dry_run)
    with study_lock(layout, force=force, dry_run=dry_run), study_log(layout, dry_run):
        # Grouping is not submitted as a job: it is the one stage the driver runs itself, and
        # sketching a cohort on a login node is not acceptable. An existing table is honoured
        # whether or not group_samples is in this run's steps, so the two-command form works.
        state = StepState(layout, resume=resume, strict_fingerprints=args.strict_fingerprints)
        check_study_state(state, layout, study)
        if not study.coassemble and not study.groups:
            if args.no_grouping:
                note_ignored_groups_table(layout)
            elif os.path.isfile(layout.groups_table):
                adopt_groups(study, layout)
            elif "group_samples" in study.steps:
                warning(
                    "--executor slurm does not submit the grouping step. Either run `metawrap2 "
                    "group_samples -o %s <reads>` as its own job first, or give each "
                    "`[[samples]]` entry a `group = ` key. Assembling one sample at a time for "
                    "now." % layout.grouping_dir
                )
        warn_if_catalogue_steps_lack_dereplicate(study)
        steps = plan_steps(study, layout)
        if args.cleanup:
            steps = with_cleanup(steps)
        announce_study(
            study, layout, steps, "Slurm executor, up to %d job(s) at a time" % args.jobs
        )
        return run_study(
            study,
            layout,
            steps,
            state,
            settings,
            dry_run,
            lambda: execute(
                steps,
                layout,
                study,
                0,
                args.jobs,
                config,
                global_flags,
                state,
                dry_run,
                slurm=slurm,
            ),
        )


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
