"""MetaWrap2 bin_refinement module: consolidate several bin sets into one refined set.

Given any number of folders of bins produced from the same assembly (e.g. metaBAT2, SemiBin2,
COMEBin outputs), the two built-in consolidators (:mod:`metawrap2.consolidation`) build
intersection, union and difference candidates from overlapping bins and score every candidate with
CheckM2 (CheckM1 with ``--checkm1``). They differ in how they select from that pool:

``--consolidator refiner`` (the default) applies no completeness gate to the pool, ranks candidates
on CheckM2 completeness minus a weighted CheckM2 contamination term, admits a candidate only while
most of its sequence is still novel against the bins already kept, and prunes the chosen set rather
than the pool. ``--consolidator strict-refiner`` (the default up to 2.1.6) uses ``-c``/``-x`` as a
gate on the candidate pool, ranks what survives on ``completeness - 5 * contamination`` and packs
greedily with a lookahead guard.

``--mw1-refinement`` uses MetaWrap1's method instead, the default up to 2.1.5: it hybridizes the
bin sets with Binning_refiner, scores every combined set, consolidates the best version of each bin
and dereplicates shared contigs. Its algorithms are in :mod:`metawrap2.refinement`.
``--consolidator dastool`` hands the input bin sets to DAS_Tool, which decides from single-copy
genes in one pass. Every route leaves one bin set in ``binsO``, and the remaining steps (re-scoring,
the post-dereplication cut, plots, final layout, GUNC) are the same, so the routes can be compared
on NC MAGs recovered and cost. The cut follows the method: the gated routes apply ``-c``/``-x``, the
refiner applies no completeness gate and takes contamination from
`refiner_contamination_limit`, the stricter of ``-x`` and its own ceiling (`good_bins_refiner`).
CheckM is in :mod:`metawrap2.checkm`.

External tool commands are in the COMMANDS block below and tunable numbers in the CONSTANTS block.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import itertools
import json
import os
import shlex
import shutil
from typing import Dict, List, Optional, Sequence, Tuple

from .. import checkm as _checkm
from .. import circular as _circular
from .. import consolidation as _consolidation
from .. import gunc as _gunc
from .. import mimag as _mimag
from .. import progress
from .. import recovery as _recovery
from .. import refinement as _refinement
from .. import scorecache as _scorecache
from ..checkpoint import stage_options
from ..cliformat import bounded_float, make_parser, percent
from ..config import MODULE_ENVS, load_settings
from ..constants import (
    BIN_EXTENSION,
    CONTAMINATION_WEIGHT,
    CONTIGS_SUFFIX,
    FASTA_EXTENSIONS,
    MAX_BIN_SIZE,
    MIN_BIN_SIZE,
    STATS_SUFFIX,
    TSV_SUFFIX,
    bin_filename,
    is_refined_bins_dirname,
    is_unbinned_name,
    refined_bins_dirname,
)
from ..io.seqio import contig_id, fasta_files, iter_fasta
from ..progress import bar
from ..pyrun import PY
from ..utils import strip_trailing_slash
from ..validate import check_fasta
from ._common import (
    Raw,
    absolutize_paths,
    add_score_cache_arg,
    add_scorer_args,
    announcement,
    comm,
    dry_run,
    ensure_dir,
    env_for,
    error,
    fill_command,
    finish_run,
    force,
    fs_replace_dir,
    listdir,
    make_checkpoint,
    memory_arg,
    open_score_cache,
    quoted_words,
    require_nonempty_dir,
    resolve_memory_gb,
    resolve_threads,
    run,
    scorer_notes,
    scorer_preflight,
    start_run,
    threads_arg,
    validate_inputs,
    warning,
)

CONDA_ENV = MODULE_ENVS["bin_refinement"]

# ─── COMMANDS (edit flags here) ──────────────────────────────────────────────────────────
# MetaWrap2's own helpers run in the host interpreter (env=None), not the module's conda env,
# which holds CheckM and not metawrap2. See metawrap2.pyrun.
BINNING_REFINER = PY + " -m metawrap2.intersect_bins -1 {b1} -2 {b2} -o {out}"
BINNING_REFINER_3 = PY + " -m metawrap2.intersect_bins -1 {b1} -2 {b2} -3 {b3} -o {out}"
BINNING_REFINER_N = PY + " -m metawrap2.intersect_bins {bins} -o {out}"
PLOT_BINNING = PY + " -m metawrap2.scripts.plot_binning_results {comp} {cont} {stats}"
# --search_engine diamond: DAS_Tool's default, usearch, is not free software and is not in the env.
DAS_TOOL = (
    "DAS_Tool -i {tables} -l {labels} -c {assembly} -o {prefix} -t {threads}"
    " --search_engine diamond --score_threshold {score} --write_bins"
)
# ─── CONSTANTS ───────────────────────────────────────────────────────────────────────────
DEFAULT_MIN_COMPLETION = 70  # -c; bins must exceed this % completion to be "good"
DEFAULT_MAX_CONTAM = 10  # -x; bins must stay below this % contamination
# bin_refinement ignores bins outside this size range (bytes); see constants.py
MIN_SIZE = MIN_BIN_SIZE  # 50 kb
MAX_SIZE = MAX_BIN_SIZE  # 20 Mb
#: Upper limit on input bin sets for --mw1-refinement. It refines and scores combinations of the
#: sets, so cost grows quickly; this guards against accidental large runs and is not an algorithmic
#: limit. Both candidate-pool consolidators and dastool take any number of sets.
MAX_BIN_SETS = 6
MW1_MAX_BIN_SETS = MAX_BIN_SETS
#: Which bin-set combinations to build. "pairs-and-all" matches the original 2- and 3-set
#: behaviour (every pair plus the all-way combination); see refinement_plan().
COMBINATION_MODES = ("pairs-and-all", "pairs", "all")
DEFAULT_COMBINATIONS = "pairs-and-all"
#: How the bin sets are merged into one.
#:
#: "refiner" (default): the same candidate pool as "strict-refiner", selected without a completeness
#: gate, ranked on CheckM2 completeness minus a weighted CheckM2 contamination term, and admitted
#: only while most of a candidate's sequence is still novel against the bins already kept
#: (metawrap2.consolidation.select_coverage). Scored against one gold standard per cohort on the
#: four CAMI cohorts it recovers more distinct genomes at 90/5 and 70/10 than DAS Tool, Binette,
#: MAGScoT, UniteM and each input binner on three of four cohorts, and at one tier on the fourth.
#:
#: "strict-refiner" (the default up to 2.1.6): the same candidate pool, gated on the requested
#: -c/-x, then disjoint bins selected on completeness - W * contamination with a lookahead guard
#: (metawrap2.consolidation.select). Unions let a bin be more complete than any input version of it.
#:
#: "metawrap1" (--mw1-refinement): MetaWrap1's method, the default up to 2.1.5. Binning_refiner
#: intersections of every bin-set combination, each scored with CheckM, then the best version of
#: each bin chosen by pairwise 80% overlap, and shared contigs dereplicated.
#:
#: "dastool": score the input bins on single-copy genes and aggregate in one pass, a different
#: accuracy/cost trade-off. On per-sample bins, MetaWrap1's method recovered 13 NC MAGs to DAS
#: Tool's 10, for 4.52 CPU-hours against 0.62.
CONSOLIDATORS = ("refiner", "strict-refiner", "dastool")
#: Selection by score and sequence novelty, the default from this version.
REFINER_CONSOLIDATOR = "refiner"
#: Selection gated on -c/-x, the default up to 2.1.6. The --contamination-weight and
#: --near-threshold-margin flags belong to this method and are refused with any other.
STRICT_CONSOLIDATOR = "strict-refiner"
#: MetaWrap1's method, selected with --mw1-refinement and not listed among --consolidator's choices.
MW1_CONSOLIDATOR = "metawrap1"
DEFAULT_CONSOLIDATOR = REFINER_CONSOLIDATOR
#: The methods that build and score the candidate pool and then select from it. They share every
#: step except the selection itself, so a run of one cannot be resumed as the other.
CANDIDATE_CONSOLIDATORS = (REFINER_CONSOLIDATOR, STRICT_CONSOLIDATOR)
#: Older --consolidator values, still accepted and not listed in --help, because a published run
#: request already uses them: "coverage" and "default" named the refiner before it was renamed,
#: "metawrap2" and "strict" named the gated method and "hybrid" was its opt-in name in development
#: builds, and "metawrap" named MetaWrap1's method when it was the default.
CONSOLIDATOR_ALIASES = {
    "coverage": REFINER_CONSOLIDATOR,
    "default": REFINER_CONSOLIDATOR,
    "metawrap2": STRICT_CONSOLIDATOR,
    "strict": STRICT_CONSOLIDATOR,
    "hybrid": STRICT_CONSOLIDATOR,
    "metawrap": MW1_CONSOLIDATOR,
}
#: The candidate pool both built-in consolidators select from (see metawrap2.consolidation): graph
#: edge at 10% shared contigs, partners within 4x of each other's length, cliques of up to 3 bins,
#: and derived candidates between 200 kb and 20 Mb.
CANDIDATE_MIN_OVERLAP = _consolidation.MIN_OVERLAP_FRACTION
CANDIDATE_MAX_LENGTH_RATIO = _consolidation.MAX_LENGTH_RATIO
CANDIDATE_MAX_COMBO = _consolidation.MAX_COMBO
CANDIDATE_MIN_LENGTH = _consolidation.MIN_LENGTH
CANDIDATE_MAX_LENGTH = _consolidation.MAX_LENGTH
#: Directory for each kind of derived candidate, scored as one bin set each.
CANDIDATE_SET_PREFIX = "bins_candidates_"
#: Under work_files: the candidate pool, and which candidate became each consolidated bin.
POOL_FILE = "consolidation_pool.json"
CONSOLIDATED_BINS_FILE = "consolidated_bins.tsv"
#: The refiner's own contamination ceiling on its chosen set, and the ceiling the
#: post-dereplication cleanup uses under that method. The effective ceiling is the STRICTER of this
#: and the requested -x; see `refiner_contamination_limit`. The published arms of the method were
#: measured with this ceiling alone in force (no -x narrowing it), so a run at a strict -x delivers
#: fewer bins than those tables show.
REFINER_CONTAMINATION_CEILING = 50.0
#: Smallest bin the refiner keeps in its chosen set, the value its sweeps used.
REFINER_MIN_BIN_LENGTH = 500_000
#: DAS_Tool's default score threshold, a quality floor on the bins it keeps (like -c/-x).
DEFAULT_DASTOOL_SCORE = 0.5
# ───────────────────────────────────────────────────────────────────────────────────────────


def _parse_args(argv: List[str]) -> argparse.Namespace:
    p = make_parser(
        prog="metawrap2 bin_refinement",
        usage="metawrap2 bin_refinement [options] -o output_dir -b DIR1,DIR2[,DIR3...]",
        description="Consolidate any number of bin sets (from the same assembly) into a refined "
        "set. Contig names must be consistent across the bin folders.",
    )
    p.add_argument("-o", "--output", required=True, help="output directory")
    threads_arg(p)
    memory_arg(p)
    p.add_argument(
        "-c",
        "--completeness",
        type=percent(),
        default=DEFAULT_MIN_COMPLETION,
        help="minimum %% completion of bins (below 50 meets no MIMAG tier)",
    )
    p.add_argument(
        "-x",
        "--contamination",
        type=percent(),
        default=DEFAULT_MAX_CONTAM,
        help="maximum acceptable %% contamination of bins",
    )
    p.add_argument(
        "-b",
        "--bin-sets",
        action="append",
        default=[],
        dest="bin_sets",
        metavar="DIR1,DIR2,...",
        help="the bin sets to consolidate: folders of bins (.fa/.fasta) from the same assembly, "
        "comma-separated, or the option repeated once per folder. Order sets the internal names "
        "binsA, binsB, ... A value that names an existing folder is taken whole, so a folder "
        "whose name contains a comma can be given with -b on its own",
    )
    # Older spellings: --bins DIR (repeated) and --bin_sets mean -b. -A..-F named up to six sets
    # positionally; they still work but cannot be mixed with -b.
    for alias in ("--bin_sets", "--bins"):
        p.add_argument(alias, action="append", dest="bin_sets", help=argparse.SUPPRESS)
    p.add_argument("-A", "--bins-a", help=argparse.SUPPRESS)
    for letter in "BCDEF":
        p.add_argument("-" + letter, "--bins-" + letter.lower(), help=argparse.SUPPRESS)
    p.add_argument(
        "--refine-combinations",
        choices=COMBINATION_MODES,
        default=None,
        help="with --mw1-refinement, which bin-set combinations to build with Binning_refiner: "
        "'pairs-and-all' (default) every pair plus the all-way combination; "
        "'pairs' every pair only (cheaper); 'all' every subset of size >=2 "
        "(the number grows exponentially). Has no effect with 2 or 3 bin sets. Implies "
        "--mw1-refinement unless --consolidator is given",
    )
    p.add_argument(
        "--skip-refinement",
        dest="refine",
        action="store_false",
        help="don't use Binning_refiner to make refined bins from binner combinations. Implies "
        "--mw1-refinement unless --consolidator is given",
    )
    p.add_argument(
        "--score-everything",
        action="store_true",
        help="score every bin with CheckM, including ones excluded by size or fragmentation. "
        "Slower; use it to check that the filter is correct",
    )
    p.add_argument(
        "--skip-checkm",
        dest="run_checkm",
        action="store_false",
        help="don't run CheckM to assess bins. Implies --mw1-refinement unless --consolidator "
        "is given",
    )
    p.add_argument(
        "--skip-gunc",
        dest="run_gunc",
        action="store_false",
        help="don't run GUNC on the final bins. This skips the chimerism check, which CheckM "
        "does not do, and the need for the GUNC database",
    )
    # `score` spells it --no-gunc; accept that here too.
    p.add_argument("--no-gunc", dest="run_gunc", action="store_false", help=argparse.SUPPRESS)
    p.add_argument(
        "--skip-consolidation",
        dest="consolidate",
        action="store_false",
        help="don't choose the best version of each bin; just pick the best folder. Implies "
        "--mw1-refinement unless --consolidator is given",
    )
    amb = p.add_mutually_exclusive_group()
    amb.add_argument(
        "--keep-ambiguous",
        dest="dereplicate",
        action="store_const",
        const="keep",
        help="for contigs in more than one bin, keep them in all bins (--mw1-refinement; "
        "implies it unless --consolidator is given)",
    )
    amb.add_argument(
        "--remove-ambiguous",
        dest="dereplicate",
        action="store_const",
        const="remove",
        help="for contigs in more than one bin, remove them from all bins (--mw1-refinement; "
        "implies it unless --consolidator is given)",
    )
    p.set_defaults(dereplicate="partial")  # default: keep only in the best bin
    p.add_argument(
        "--checkm-jobs",
        type=int,
        default=0,
        metavar="N",
        help="number of bin sets to score with CheckM in parallel (default 0: as many as memory "
        "allows; 1: one at a time)",
    )
    p.add_argument(
        "--checkm2-ttable",
        type=int,
        choices=(4, 11),
        default=None,
        metavar="N",
        help="run CheckM2 under this translation table only (4 or 11) instead of trying both. "
        "Ignored with --checkm1",
    )
    add_scorer_args(p)
    add_score_cache_arg(p)
    p.add_argument(
        "--consolidator",
        default=None,
        metavar="{%s}" % ",".join(CONSOLIDATORS),
        help="how to merge the bin sets into one set. Both built-in methods add unions and "
        "differences of overlapping bins to their intersections and score every candidate with "
        "CheckM; they differ in how they select. 'refiner' (default) applies no completeness "
        "gate, ranks on CheckM2 completeness minus a weighted CheckM2 contamination term and "
        "admits a candidate only while most of its sequence is still novel against the bins "
        "already kept; 'strict-refiner' (the default up to 2.1.6) uses -c/-x as a gate on the "
        "candidate pool, ranks what survives on completeness - W * contamination and packs "
        "greedily with a lookahead guard; 'dastool' scores the input bins on single-copy genes and "
        "aggregates in one pass, and needs -a and the metawrap2-binqc env (created by `metawrap2 "
        "install-env bin_refinement`)",
    )
    p.add_argument(
        "--mw1-refinement",
        action="store_true",
        help="consolidate with MetaWrap1's method, the default up to 2.1.5: Binning_refiner "
        "intersections of every bin-set combination, the best version of each bin chosen by "
        "80%% overlap, and shared contigs dereplicated",
    )
    p.add_argument(
        "--near-threshold-margin",
        metavar="C,X",
        default=None,
        help="with --consolidator strict-refiner, also keep bins up to C percentage points less "
        "complete and X points more "
        "contaminated than -c/-x ask for; '10,0' is the measured recommendation. Bins meeting "
        "-c/-x are still chosen first and the set of them is unchanged; the extra bins only use "
        "contigs none of them claimed, and carry tier=near_threshold in the stats. The thresholds "
        "are applied to an estimate, so without a margin a bin the estimator puts just under -c "
        "is discarded even when it is in truth above it. Widening -x as well ('10,5') adds mostly "
        "bins that are genuinely dirty, since the contamination the estimator under-reports is "
        "the contamination it cannot see, so the completeness margin is the one that pays. "
        "Refused with every other method: the refiner applies no -c gate to widen, and "
        "--mw1-refinement and --consolidator dastool have no candidate ranking to tier",
    )
    # --coverage-consolidator asked for this method by name before it became the default and was
    # renamed. It still does, and like the value aliases above it is not advertised. Its dest
    # follows the new name, so the run record carries no older vocabulary.
    p.add_argument(
        "--coverage-consolidator", dest="ask_refiner", action="store_true", help=argparse.SUPPRESS
    )
    p.add_argument(
        "--max-covered",
        type=float,
        default=0.20,
        metavar="F",
        help="with --consolidator refiner (the default), the largest fraction of a candidate's "
        "base pairs that "
        "may already be covered by kept bins before it is passed over (default 0.20). Raising it "
        "emits more, more redundant bins; lowering it is stricter. This replaces pairwise "
        "containment, which normalises by the smaller of two bins and so cannot see sequence a "
        "candidate shares with several kept bins at once. Refused with --consolidator "
        "strict-refiner, --consolidator dastool and --mw1-refinement, which have no novelty test",
    )
    p.add_argument(
        "--min-bin-length",
        type=int,
        default=REFINER_MIN_BIN_LENGTH,
        metavar="BP",
        help="with --consolidator refiner (the default), the smallest bin kept in the chosen set "
        "(default "
        "%d). It is applied after selection, never to the candidate pool, so it cannot remove a "
        "genome before the method can reach it. The default is the value the method's sweeps used; "
        "lower it for a cohort with genuinely small genomes, since the rest of bin_refinement "
        "keeps candidates from 200 kb. Refused with --consolidator strict-refiner, --consolidator "
        "dastool and --mw1-refinement, which prune no chosen set" % REFINER_MIN_BIN_LENGTH,
    )
    p.add_argument(
        "--max-recall",
        action="store_true",
        help="with --consolidator refiner (the default), also keep a candidate that is itself high "
        "quality when "
        "the bins covering it are more contaminated, the signature of a chimera that has absorbed "
        "a clean genome. Recovers 7 to 11 more near-complete genomes per CAMI cohort and takes "
        "total bins per near-complete genome to 2.3-4.8x, against one near-complete bin per "
        "near-complete genome without it, so it is off by default. Refused with --consolidator "
        "strict-refiner, --consolidator dastool and --mw1-refinement, which have no novelty test "
        "to override",
    )
    # The spellings these three flags had up to 2.1.7, still accepted and not advertised, because a
    # published run request already uses them. Added after the current spellings so the defaults
    # above are the ones argparse keeps.
    p.add_argument("--coverage-max-covered", dest="max_covered", type=float, help=argparse.SUPPRESS)
    p.add_argument("--coverage-min-length", dest="min_bin_length", type=int, help=argparse.SUPPRESS)
    p.add_argument(
        "--coverage-protect", dest="max_recall", action="store_true", help=argparse.SUPPRESS
    )
    p.add_argument(
        "--contamination-weight",
        type=bounded_float(0, None),
        default=None,
        metavar="W",
        help="with --consolidator strict-refiner, rank candidate bins by completeness - W * "
        "contamination (default %g). A lower W favours more complete bins over cleaner ones. "
        "Refused with every other method, including the refiner, which rank on their own terms: "
        "add --consolidator strict-refiner to use it" % CONTAMINATION_WEIGHT,
    )
    p.add_argument(
        "-a",
        "--assembly",
        help="assembly the bins came from (required by --consolidator dastool, which reads the "
        "contigs itself; the refiner and --mw1-refinement do not need it). Also used for the "
        "binned fraction and, for a long-read assembly, the complete circular column, read "
        "from the contig_circularity.tsv `assembly` wrote beside it",
    )
    p.add_argument(
        "--dastool-score",
        type=bounded_float(0, 1),
        default=DEFAULT_DASTOOL_SCORE,
        help="DAS_Tool --score_threshold: minimum bin score to keep",
    )
    p.add_argument("--config", help="path to metawrap2.toml")
    args = p.parse_args(argv)
    if args.consolidator is not None and args.consolidator not in (
        CONSOLIDATORS + (MW1_CONSOLIDATOR,) + tuple(CONSOLIDATOR_ALIASES)
    ):
        p.error(
            "argument --consolidator: invalid choice: %r (choose from %s)"
            % (args.consolidator, ", ".join(repr(c) for c in CONSOLIDATORS))
        )
    return args


def _mw1_only_options(args) -> List[str]:
    """The options given in *args* that only MetaWrap1's method uses."""
    found = []
    if not args.run_checkm:
        found.append("--skip-checkm")
    if not args.refine:
        found.append("--skip-refinement")
    if not args.consolidate:
        found.append("--skip-consolidation")
    if args.refine_combinations is not None:
        found.append("--refine-combinations")
    if args.dereplicate == "keep":
        found.append("--keep-ambiguous")
    elif args.dereplicate == "remove":
        found.append("--remove-ambiguous")
    return found


def _method_label(given: str) -> str:
    """How to name a resolved consolidator in a message, as the user would have asked for it."""
    return "--mw1-refinement" if given == MW1_CONSOLIDATOR else "--consolidator " + given


def resolve_consolidator(args) -> str:
    """Set ``args.consolidator`` to the method this run uses, and return it.

    The result is ``refiner`` (the default), ``strict-refiner`` (the gated method, the default up to
    2.1.6), ``metawrap1`` (MetaWrap1's method) or ``dastool``.

    * An old name in --consolidator is mapped (``coverage`` and ``default`` to the refiner,
      ``metawrap2``, ``strict`` and ``hybrid`` to the strict refiner, ``metawrap`` to MetaWrap1's
      method), with a one-line note.
    * --mw1-refinement selects MetaWrap1's method. It conflicts with any --consolidator value.
    * --coverage-consolidator asks for the refiner by name. It conflicts with any other
      --consolidator value and with --mw1-refinement, since it is a method rather than an option
      of one.
    * Without --consolidator, an option that only MetaWrap1's method uses (--skip-checkm,
      --skip-refinement, --skip-consolidation, --refine-combinations, --keep-ambiguous,
      --remove-ambiguous) selects it, with a note, so those options work as they did up to 2.1.5.
      With an explicit --consolidator refiner or strict-refiner they are an error.
    * --contamination-weight and --near-threshold-margin belong to the strict refiner and are an
      error with any other, including the refiner. --max-covered, --max-recall and --min-bin-length
      belong to the refiner and are an error with any other.
    """
    given = args.consolidator
    if given in CONSOLIDATOR_ALIASES:
        mapped = CONSOLIDATOR_ALIASES[given]
        comm("--consolidator %s is an older name; using %s." % (given, _method_label(mapped)))
        given = mapped
    if args.mw1_refinement:
        if given in CONSOLIDATORS:
            error(
                "--mw1-refinement and --consolidator %s cannot be used together: each picks a "
                "consolidator.\n"
                "Drop --consolidator to use MetaWrap1's method, or drop --mw1-refinement to use "
                "%s." % (given, given)
            )
        given = MW1_CONSOLIDATOR
    if bool(getattr(args, "ask_refiner", False)):
        # The flag that opted into this method before it was the default and renamed still asks
        # for it by name.
        if given is None:
            given = REFINER_CONSOLIDATOR
        elif given != REFINER_CONSOLIDATOR:
            label = _method_label(given)
            error(
                "--coverage-consolidator cannot be used with %s: it is a different selection "
                "method, not an option of that one.\n"
                "Drop --coverage-consolidator, or drop %s to use --consolidator %s (the "
                "default)." % (label, label, REFINER_CONSOLIDATOR)
            )
    mw1_options = _mw1_only_options(args)
    if given is None:
        if mw1_options:
            comm(
                "%s applies to MetaWrap1's refinement, so this run uses it (--mw1-refinement)."
                % " and ".join(mw1_options)
            )
            given = MW1_CONSOLIDATOR
        else:
            given = DEFAULT_CONSOLIDATOR
    elif given in CANDIDATE_CONSOLIDATORS and mw1_options:
        error(
            "--consolidator %s and %s cannot be used together: %s applies to MetaWrap1's "
            "refinement only.\n"
            "Drop --consolidator %s to use MetaWrap1's method, or drop %s."
            % (given, mw1_options[0], mw1_options[0], given, mw1_options[0])
        )
    if args.contamination_weight is not None and given != STRICT_CONSOLIDATOR:
        label = _method_label(given)
        reason = (
            "which ranks candidates on CheckM2 completeness minus its own weighted CheckM2 "
            "contamination term"
            if given == REFINER_CONSOLIDATOR
            else "which ranks bins with the fixed weight %g" % CONTAMINATION_WEIGHT
        )
        error(
            "--contamination-weight cannot be used with %s, %s.\n"
            "This flag belongs to the consolidator that was the default up to release 2.1.6, so a "
            "command line written then needs one change here: use --consolidator %s to rank with "
            "a weight you choose, or drop --contamination-weight to use %s as it ships.\n"
            "It is refused rather than ignored because ignoring it would change which bins the "
            "run delivers without saying so." % (label, reason, STRICT_CONSOLIDATOR, label)
        )
    margin = getattr(args, "near_threshold_margin", None)
    if margin is not None and given != STRICT_CONSOLIDATOR:
        label = _method_label(given)
        reason = (
            "which applies no -c gate to widen, so there is no near-threshold tier"
            if given == REFINER_CONSOLIDATOR
            else "which has no candidate ranking to tier"
        )
        error(
            "--near-threshold-margin cannot be used with %s, %s.\n"
            "Use --consolidator %s instead of %s, or drop --near-threshold-margin."
            % (label, reason, STRICT_CONSOLIDATOR, label)
        )
    args.near_threshold_margins = _parse_margin(margin)
    max_covered = float(getattr(args, "max_covered", 0.20))
    if not 0.0 <= max_covered <= 1.0:
        error("--max-covered takes a fraction between 0 and 1 (got %g)." % max_covered)
    min_length = int(getattr(args, "min_bin_length", REFINER_MIN_BIN_LENGTH))
    if min_length < 0:
        error("--min-bin-length cannot be negative (got %d)." % min_length)
    if given != REFINER_CONSOLIDATOR:
        label = _method_label(given)
        for flag, value, default in (
            ("--max-covered", max_covered, 0.20),
            ("--max-recall", bool(getattr(args, "max_recall", False)), False),
            ("--min-bin-length", min_length, REFINER_MIN_BIN_LENGTH),
        ):
            if value != default:
                error(
                    "%s only applies to --consolidator %s, and this run uses %s.\n"
                    "Drop %s to use %s as it is, or drop %s to use --consolidator %s (the "
                    "default)."
                    % (
                        flag,
                        REFINER_CONSOLIDATOR,
                        label,
                        flag,
                        label,
                        label,
                        REFINER_CONSOLIDATOR,
                    )
                )
    if args.contamination_weight is None:
        args.contamination_weight = CONTAMINATION_WEIGHT
    if args.refine_combinations is None:
        args.refine_combinations = DEFAULT_COMBINATIONS
    args.consolidator = given
    return given


def _parse_margin(value: Optional[str]) -> Tuple[float, float]:
    """``"C,X"`` as (completeness points, contamination points); ``None`` as no margin.

    Both must be at least 0, and a margin of 0,0 is the same as no margin at all.
    """
    if value is None:
        return (0.0, 0.0)
    parts = [p.strip() for p in str(value).split(",")]
    if len(parts) != 2:
        error(
            "--near-threshold-margin takes two numbers separated by a comma, the completeness "
            "points and the contamination points, for example '10,5'. Got %r." % value
        )
    out = []
    for part, name in zip(parts, ("completeness", "contamination")):
        try:
            number = float(part)
        except ValueError:
            error("--near-threshold-margin %s must be a number, not %r." % (name, part))
        if number < 0:
            error("--near-threshold-margin %s cannot be negative (got %g)." % (name, number))
        out.append(number)
    return (out[0], out[1])


def _split_bin_sets(values: Sequence[str]) -> List[str]:
    """The folders named by -b values: each comma-separated, unless the value is a folder."""
    found: List[str] = []
    for value in values:
        if os.path.isdir(os.path.expanduser(value)) or "," not in value:
            found.append(value)
        else:
            found.extend(part.strip() for part in value.split(",") if part.strip())
    return found


def collect_bin_sets(args) -> List[str]:
    """The input bin-set directories, in order: from -b, or from the older -A..-F.

    Order sets each label (binsA, binsB, ...), and therefore the refinement plan and the bin
    numbering in each refined set, so it is part of the interface.
    """
    lettered = [
        getattr(args, "bins_" + letter) for letter in "abcdef" if getattr(args, "bins_" + letter)
    ]
    listed = _split_bin_sets(getattr(args, "bin_sets", None) or [])
    if lettered and listed:
        error(
            "Give the bin sets one way: -b DIR1,DIR2,... or the older -A/-B/-C..., not both.\n"
            "For example: -b %s" % ",".join(lettered + listed)
        )
    ordered = [os.path.abspath(os.path.expanduser(p)) for p in (lettered or listed)]
    if not ordered:
        error("No bin sets given. Pass them with -b DIR1,DIR2,... (or -b once per folder).")
    seen: Dict[str, str] = {}
    for path in ordered:
        key = os.path.realpath(path)
        if key in seen:
            error(
                "The bin set %s is given twice%s. Give each folder once."
                % (path, "" if seen[key] == path else " (also as %s)" % seen[key])
            )
        seen[key] = path
    if not dry_run():
        # A dry run plans a study whose bin folders do not exist yet.
        missing = [path for path in ordered if not os.path.isdir(path)]
        if missing:
            error(
                "Not a folder: %s.\nEach bin set is a folder of bins. Paths given to -b are "
                "separated by commas, so a path with a comma in it must name an existing folder "
                "and be given with -b on its own." % ", ".join(missing)
            )
    return ordered


def _refuse_empty_consolidation(
    candidates: int,
    scored: int,
    assembly_bp: int,
    refiner: bool,
    completeness: float,
    contamination: float,
    min_length: Optional[int],
    out: str,
) -> None:
    """Stop a run whose candidate pool is not empty but whose chosen set is.

    A zero that is really a failure is the worst thing a consolidation can emit: it exits 0, it
    reads as a sample that holds no recoverable genome, and every consumer reads the bin count
    rather than the exit code. Two mechanisms reach here with nothing else visibly wrong:

    * **Nothing carries a score.** With no usable scorer output every candidate is unscored and the
      selection has nothing to rank. The run warns once per candidate, but a warning inside a long
      log is not a stop.
    * **Every candidate measures zero length.** Bin sizes are summed from the assembly by contig
      name, and a name the assembly does not hold contributes nothing, so a naming mismatch between
      the assembly and the bin sets puts every candidate under the minimum size and the prune
      empties the chosen set.

    The message says which of the two it is, so the next step is not a bisection.
    """
    lines = [
        "consolidation chose no bins from %d candidate(s)." % candidates,
        "This is refused rather than written as an empty result, because a bin count of zero",
        "cannot be told apart from a sample that holds no recoverable genome.",
        "",
    ]
    if not scored:
        lines += [
            "Cause: not one candidate carries a %s score." % ("CheckM2" if refiner else "CheckM"),
            "Read the scorer's own log and the .stats.tsv files in %s." % out,
        ]
    elif assembly_bp == 0:
        lines += [
            "Cause: every contig length read from the assembly is zero, so every candidate",
            "measures 0 bp and the minimum-size prune removes all of them. The usual reason is a",
            "naming mismatch between the assembly given with -a and the bin sets.",
        ]
    elif refiner and min_length is not None:
        lines += [
            "%d candidate(s) were scored, so the chosen set was emptied by the limits that apply"
            % scored,
            "to it: minimum size %d bp (--min-bin-length) and a contamination ceiling of %.1f%%,"
            % (min_length, contamination),
            "the stricter of -x and this method's own 50%. Raise -x or lower --min-bin-length if",
            "that is what you intend, and check that -a names the assembly the bin sets came from.",
        ]
    else:
        lines += [
            "%d candidate(s) were scored and none survived selection." % scored,
        ]
    error("\n".join(lines))


def drop_empty_bin_sets(bin_sets: Sequence[str]) -> List[str]:
    """The bin sets that hold at least one bin, warning about each one that holds none.

    A binner with nothing to cluster writes an empty folder and exits 0 (metaBAT2 on a small
    assembly does), and the other sets can still be refined. Only an existing folder with no FASTA
    is dropped; a missing path is left for the input checks. If every set is empty this returns an
    empty list and the caller writes an empty final set.
    """
    kept: List[str] = []
    for index, path in enumerate(bin_sets):
        if os.path.isdir(path) and not any(
            name.endswith(tuple(FASTA_EXTENSIONS)) for name in os.listdir(path)
        ):
            warning("bin set %d (%s) has no bins in it; refining without it." % (index + 1, path))
            continue
        kept.append(path)
    if not kept:
        warning(
            "Every bin set given is empty (%s); writing an empty final bin set.\n"
            "Check the binning logs. A binner that makes no bins usually had too few contigs "
            "above its length cut-off, or no coverage for them." % ", ".join(bin_sets)
        )
    elif len(kept) < len(bin_sets):
        comm(
            "Refining %d of %d bin sets; they are relabelled %s in order."
            % (len(kept), len(bin_sets), ", ".join(bin_set_label(i) for i in range(len(kept))))
        )
    return kept


def write_empty_result(out: str, completeness: float, contamination: float) -> str:
    """Write the final bin set for a run with no bins: an empty folder and a header-only table."""
    final = os.path.join(out, refined_bins_dirname(completeness, contamination))
    os.makedirs(final, exist_ok=True)
    with open(final + STATS_SUFFIX, "w") as fh:
        fh.write("\t".join(_checkm.STATS_HEADER) + "\n")
    return final


def bin_set_label(index: int) -> str:
    """The internal name of the *index*-th input bin set: binsA ... binsZ, then binsAA, binsAB, ..."""
    letters = ""
    index += 1
    while index:
        index, rest = divmod(index - 1, 26)
        letters = chr(ord("A") + rest) + letters
    return "bins" + letters


def combined_label(labels: Sequence[str]) -> str:
    """The name of the set refined from *labels*, e.g. (binsA, binsC) -> binsAC."""
    return "bins" + "".join(label[len("bins") :] for label in labels)


#: The original refinement plan for 2 and 3 inputs, kept unchanged.
#:
#: The build order and the orientation of each pair both matter. Binning_refiner numbers output
#: bins by input folder order, so binsBC built as (C, B), as this module has always done, numbers
#: bins differently from (B, C). Changing this changes results for existing 2- and 3-binner runs.
_LEGACY_PLANS: Dict[int, List[Tuple[Tuple[str, ...], str]]] = {
    2: [(("binsA", "binsB"), "binsAB")],
    3: [
        (("binsA", "binsB"), "binsAB"),
        (("binsC", "binsB"), "binsBC"),
        (("binsA", "binsC"), "binsAC"),
        (("binsA", "binsB", "binsC"), "binsABC"),
    ],
}


def refinement_plan(
    labels: Sequence[str], combinations: str = DEFAULT_COMBINATIONS
) -> List[Tuple[Tuple[str, ...], str]]:
    """The bin-set combinations to refine, as [(input labels, output label), ...].

    For two or three inputs this returns :data:`_LEGACY_PLANS` unchanged, so those runs match
    earlier versions. For more inputs:

    ``pairs-and-all`` (default)
        every pair, then the combination of all of them, as in the 3-input case (3 pairs plus the
        triple).
    ``pairs``
        every pair only. Cheaper: the number of CheckM runs grows quadratically, not
        exponentially.
    ``all``
        every subset of size >= 2. Thorough and expensive: 2**n - n - 1 combinations.
    """
    if combinations not in COMBINATION_MODES:
        raise ValueError(
            "combinations must be one of %s, got %r" % (", ".join(COMBINATION_MODES), combinations)
        )
    labels = list(labels)
    if len(labels) < 2:
        return []
    if combinations == DEFAULT_COMBINATIONS and len(labels) in _LEGACY_PLANS:
        # Only valid for the canonical A/B/C labels, which is how main() names them.
        legacy = _LEGACY_PLANS[len(labels)]
        if labels == [bin_set_label(i) for i in range(len(labels))]:
            return list(legacy)

    plan: List[Tuple[Tuple[str, ...], str]] = []
    if combinations == "all":
        sizes = range(2, len(labels) + 1)
    else:
        sizes = range(2, 3)
    for size in sizes:
        for combo in itertools.combinations(labels, size):
            plan.append((combo, combined_label(combo)))
    if combinations == DEFAULT_COMBINATIONS and len(labels) > 2:
        all_way = tuple(labels)
        plan.append((all_way, combined_label(all_way)))
    return plan


def _fix_contig_naming(path: str) -> bool:
    """Normalise a bin fasta's headers in place. Returns True if the file was rewritten.

    The header is reduced to the contig id (:func:`contig_id`), dropping description text that
    binners append (current metaBAT2 writes ``total_depth=.. sample_depths=..``, which made its bins
    match nothing). Any remaining '=' becomes '_', as in fix_config_naming.py, because '=' breaks
    some downstream tools.

    Files with clean headers are not rewritten, which avoids needless I/O and keeps their mtimes.
    """
    records = list(iter_fasta(path))
    fixed = [(contig_id(h).replace("=", "_"), seq) for h, seq in records]
    if all(new == old for (new, _), (old, _) in zip(fixed, records)):
        return False
    with open(path, "w") as out:
        out.writelines(">%s\n%s\n" % (header, seq) for header, seq in fixed)
    return True


def _copy_bins(src: str, dest: str) -> int:
    """Copy size-filtered bins from *src* into *dest* as bin-name.fa. Returns count kept.

    The unbinned catch-all is skipped by name. `binning` writes CONCOCT's leftovers to
    ``concoct_bins/unbinned.fasta`` so users can see what no binner claimed, and the AMBER scorer
    also skips it. Copied in, it would go through CheckM, every Binning_refiner combination and
    dereplication as if it were a genome. On CAMI2 GI the size filter happened to drop it (69.8 MB,
    over 20 MB), but a smaller catch-all would pass.

    What the size filter drops is summarised separately for each end. Bins over the ceiling hold
    too much sequence to be one genome. Bins under the floor are fragments that might have grown
    with a different binner in the set. On a CAMI2 CONCOCT set the filter removed 10 of 99 bins
    holding 41% of the sequence (7 over the ceiling, the largest 131.8 Mb), which accounts for most
    of the recall refinement appears to lose. Percentages use file size, as the filter does.
    """
    ensure_dir(dest)
    n = 0
    dropped: dict[str, list[int]] = {"over": [], "under": []}
    total = 0
    for name in sorted(os.listdir(src)):
        full = os.path.join(src, name)
        if not os.path.isfile(full):
            continue
        if is_unbinned_name(name):
            comm("Skipping %s: it holds the unbinned contigs, not a bin" % full)
            continue
        size = os.path.getsize(full)  # portable (no `stat -c`)
        total += size
        if MIN_SIZE < size < MAX_SIZE:
            base = os.path.splitext(name)[0]
            shutil.copy(full, os.path.join(dest, base + BIN_EXTENSION))
            n += 1
        else:
            dropped["over" if size >= MAX_SIZE else "under"].append(size)
            comm("Skipping %s because the bin size is not between 50kb and 20Mb" % full)
    for end, label in (("over", "above the 20Mb ceiling"), ("under", "below the 50kb floor")):
        sizes = dropped[end]
        if sizes:
            # A set of empty bin files leaves total at 0. The caller stops the run on the 0 bins
            # this returns, so the share of the set's sequence is left out of the line.
            share = (
                ""
                if not total
                else ", holding %.1f%% of the set's sequence" % (100.0 * sum(sizes) / total)
            )
            comm("  %d bin(s) %s%s (largest %.1fMb)" % (len(sizes), label, share, max(sizes) / 1e6))
    return n


def holds_an_input(path: str, inputs: Sequence[str]) -> bool:
    """Whether *path* is one of the *inputs* or a directory holding one.

    ``--force`` clears every ``bins*`` directory under ``-o`` before the inputs are read, so an
    input given from inside the output (``-b OUT/work_files/binsO -o OUT --force``) was deleted
    and the run then stopped with "No valid bin sets were given".
    """
    real = os.path.realpath(path)
    for src in inputs:
        src = os.path.realpath(strip_trailing_slash(src))
        if src == real or src.startswith(real + os.sep):
            return True
    return False


def _count_bins(path: str) -> int:
    return (
        len([f for f in os.listdir(path) if f.endswith(BIN_EXTENSION)])
        if os.path.isdir(path)
        else 0
    )


def write_contig_table(bins_dir: str, path: str) -> int:
    """Write *bins_dir*'s contig-to-bin membership to *path* as TSV. Returns the row count.

    Used for the table beside each final bin set (read by Anvio and similar tools) and for
    DAS_Tool's per-bin-set input. One writer keeps the format identical; DAS_Tool given a
    differently formatted table consolidates nothing without an error.
    """
    rows = 0
    with open(path, "w") as out_fh:
        for name in sorted(os.listdir(bins_dir)):
            if not name.endswith(BIN_EXTENSION):
                continue
            bin_name = os.path.splitext(name)[0]
            for header, _seq in iter_fasta(os.path.join(bins_dir, name)):
                out_fh.write("%s\t%s\n" % (contig_id(header), bin_name))
                rows += 1
    return rows


def assembly_for_bins(assembly: str, work: str) -> str:
    """The assembly to hand a consolidator, with headers that match the copied bins.

    The bins have been through :func:`_fix_contig_naming` (header reduced to the contig id, '='
    replaced by '_'). A consolidator matches assembly contig names against the bin tables, so
    unnormalised names give an empty consolidation without an error.

    Records with no sequence are also dropped. DAS_Tool reads the assembly with R's ``fread``; an
    empty record gives a one-field line, the read stops, and every later contig is reported "not
    found in assembly" (36,854 of them). CAMI2's gold-standard assembly has two such records;
    `binning` already removes them from its own working copy.

    A copy is written only if something changed (not needed for metaSPAdes or MEGAHIT names with
    no empty records), since assemblies can be gigabytes.
    """
    renamed = [
        (contig_id(h).replace("=", "_"), h, seq)
        for h, seq in iter_fasta(assembly, desc="bin_refinement: reading the assembly")
    ]
    empty = [new for new, _old, seq in renamed if not seq]
    if not empty and all(new == contig_id(old) for new, old, _seq in renamed):
        return assembly
    ensure_dir(work)
    normalized = os.path.join(work, "assembly_normalized.fa")
    reasons = []
    if any(new != contig_id(old) for new, old, _seq in renamed):
        reasons.append("headers need the same normalisation the bins got")
    if empty:
        reasons.append(
            "%d record(s) have no sequence, which DAS_Tool's assembly reader stops on" % len(empty)
        )
    comm("writing %s: %s" % (os.path.basename(normalized), "; ".join(reasons)))
    with open(normalized, "w") as fh:
        fh.writelines(">%s\n%s\n" % (new, seq) for new, _old, seq in renamed if seq)
    return normalized


def _run_dastool(args, env: Optional[str], out: str, labels: Sequence[str]) -> None:
    """Consolidate the bin sets in *out* with DAS_Tool, leaving the result as ``binsO``.

    binsO is where the built-in consolidation also writes, so the later steps (CheckM re-scoring,
    the post-consolidation cut, ranking plots, final layout, GUNC) are the same for every
    consolidator. The cut itself follows the method; see `good_bins_refiner`.
    """
    work = os.path.join(out, "work_files")
    ensure_dir(work)
    tables = []
    for label in labels:
        table = os.path.join(work, label + ".dastool.tsv")
        if not dry_run():
            rows = write_contig_table(os.path.join(out, label), table)
            comm("%s contributes %d contigs to DAS_Tool" % (label, rows))
        tables.append(table)

    assembly = args.assembly if dry_run() else assembly_for_bins(args.assembly, work)
    prefix = os.path.join(work, "dastool", "DASTool")
    ensure_dir(os.path.dirname(prefix))
    run(
        fill_command(
            DAS_TOOL,
            tables=",".join(tables),
            labels=",".join(labels),
            assembly=assembly,
            prefix=prefix,
            threads=args.threads,
            score=args.dastool_score,
        ),
        env=env,
        tool="DAS_Tool",
    )
    if dry_run():
        return
    produced = prefix + "_DASTool_bins"
    if not os.path.isdir(produced):
        error(
            "DAS_Tool did not produce %s.\n"
            "Its log is in %s. This happens when DAS_Tool finds no single-copy genes, usually "
            "because the contig names in the bins do not match the assembly given "
            "with -a." % (os.path.basename(produced), os.path.dirname(prefix))
        )
    binsO = os.path.join(out, "binsO")
    ensure_dir(binsO)
    # Renamed to bin_001.fasta, matching every MetaWrap2 bin set and the .stats.tsv keys. DAS_Tool's
    # names record each bin's input set, so the mapping is written to dastool_bin_names.tsv.
    kept = 0
    provenance = []
    for name in sorted(os.listdir(produced)):
        if os.path.splitext(name)[1] in FASTA_EXTENSIONS:
            kept += 1
            renamed = bin_filename(kept)
            shutil.copy(os.path.join(produced, name), os.path.join(binsO, renamed))
            provenance.append((os.path.splitext(renamed)[0], name))
    with open(os.path.join(work, "dastool_bin_names.tsv"), "w") as fh:
        fh.write("bin\tdastool_name\n")
        fh.writelines("%s\t%s\n" % row for row in provenance)
    comm("DAS_Tool kept %d bins (score threshold %s)" % (kept, args.dastool_score))
    if kept == 0:
        warning(
            "DAS_Tool kept no bins at --dastool-score %s. Its per-bin scores are in "
            "%s_DASTool_summary.tsv; lower the threshold if the best score there is acceptable."
            % (args.dastool_score, prefix)
        )


def _candidate_set_dirs(out: str) -> List[str]:
    """The derived-candidate sets of a candidate-pool run present in *out*, sorted."""
    return [
        name
        for name in sorted(listdir(out))
        if name.startswith(CANDIDATE_SET_PREFIX) and os.path.isdir(os.path.join(out, name))
    ]


def _build_candidate_pool(out: str, labels: Sequence[str]) -> None:
    """Build the candidate pool from the input bin sets in *out*.

    The input bins are candidates where they are, in binsA, binsB, ... Each kind of derived
    candidate is written as its own bin set (``bins_candidates_union`` and so on) so the CheckM step
    scores it with the input sets, in parallel under ``--checkm-jobs``. Contig sequences come from
    the input bins, so no assembly is needed. The pool, with each candidate's contigs, is recorded
    in ``work_files/consolidation_pool.json`` for the consolidation step.
    """
    bins: Dict[str, frozenset] = {}
    files: Dict[str, str] = {}
    sequences: Dict[str, str] = {}
    for label in labels:
        for path in fasta_files(os.path.join(out, label)):
            name = "%s/%s" % (label, os.path.splitext(os.path.basename(path))[0])
            contigs = []
            for header, seq in iter_fasta(path):
                contig = contig_id(header)
                contigs.append(contig)
                sequences.setdefault(contig, seq)
            if contigs:
                bins[name] = frozenset(contigs)
                files[name] = os.path.relpath(path, out)
    lengths = {contig: len(seq) for contig, seq in sequences.items()}
    pool = _consolidation.build_candidates(
        bins,
        lengths,
        max_combo=CANDIDATE_MAX_COMBO,
        min_overlap=CANDIDATE_MIN_OVERLAP,
        max_length_ratio=CANDIDATE_MAX_LENGTH_RATIO,
        min_length=CANDIDATE_MIN_LENGTH,
        max_length=CANDIDATE_MAX_LENGTH,
    )

    # A resumed run rebuilds every derived set, so none is left half-written.
    for name in _candidate_set_dirs(out):
        shutil.rmtree(os.path.join(out, name))
    numbers: Dict[str, int] = {}
    records = []
    for cand in pool.values():
        if cand.kind == _consolidation.ORIGINAL:
            rel = files[cand.parents[0]]
        else:
            set_dir = CANDIDATE_SET_PREFIX + cand.kind
            numbers[cand.kind] = numbers.get(cand.kind, 0) + 1
            rel = os.path.join(set_dir, bin_filename(numbers[cand.kind]))
            ensure_dir(os.path.join(out, set_dir))
            with open(os.path.join(out, rel), "w") as fh:
                fh.writelines(">%s\n%s\n" % (c, sequences[c]) for c in sorted(cand.contigs))
        records.append(
            {
                "file": rel,
                "signature": cand.signature,
                "kind": cand.kind,
                "parents": list(cand.parents),
                "contigs": sorted(cand.contigs),
            }
        )
    work = os.path.join(out, "work_files")
    ensure_dir(work)
    path = os.path.join(work, POOL_FILE)
    with open(path + ".tmp", "w") as fh:
        json.dump({"lengths": dict(sorted(lengths.items())), "candidates": records}, fh)
    os.replace(path + ".tmp", path)
    kinds = _consolidation.count_kinds(pool.values())
    comm(
        "candidate pool: %d candidates from %d input bins (%s)"
        % (len(pool), len(bins), ", ".join("%d %s" % (n, k) for k, n in kinds.items()))
    )


def _read_stats_rows(stats_path: str) -> Dict[str, List[str]]:
    """``{bin name: row}`` from a ``.stats.tsv``, or an empty dict if there is none."""
    rows: Dict[str, List[str]] = {}
    if not os.path.isfile(stats_path):
        return rows
    with open(stats_path) as fh:
        fh.readline()
        for line in fh:
            cut = line.rstrip("\n").split("\t")
            if len(cut) >= 3:
                rows[cut[0]] = cut
    return rows


def _consolidate_candidates(
    out: str,
    comp: float,
    cont: float,
    weight: float,
    margins: Tuple[float, float] = (0.0, 0.0),
    refiner: bool = False,
    max_covered: float = 0.20,
    protect: bool = False,
    refiner_contamination_weight: float = 2.0,
    min_bin_length: int = REFINER_MIN_BIN_LENGTH,
    refiner_contamination_ceiling: float = REFINER_CONTAMINATION_CEILING,
) -> None:
    """Select bins into ``binsO`` from the scored candidate pool.

    With *refiner* false this is the strict refiner (``--consolidator strict-refiner``): -c/-x gate
    the pool and the chosen bins share no contig, so they are not dereplicated. With *refiner* true
    this is the default (``--consolidator refiner``): nothing gates the pool, candidates are
    admitted on novel sequence, and the limits apply to the chosen set.

    Each candidate's score is read from the ``.stats.tsv`` of the set its file is in.
    ``work_files/consolidated_bins.tsv`` records the candidate behind each bin, how it was made
    and the score it was chosen on.
    """
    work = os.path.join(out, "work_files")
    with open(os.path.join(work, POOL_FILE)) as fh:
        saved = json.load(fh)
    lengths = saved["lengths"]
    pool: Dict[str, _consolidation.Candidate] = {}
    files: Dict[str, str] = {}
    stats_rows: Dict[str, Dict[str, List[str]]] = {}
    scores: Dict[str, Tuple[float, float]] = {}
    rows: Dict[str, List[str]] = {}
    for record in saved["candidates"]:
        key = record["signature"]
        pool[key] = _consolidation.Candidate(
            key, frozenset(record["contigs"]), record["kind"], tuple(record["parents"])
        )
        files[key] = record["file"]
        set_dir = os.path.dirname(record["file"])
        if set_dir not in stats_rows:
            stats_rows[set_dir] = _read_stats_rows(os.path.join(out, set_dir + STATS_SUFFIX))
        row = stats_rows[set_dir].get(os.path.splitext(os.path.basename(record["file"]))[0])
        if row is not None:
            scores[key] = (float(row[1]), float(row[2]))
            rows[key] = row
    unscored = len(pool) - len(scores)
    if unscored:
        warning("%d candidate bin(s) have no CheckM score and are not considered" % unscored)

    comp_margin, cont_margin = margins
    if refiner:
        # The refiner does not take -c as a gate. A gate on the candidate pool
        # deletes a genome before it can be chosen whenever the estimator misjudges its only good
        # bin: on CAMI3 toy the estimator puts the best input bin of a truly near-complete genome
        # at a median 12.2% completeness, which a 90/5 gate cannot see. The requested
        # contamination sets a ceiling on the CHOSEN set, where it cannot remove a genome that is
        # already represented; refiner_contamination_limit takes the stricter of it and the
        # method's own ceiling, and the cleanup after dereplication applies the same limit.
        result = _consolidation.select_coverage(
            pool,
            scores,
            lengths,
            contamination_weight=refiner_contamination_weight,
            max_covered=max_covered,
            protect=protect,
            min_length=min_bin_length,
            max_contamination=refiner_contamination_limit(cont, refiner_contamination_ceiling),
        )
    else:
        result = _consolidation.select(
            pool,
            scores,
            comp,
            cont,
            weight=weight,
            lookahead=True,
            lengths=lengths,
            completeness_margin=comp_margin,
            contamination_margin=cont_margin,
        )
    # Only under the refiner. The gated methods take -c/-x as a gate, so an empty chosen set there
    # is the honest answer to a threshold nothing met, and writing the empty result is their
    # documented contract. Under the refiner -c is not a gate, so an empty set cannot be explained
    # by what was asked for and always means something upstream went wrong.
    if refiner and pool and not result.chosen:
        _refuse_empty_consolidation(
            len(pool),
            len(scores),
            sum(lengths.values()),
            refiner,
            comp,
            refiner_contamination_limit(cont, refiner_contamination_ceiling) if refiner else cont,
            min_bin_length if refiner else None,
            out,
        )
    binsO = os.path.join(out, "binsO")
    ensure_dir(binsO)
    stats_lines = ["\t".join(_checkm.STATS_HEADER) + "\n"]
    table = ["bin\tkind\tparents\tcompleteness\tcontamination\tscore\ttier\tcandidate\n"]
    for number, picked in enumerate(result.chosen, start=1):
        key = picked.candidate.signature
        shutil.copy(os.path.join(out, files[key]), os.path.join(binsO, bin_filename(number)))
        stem = os.path.splitext(bin_filename(number))[0]
        stats_lines.append("\t".join([stem] + rows[key][1:]) + "\n")
        table.append(
            "%s\t%s\t%s\t%s\t%s\t%.4f\t%s\t%s\n"
            % (
                stem,
                picked.candidate.kind,
                ",".join(picked.candidate.parents),
                rows[key][1],
                rows[key][2],
                picked.score,
                "requested" if picked.tier == 0 else "near_threshold",
                files[key],
            )
        )
    with open(binsO + STATS_SUFFIX, "w") as fh:
        fh.writelines(stats_lines)
    with open(os.path.join(work, CONSOLIDATED_BINS_FILE), "w") as fh:
        fh.writelines(table)
    kinds = _consolidation.count_kinds(result.chosen)
    if refiner:
        # No lookahead and no -c gate under this method, so neither count would mean anything.
        comm(
            "selected %d bins (%s) by score and sequence novelty at most %.0f%% already covered; "
            "%d candidate(s) were passed over for offering too little novel sequence or for "
            "failing the limits on the chosen set"
            % (
                len(result.chosen),
                ", ".join("%d %s" % (n, k) for k, n in kinds.items()),
                100.0 * max_covered,
                result.blocked,
            )
        )
    else:
        comm(
            "selected %d bins (%s) at contamination weight %g; %d candidate(s) overlapped a "
            "better one, %d derived candidate(s) were refused by the lookahead check"
            % (
                len(result.chosen),
                ", ".join("%d %s" % (n, k) for k, n in kinds.items()),
                weight,
                result.blocked,
                result.rejected_by_lookahead,
            )
        )


def _refine(out: str, env: Optional[str], inputs: Sequence[str], dest: str) -> None:
    """Run Binning_refiner on any number of bin folders (relative to *out*) into *dest*.

    Two or three folders are passed as -1/-2/-3, as in earlier versions. More than three use the
    repeatable -i flag.

    ``-ms`` is left at Binning_refiner's own default of 524288 bp, so an intersection bin under
    0.5 Mb is discarded here even though this module's own floors are 50 kb (`_copy_bins`) and
    200 kb (the candidate pool). Every published MetaWrap1-method number was measured with that
    default, so it is passed through rather than aligned.
    """
    refined = "Refined_" + dest[len("bins") :]  # binsAB -> Refined_AB
    if len(inputs) == 2:
        cmd = fill_command(BINNING_REFINER, b1=inputs[0], b2=inputs[1], out=refined)
    elif len(inputs) == 3:
        cmd = fill_command(BINNING_REFINER_3, b1=inputs[0], b2=inputs[1], b3=inputs[2], out=refined)
    else:
        cmd = fill_command(
            BINNING_REFINER_N,
            bins=Raw(" ".join("-i %s" % shlex.quote(b) for b in inputs)),
            out=refined,
        )
    run(cmd, env=None, tool="binning_refiner", cwd=out)
    produced = os.path.join(out, refined, "Refined")
    if dry_run():
        return
    if not os.path.isdir(produced):
        error("Binning_refiner did not produce refined bins for %s." % dest)
    # Replaces any partial set left by a crashed run when --resume redoes the refine step.
    fs_replace_dir(produced, os.path.join(out, dest))
    comm("there are %d refined bins in %s" % (_count_bins(os.path.join(out, dest)), dest))
    shutil.rmtree(os.path.join(out, refined))


def _normalize_bin_extensions(bin_set_dir: str) -> None:
    """Give every bin in a bin-set directory the canonical BIN_EXTENSION.

    One directory can hold ``.fa``, ``.fna`` and ``.fasta``. CheckM takes a single ``-x``
    extension and would score only matching files.
    """
    for f in listdir(bin_set_dir):
        stem, ext = os.path.splitext(f)
        if ext and ext in FASTA_EXTENSIONS and ext != BIN_EXTENSION:
            os.replace(
                os.path.join(bin_set_dir, f), os.path.join(bin_set_dir, stem + BIN_EXTENSION)
            )


def _tier_map(out: str) -> Dict[str, str]:
    """bin stem -> "requested" | "near_threshold", from the selector's own table.

    Read rather than recomputed, so the cleanup cannot disagree with the selection about which
    tier a bin is in.
    """
    path = os.path.join(out, "work_files", CONSOLIDATED_BINS_FILE)
    tiers: Dict[str, str] = {}
    if not os.path.isfile(path):
        return tiers
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        try:
            i_bin, i_tier = header.index("bin"), header.index("tier")
        except ValueError:
            return tiers
        for line in fh:
            cut = line.rstrip("\n").split("\t")
            if len(cut) > max(i_bin, i_tier):
                tiers[cut[i_bin]] = cut[i_tier]
    return tiers


TIER_COLUMN = "tier"
REQUESTED_TIER = "requested"
NEAR_THRESHOLD_TIER = "near_threshold"


def annotate_tier(stats_path: str, tiers: Dict[str, str]) -> int:
    """Add a ``tier`` column to a ``.stats.tsv``; return how many rows were annotated.

    Without this, a consumer reading only the delivered `metawrap_*_bins.stats.tsv` cannot tell a
    bin that met -c/-x from one a `--near-threshold-margin` admitted: the distinction lived only in
    `work_files/consolidated_bins.tsv`, which a downstream tool has no reason to read. A bin the
    selector did not tier - every bin of a run without a margin, and any bin that reached the final
    set another way - is written as "requested", which is what it is.
    """
    if not os.path.isfile(stats_path):
        return 0
    with open(stats_path) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    if not rows:
        return 0

    header = rows[0]
    if TIER_COLUMN in header:
        # Already annotated (a --resume re-ran this step): overwrite rather than append twice.
        tier_at = header.index(TIER_COLUMN)
    else:
        tier_at = len(header)
        header = header + [TIER_COLUMN]

    width = len(header)
    out: List[List[str]] = [header]
    annotated = 0
    for row in rows[1:]:
        row = row + [""] * (width - len(row))
        row[tier_at] = tiers.get(row[0], REQUESTED_TIER)
        annotated += 1
        out.append(row)
    with open(stats_path, "w") as fh:
        fh.writelines("\t".join(row) + "\n" for row in out)
    return annotated


def count_tier(stats_path: str, tier: str) -> int:
    """How many rows of a ``.stats.tsv`` carry *tier* in the tier column.

    Read from the table `annotate_tier` wrote, so both halves of the reported split come from one
    source. Counting the FASTA files instead disagreed with the row count whenever the directory
    and the table disagreed, which an interrupted post-consolidation cut leaves behind.
    """
    if not os.path.isfile(stats_path):
        return 0
    with open(stats_path) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    if not rows or TIER_COLUMN not in rows[0]:
        return 0
    at = rows[0].index(TIER_COLUMN)
    return sum(1 for row in rows[1:] if len(row) > at and row[at] == tier)


def good_bins_tiered(
    stats_path: str, comp: float, cont: float, margins, tiers: Dict[str, str]
) -> List[str]:
    """`good_bins`, but a near-threshold bin is judged against the WIDENED gate.

    The post-consolidation cleanup exists to drop bins that fell below the thresholds after contig
    dereplication. Applied with the requested comp/cont to every bin it deletes every bin a
    `--near-threshold-margin` admitted, by construction, since those bins are defined as not
    meeting the requested gate. That made the flag a no-op on the delivered bin set: on cami2_oral
    the selector picked 278 bins and marked 27 near_threshold, and the cleanup removed exactly
    those 27, leaving the output byte-identical to a no-margin run.

    Tier 0 is judged against the requested thresholds exactly as before, so the guarantee that the
    requested tier is unchanged is preserved here too. Only tier 1 gets the wider gate.
    """
    comp_margin, cont_margin = margins
    good: List[str] = []
    if not os.path.isfile(stats_path):
        return good
    with open(stats_path) as fh:
        for line in fh:
            cut = line.rstrip("\n").split("\t")
            # The header is recognised by its completeness cell (see refinement.is_stats_header).
            # A substring test over the whole line dropped any bin named with "compl" in it.
            if len(cut) < 3 or _refinement.is_stats_header(cut):
                continue
            lo, hi = comp, cont
            if tiers.get(cut[0]) == "near_threshold":
                lo, hi = comp - comp_margin, cont + cont_margin
            if lo <= float(cut[1]) <= 100 and 0 <= float(cut[2]) <= hi:
                good.append(cut[0])
    return good


def refiner_contamination_limit(
    cont: float, ceiling: float = REFINER_CONTAMINATION_CEILING
) -> float:
    """The contamination ceiling the refiner applies to its CHOSEN set.

    The stricter of the requested -x and the method's own ceiling, so -x narrows the delivered set
    and a -x looser than the ceiling does not relax it. One function for both the selection and
    the post-dereplication cleanup, so the two cannot disagree about which bins are allowed.

    Contamination is the one threshold this method does apply. -c is not a gate here (a gate on
    the candidate pool deletes a genome before selection can reach it), and the ceiling runs on
    the chosen set rather than the pool, where it cannot remove a genome that is already
    represented. The arms in the published tables ran with the method's own ceiling alone, so a
    run at a strict -x delivers fewer bins than those tables show.
    """
    return min(cont, ceiling)


def good_bins_refiner(stats_path: str, cont: float, ceiling: float) -> List[str]:
    """`good_bins`, but completeness is never a gate.

    The post-consolidation cleanup under ``--consolidator refiner``, the default, whether it was
    asked for by name, by ``--coverage-consolidator`` or by being the default. That method exists
    because a completeness gate on the candidate pool deletes a genome before it can be chosen.
    Re-applying `-c` to the consolidated set afterwards would undo that at the last step and leave
    the method with no effect on the delivered bins: on a 90/5 run of the test fixture the
    delivered set was two bins, both already above 90%.

    Contamination is still honoured, as the stricter of `-x` and the method's own ceiling, where it
    cannot remove a genome that is already represented. The limit comes from
    `refiner_contamination_limit`, which the selection uses too, so the cleanup and the selection
    cannot disagree.
    """
    limit = refiner_contamination_limit(cont, ceiling)
    good: List[str] = []
    if not os.path.isfile(stats_path):
        return good
    with open(stats_path) as fh:
        for line in fh:
            cut = line.rstrip("\n").split("\t")
            # The header is recognised by its completeness cell (see refinement.is_stats_header).
            # A substring test over the whole line dropped any bin named with "compl" in it.
            if len(cut) < 3 or _refinement.is_stats_header(cut):
                continue
            if 0 <= float(cut[2]) <= limit:
                good.append(cut[0])
    return good


def good_bins(stats_path: str, comp: float, cont: float) -> List[str]:
    """Return names of bins in a .stats file meeting the completion/contamination thresholds.

    Both bounds are inclusive. Also used by `metawrap2 score`, so both commands count good bins
    the same way.
    """
    good: List[str] = []
    if not os.path.isfile(stats_path):
        return good
    with open(stats_path) as fh:
        for line in fh:
            cut = line.rstrip("\n").split("\t")
            # The header is recognised by its completeness cell (see refinement.is_stats_header).
            # A substring test over the whole line dropped any bin named with "compl" in it.
            if len(cut) < 3 or _refinement.is_stats_header(cut):
                continue
            if comp <= float(cut[1]) <= 100 and 0 <= float(cut[2]) <= cont:
                good.append(cut[0])
    return good


#: Memory in GB budgeted per parallel CheckM1 call on the reduced tree (the default with
#: --checkm1) and on the full tree (--full-tree), from CheckM's guidance. pplacer's memory is per
#: process, ~34 GB for the full tree, and it gains little past 8 threads, so sets run in parallel
#: instead of giving one call more threads.
CHECKM1_CALL_GB = _checkm.REDUCED_TREE_GB
CHECKM1_FULL_TREE_CALL_GB = _checkm.FULL_TREE_GB

#: Memory in GB budgeted per parallel CheckM2 call (one DIAMOND block and the prediction model).
CHECKM2_CALL_GB = 24


def checkm_budget(args) -> int:
    """How many CheckM calls fit at once: memory per call first, then one thread per call."""
    if args.checkm2:
        per_call = CHECKM2_CALL_GB
    else:
        per_call = CHECKM1_FULL_TREE_CALL_GB if args.full_tree else CHECKM1_CALL_GB
    return max(1, min(args.memory // per_call, args.threads))


#: The score cache under work_files, one per scorer and CheckM1 tree, so a resume never mixes
#: their scores.
SCORE_CACHE = "checkm_scores.%s.json"

#: Records which scorer filled the per-set ``.stats`` files, so ``--resume`` can refuse to
#: continue a run with another one.
SCORER_FILE = "scorer.txt"

#: Scorer names (see :func:`scorer_name`), as named in messages and as the options that select them.
_SCORER_LABELS = {
    "checkm2": ("CheckM2", "--checkm2 (the default)"),
    "checkm1_reduced": ("CheckM1 on the reduced tree", "--checkm1"),
    "checkm1": ("CheckM1 on the full tree", "--checkm1 --full-tree"),
}


def scorer_name(args) -> str:
    """``checkm2``, ``checkm1_reduced`` or ``checkm1`` (full tree): the scorer *args* select.

    Used in file names. The reduced and full trees can choose different marker sets, so they are
    kept apart. Plain ``checkm1`` is the full tree, which runs from before 2.1.4 used by default.
    """
    if args.checkm2:
        return "checkm2"
    return "checkm1" if args.full_tree else "checkm1_reduced"


def _scorer_of_stats(out: str) -> Optional[str]:
    """The scorer that wrote the per-set ``.stats.tsv`` files in *out*, or None if none exist.

    For runs from before :data:`SCORER_FILE` existed, whose CheckM1 default was the full tree.
    """
    for parent in (out, os.path.join(out, "work_files")):
        for name in sorted(listdir(parent)):
            if not (name.startswith("bins") and name.endswith(STATS_SUFFIX)):
                continue
            found = _checkm.stats_scorer(os.path.join(parent, name))
            if found:
                return found
    return None


def _check_resumed_scorer(out: str, args, resume: bool) -> None:
    """Stop a ``--resume`` that would mix scores from two scorers (or CheckM1 trees) in one run.

    Before 2.1.4 the default was CheckM1, so resuming an older run without ``--checkm1`` would
    re-score only the final set with CheckM2. A run that is not resumed records its scorer.
    """
    path = os.path.join(out, "work_files", SCORER_FILE)
    wanted = scorer_name(args)
    if resume:
        recorded = None
        if os.path.isfile(path):
            with open(path) as fh:
                recorded = fh.read().strip() or None
        else:
            recorded = _scorer_of_stats(out)
        if recorded and recorded != wanted:
            label, flag = _SCORER_LABELS.get(recorded, (recorded, "the same scorer"))
            error(
                "%s was scored with %s, and this run would score with %s.\n"
                "Resume with %s, or start again with --force."
                % (out, label, _SCORER_LABELS[wanted][0], flag)
            )
        if os.path.isfile(path):
            return
    if not dry_run():
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as fh:
            fh.write(wanted + "\n")


#: Written under work_files by every run, naming the consolidation method it used, so
#: ``--resume`` can tell the methods apart. A name an older run recorded is mapped through
#: CONSOLIDATOR_ALIASES on read, so a run recorded as "coverage" or "metawrap2" resumes as the
#: method it actually used. Runs from before 2.1.11, and all runs from before 2.1.6, recorded
#: nothing if they used MetaWrap1's method; those are recognised by their finished
#: Binning_refiner step instead.
CONSOLIDATOR_FILE = "consolidator.txt"


def _check_resumed_consolidator(out: str, args, ckpt) -> None:
    """Stop a ``--resume`` that would continue a run with another consolidation method.

    MetaWrap1's method builds a different candidate set, and the two candidate-pool methods
    select differently from the same pool, so continuing one as another mixes them.

    Every run records its method, including MetaWrap1's and DAS_Tool's. Only candidate-pool runs
    used to, which left the finished Binning_refiner step as the only evidence of a MetaWrap1
    run: one started with --skip-refinement sets no such step, so resuming it without
    --mw1-refinement switched the method with no message and cut the delivered bins on
    contamination alone.
    """
    path = os.path.join(out, "work_files", CONSOLIDATOR_FILE)
    if ckpt.resume:
        recorded = None
        if os.path.isfile(path):
            with open(path) as fh:
                recorded = fh.read().strip() or None
            # A run started before the methods were renamed recorded the name of the day.
            if recorded is not None:
                recorded = CONSOLIDATOR_ALIASES.get(recorded, recorded)
        elif ckpt.finished("refine"):
            recorded = MW1_CONSOLIDATOR
        # DAS_Tool used to be exempt, from when its runs recorded no method. A refiner run resumed
        # as dastool then skipped DAS_Tool and delivered the refiner's selection.
        if recorded and recorded != args.consolidator:
            if recorded == MW1_CONSOLIDATOR:
                error(
                    "%s was started with MetaWrap1's refinement (the default up to 2.1.5).\n"
                    "Resume with --mw1-refinement, or start again with --force to use the "
                    "current default." % out
                )
            error(
                "%s was started with --consolidator %s.\n"
                "Resume with --consolidator %s, or start again with --force."
                % (out, recorded, recorded)
            )
    if dry_run():
        return
    if not ckpt.resume or not os.path.isfile(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as fh:
            fh.write(args.consolidator + "\n")


def checkm_jobs(args, n_sets: int) -> int:
    """How many of *n_sets* bin sets to score at once: ``--checkm-jobs``, or the memory budget."""
    asked = getattr(args, "checkm_jobs", 0) or 0
    if asked:
        return max(1, min(asked, n_sets))
    return max(1, min(n_sets, checkm_budget(args)))


def _run_checkm_set(
    bin_set_dir: str,
    args,
    env: Optional[str],
    checkm2_env: Optional[str] = None,
    cache: Optional[_checkm.BinScoreCache] = None,
    threads: Optional[int] = None,
    mem_gb: Optional[int] = None,
) -> str:
    """Run CheckM on one bin set and report the number of 'good' bins. Returns the .stats path.

    Uses `run_checkm_cached` because the hybrid sets overlap: on a three-binner refinement, 32% of
    the bins across the seven sets are repeats. Reported numbers are unchanged.
    """
    comm(
        "Running %s on %s bins"
        % ("CheckM2" if args.checkm2 else "CheckM", os.path.basename(bin_set_dir))
    )
    stats = _checkm.run_checkm_cached(
        bin_set_dir,
        cache=cache,
        prefilter=not args.score_everything,
        say=comm,
        threads=args.threads if threads is None else threads,
        mem_gb=args.memory if mem_gb is None else mem_gb,
        env=env,
        reduced_tree=not args.full_tree,
        checkm2=args.checkm2,
        checkm2_env=checkm2_env,
        ttable=args.checkm2_ttable,
    )
    n = len(good_bins(stats, args.completeness, args.contamination))
    # Both bounds are inclusive here, which is what good_bins applies. See refinement.passes for
    # the strict comparison the selectors use.
    comm(
        "%d 'good' bins found in %s (>=%s%% completion and <=%s%% contamination)"
        % (n, os.path.basename(bin_set_dir), args.completeness, args.contamination)
    )
    return stats


def _score_bin_sets(
    out: str,
    sets: Sequence[str],
    args,
    env: Optional[str],
    checkm2_env: Optional[str],
    score_cache: _checkm.BinScoreCache,
    jobs: int,
    per_threads: int,
    per_memory: int,
) -> None:
    """Score every bin set, *jobs* at a time. A failure in any set stops the run.

    With *jobs* 1 the sets are scored one after another. Otherwise `plan_scoring` first assigns
    each bin to one set, in set order, so the result does not depend on which set finishes first.
    The sets are then scored in parallel into the cache, and a final pass writes each set's
    ``.stats.tsv`` from the cache without running CheckM.
    """
    dirs = [os.path.join(out, name) for name in sets]
    desc = "bin_refinement: %s on bin sets" % ("CheckM2" if args.checkm2 else "CheckM")
    if jobs <= 1:
        # Counted in the bins each set has to score, not in sets: the sets overlap, so a later
        # set mostly reuses scores and takes a fraction of the time of the first. The plan reads
        # every bin, so it is made only when the counter is shown, and against a copy of this
        # run's scores without the shared cache, so its lookups change no cache or its counts.
        scoring = progress.start(desc, unit=" bin") if len(sets) > 1 else None
        try:
            plan: Dict[str, List[str]] = {}
            if scoring is not None and scoring.active and not dry_run():
                estimate = _checkm.BinScoreCache()
                with score_cache.lock:
                    estimate.rows = dict(score_cache.rows)
                plan = _checkm.plan_scoring(dirs, estimate, prefilter=not args.score_everything)
                scoring.set_total(sum(len(v) for v in plan.values()) or None)
            for directory in dirs:
                _run_checkm_set(directory, args, env, checkm2_env, cache=score_cache)
                if scoring is not None:
                    scoring.update(len(plan.get(directory, ())))
        except BaseException:
            if scoring is not None:
                scoring.close(complete=False)
            raise
        if scoring is not None:
            scoring.close()
        return

    plan = _checkm.plan_scoring(dirs, score_cache, prefilter=not args.score_everything)
    comm(
        "%d bin(s) to score across %d set(s): %s"
        % (
            sum(len(v) for v in plan.values()),
            len(dirs),
            ", ".join("%s %d" % (os.path.basename(d), len(plan[d])) for d in dirs),
        )
    )

    scorer_kwargs = {
        "threads": per_threads,
        "mem_gb": per_memory,
        "env": env,
        "reduced_tree": not args.full_tree,
        "checkm2": args.checkm2,
        "checkm2_env": checkm2_env,
        "ttable": args.checkm2_ttable,
    }

    def score(directory: str) -> None:
        _checkm.score_bins(directory, plan[directory], score_cache, **scorer_kwargs)

    done = 0
    to_score = sum(len(v) for v in plan.values())
    with (
        progress.counter(desc, total=to_score, unit=" bin") as scoring,
        concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool,
    ):
        futures = {pool.submit(score, d): d for d in dirs if plan[d]}
        for future in concurrent.futures.as_completed(futures):
            future.result()  # re-raises a failure from that set
            scoring.update(len(plan[futures[future]]))
            done += 1
            comm(
                "scored %d of %d bin set(s) (%s)"
                % (done, len(futures), os.path.basename(futures[future]))
            )

    # Every bin is in the cache now, so this writes the per-set files and runs no CheckM.
    for name in sets:
        _run_checkm_set(
            os.path.join(out, name),
            args,
            env,
            checkm2_env,
            cache=score_cache,
            threads=per_threads,
            mem_gb=per_memory,
        )


def _bin_set_dirs(out: str) -> List[str]:
    """Bin-set directories in *out* (binsA, ..., binsAB, ...), sorted, excluding binsM/binsO."""
    dirs = []
    for name in sorted(listdir(out)):
        if (
            name.startswith("bins")
            and name not in ("binsM", "binsO")
            and os.path.isdir(os.path.join(out, name))
        ):
            dirs.append(name)
    return dirs


#: The stages that decide which candidate bins exist and how they are scored. A ``--resume`` whose
#: options for one of them changed starts the refinement again, as ``--force`` does, since the
#: candidate sets on disk were built or scored under the old ones.
EARLY_STAGES = ("candidate_pool", "refine", "checkm")


def stage_parameters(args, bin_sets: Sequence[str], gunc_db: str = "") -> Dict[str, Dict]:
    """The options each checkpointed stage's output depends on, for ``Checkpoint.todo``.

    Each stage includes the options of the stages before it, so a change re-runs everything
    downstream. The consolidator and the scorer are not here: a ``--resume`` that changes either
    is refused outright (`_check_resumed_consolidator`, `_check_resumed_scorer`).
    """
    inputs = {"bin_sets": [os.path.abspath(path) for path in bin_sets]}
    inputs.update(stage_options(args, "assembly"))
    pool = dict(inputs, **stage_options(args, "refine", "refine_combinations"))
    checkm = dict(pool, **stage_options(args, "checkm2_ttable", "score_everything"))
    selection = dict(
        checkm,
        **stage_options(
            args,
            "completeness",
            "contamination",
            "contamination_weight",
            "near_threshold_margins",
            "max_covered",
            "max_recall",
            "min_bin_length",
            "dereplicate",
            "consolidate",
            "dastool_score",
            "run_checkm",
        ),
    )
    return {
        "candidate_pool": pool,
        "refine": pool,
        "checkm": checkm,
        "consolidate": selection,
        "finalize": selection,
        "gunc": dict(selection, gunc_db=gunc_db),
    }


def reopen_finished_layout(out: str) -> List[str]:
    """Undo the end-of-run layout so the selection and finalize stages can run again.

    `finalize` moves the working bin sets and their scores into ``work_files`` and writes the final
    set under a name holding -c/-x. A ``--resume`` with new selection options re-runs those stages,
    which read the working sets from *out*, so they are moved back, and every final set is removed
    (one under the old thresholds would sit beside the new one, and the layout step refuses an
    existing one). Returns the names of the removed final sets.
    """
    work = os.path.join(out, "work_files")
    for name in listdir(work):
        if name.startswith("bins"):
            fs_replace_dir(os.path.join(work, name), os.path.join(out, name))
    removed = []
    for name in listdir(out):
        path = os.path.join(out, name)
        if is_refined_bins_dirname(name) and os.path.isdir(path):
            shutil.rmtree(path, ignore_errors=True)
            for suffix in (STATS_SUFFIX, CONTIGS_SUFFIX):
                if os.path.isfile(path + suffix):
                    os.remove(path + suffix)
            removed.append(name)
    return removed


def layout_was_interrupted(out: str) -> bool:
    """Whether finalize's layout began and did not finish: working sets moved, or a final set.

    Only meaningful while finalize is not marked done. Before the layout, no ``bins*`` set
    directory is in ``work_files`` (``--force`` and :func:`reopen_finished_layout` leave none
    there; DAS_Tool's ``bins*.dastool.tsv`` tables there are files) and there is no final set.
    """
    work = os.path.join(out, "work_files")
    if any(
        name.startswith("bins") and os.path.isdir(os.path.join(work, name))
        for name in listdir(work)
    ):
        return True
    return any(
        is_refined_bins_dirname(name) and os.path.isdir(os.path.join(out, name))
        for name in listdir(out)
    )


def remove_input_copies(out: str, folders: Sequence[Tuple[str, str]]) -> List[str]:
    """Remove the copies of the input sets that finalize writes under their own folder names.

    finalize writes a copy only if there is none, so one left half written by an interrupted run
    would be kept. An input that is itself in *out* is left alone. Returns the removed names.
    """
    removed = []
    for _label, src in folders:
        base = os.path.basename(strip_trailing_slash(src))
        copy = os.path.join(out, base)
        if os.path.realpath(copy) == os.path.realpath(src):
            continue
        if os.path.isdir(copy):
            shutil.rmtree(copy, ignore_errors=True)
            removed.append(base)
        for suffix in (STATS_SUFFIX, CONTIGS_SUFFIX):
            if os.path.isfile(copy + suffix):
                os.remove(copy + suffix)
    return removed


def main(argv: List[str]) -> int:
    args = _parse_args(argv)
    resolve_consolidator(args)
    settings = load_settings(args.config)
    resolve_threads(args, settings)
    resolve_memory_gb(args, settings)
    absolutize_paths(args)
    env = env_for("bin_refinement", settings)
    # CheckM2 cannot share an env with CheckM1, so it has its own, looked up separately. The
    # scorer's database is checked here too, before hours of work.
    checkm2_env = scorer_preflight(args, settings) if args.run_checkm else None
    if args.run_checkm:
        scorer_notes(args)
    if args.run_checkm and not args.checkm2 and args.checkm2_ttable:
        comm("--checkm2-ttable applies to CheckM2 only; CheckM1 runs without it.")
    # GUNC and DAS Tool are in this module's env, so the default GUNC step needs no extra install.
    gunc_env = env
    # An external consolidator needs the assembly; check before copying bins or running prodigal.
    # DAS Tool is installed with CheckM1, so its env needs no separate check.
    external = args.consolidator == "dastool"
    candidates = args.consolidator in CANDIDATE_CONSOLIDATORS
    refiner = args.consolidator == REFINER_CONSOLIDATOR
    external_env = env if external else None
    if external and not args.assembly:
        error(
            "--consolidator %s reads the assembly contigs, so it needs -a/--assembly.\n"
            "Pass the assembly the bins were made from. The built-in consolidators "
            "(--consolidator %s and --consolidator %s) use only the bins and do not need -a."
            % (args.consolidator, REFINER_CONSOLIDATOR, STRICT_CONSOLIDATOR)
        )
    if external and not args.consolidate:
        # Reported as a conflict instead of resolved by precedence.
        error(
            "--consolidator %s and --skip-consolidation cannot be used together: one picks a "
            "consolidator, the other turns consolidation off.\n"
            "Drop --skip-consolidation to run %s, or drop --consolidator to pick the best single "
            "bin set without mixing bins." % (args.consolidator, args.consolidator)
        )
    given = collect_bin_sets(args)
    if args.consolidator == MW1_CONSOLIDATOR and len(given) > MW1_MAX_BIN_SETS:
        error(
            "%d bin sets given, but --mw1-refinement takes at most %d.\n"
            "MetaWrap1's method refines and scores combinations of the bin sets with CheckM, so "
            "its cost grows quickly with more sets. The default consolidator (without "
            "--mw1-refinement) takes any number of bin sets. Or refine in groups: consolidate "
            "the first few, then consolidate that result with the rest."
            % (len(given), MW1_MAX_BIN_SETS)
        )
    bin_sets = drop_empty_bin_sets(given)
    if not bin_sets:
        rec = start_run("bin_refinement", args, env, settings, inputs=list(given))
        try:
            if not dry_run():
                final = write_empty_result(args.output, args.completeness, args.contamination)
                comm("0 bins -> %s" % final)
            announcement("BIN_REFINEMENT FINISHED WITH NO BINS")
        finally:
            finish_run(rec, args.output)
        return 0
    validate_inputs(
        "bin_refinement",
        [
            (
                lambda path, what: require_nonempty_dir(path, what, FASTA_EXTENSIONS),
                path,
                "bin set %s" % bin_set_label(i),
            )
            for i, path in enumerate(bin_sets)
        ]
        + ([(check_fasta, args.assembly, "assembly (-a)")] if external else []),
    )
    rec = start_run("bin_refinement", args, env, settings, inputs=list(bin_sets))

    ckpt = make_checkpoint(args.output)
    try:
        # Checked up front because GUNC runs last, after hours of CheckM.
        gunc_db = settings.db("GUNC_DB") if args.run_gunc else ""
        if args.run_gunc and not (gunc_db and os.path.exists(gunc_db)):
            # A dry run warns and keeps printing the plan; a real run stops.
            (warning if dry_run() else error)(
                "GUNC runs by default, but its database is not configured (GUNC_DB=%s). %s"
                % (gunc_db or "<not set>", _gunc.DB_HINT)
            )

        comp, cont = args.completeness, args.contamination
        folders = [(bin_set_label(i), src) for i, src in enumerate(bin_sets)]
        for _label, src in folders:
            if not os.path.isdir(src):
                error("%s is not a valid directory. Exiting." % src)
        params = stage_parameters(args, bin_sets, gunc_db)
        restart = (
            ckpt.resume
            and not dry_run()
            and any(ckpt.changed(stage, params[stage]) for stage in EARLY_STAGES)
        )
        if restart:
            warning(
                "the options that decide the candidate bins or their scores differ from the ones "
                "%s was started with, so the refinement starts again (as with --force). CheckM "
                "scores already computed are reused from the score cache." % args.output
            )
            for stage in EARLY_STAGES + ("consolidate", "finalize", "gunc"):
                ckpt.clear(stage)

        announcement("BEGIN PIPELINE!")
        out = args.output
        comm("setting up output folder and copying over bins...")
        # Only under --force, or a resume whose candidate options changed. --resume otherwise
        # reuses the existing output to skip completed steps; cleaning unconditionally deleted
        # out/bins* on every resume between "refine" and "finalize".
        if os.path.isdir(out) and (force() or restart):
            warning("%s already exists; removing the old bin sets from it." % out)
            # Remove every bins* working directory and sidecar file (including binsM and binsO), in
            # the output root and in work_files, where a finished run leaves them. Otherwise a rerun
            # with fewer inputs keeps a stale binsC and its binsC.stats.tsv, which the stats tables
            # and plots read.
            for parent in (out, os.path.join(out, "work_files")):
                for name in listdir(parent):
                    path = os.path.join(parent, name)
                    if not name.startswith("bins"):
                        continue
                    if holds_an_input(path, [src for _label, src in folders]):
                        warning("keeping %s: it is one of the bin sets being refined." % path)
                        continue
                    if os.path.isdir(path):
                        shutil.rmtree(path, ignore_errors=True)
                    else:
                        os.remove(path)
            # Remove the previous final set and its sidecars, matched by pattern because the name
            # includes the -c/-x thresholds. A leftover set is ambiguous, and copytree in the layout
            # step fails if the directory exists.
            for name in listdir(out):
                if is_refined_bins_dirname(name) and os.path.isdir(os.path.join(out, name)):
                    shutil.rmtree(os.path.join(out, name), ignore_errors=True)
                    for suffix in (STATS_SUFFIX, CONTIGS_SUFFIX):
                        sidecar = os.path.join(out, name + suffix)
                        if os.path.isfile(sidecar):
                            os.remove(sidecar)
            # Remove the copies of input sets under their input folder names. They are only written
            # if absent, so a rerun with changed inputs kept the old ones (a 188-bin MaxBin2 set was
            # shown beside results from the corrected 129-bin set).
            for _label, src in folders:
                base = os.path.basename(strip_trailing_slash(src))
                copy = os.path.join(out, base)
                # Skip if this is the input itself (-A can point inside the output directory).
                if os.path.realpath(copy) == os.path.realpath(src):
                    continue
                if os.path.isdir(copy):
                    shutil.rmtree(copy, ignore_errors=True)
                for suffix in (STATS_SUFFIX, CONTIGS_SUFFIX):
                    sidecar = copy + suffix
                    if os.path.isfile(sidecar):
                        os.remove(sidecar)
        ensure_dir(out)

        n_binnings = 0
        too_small: List[str] = []
        for dest, src in folders:
            if not os.path.isdir(src):
                error("%s is not a valid directory. Exiting." % src)
            kept = _copy_bins(src, os.path.join(out, dest))
            comm("there are %d bins in %s" % (kept, dest))
            if kept == 0 and not dry_run():
                # Every bin of this set is outside the sizes refinement accepts. That is a result
                # about the sample, as an empty set is, so the set is left out and the others are
                # refined; a small sample's MaxBin2 or CONCOCT set stopped the whole run here.
                warning(
                    "%s has no bin between %d kb and %d Mb, the sizes refinement accepts; refining "
                    "without it." % (src, MIN_SIZE // 1000, MAX_SIZE // 1000000)
                )
                too_small.append(dest)
                shutil.rmtree(os.path.join(out, dest), ignore_errors=True)
                continue
            n_binnings += 1
        if folders and len(too_small) == len(folders) and not dry_run():
            error(
                "No bin of any set is between %d kb and %d Mb, so there is nothing to refine."
                % (MIN_SIZE // 1000, MAX_SIZE // 1000000)
            )
        folders = [(dest, src) for dest, src in folders if dest not in too_small]
        comm("There are %d bin sets!" % n_binnings)

        # One CheckM score cache for the whole refinement: the hybrid sets overlap (32% identical
        # bins across the seven sets of a three-binner run). Kept under work_files for --resume.
        # One file per scorer, so a resume with the other scorer cannot reuse these scores.
        # Bins scored by earlier runs with the same scorer, version and database are reused from
        # the shared cache (metawrap2.scorecache), unless --no-score-cache.
        shared_scores = (
            open_score_cache(
                args,
                settings,
                scorer_name(args),
                ttable=args.checkm2_ttable if args.checkm2 else None,
                env=(checkm2_env or env) if args.checkm2 else env,
            )
            if args.run_checkm
            else None
        )
        # The file is checked against the scorer's version, database and translation table, so a
        # rerun of this output after any of them changed scores the bins again.
        score_cache = _checkm.BinScoreCache(
            os.path.join(out, "work_files", SCORE_CACHE % scorer_name(args)),
            shared=shared_scores,
            configuration=_scorecache.run_cache_configuration(
                settings.databases,
                scorer_name(args),
                args.checkm2_ttable if args.checkm2 else None,
                (checkm2_env or env) if args.checkm2 else env,
            ),
        )
        if score_cache.discarded:
            comm(score_cache.discarded)
        if args.run_checkm:
            _check_resumed_scorer(out, args, ckpt.resume)
        _check_resumed_consolidator(out, args, ckpt)

        # A resume after the final layout was written, with selection options (-c/-x,
        # --max-covered, --max-recall, --min-bin-length and the like) other than the ones it was
        # written with, or with no final set under this run's -c/-x: put the working sets back and
        # select again. The second case covers a run recorded before stages kept their options.
        final_set = os.path.join(out, refined_bins_dirname(comp, cont))
        if (
            ckpt.resume
            and not dry_run()
            and ckpt.finished("finalize")
            and (ckpt.changed("finalize", params["finalize"]) or not os.path.isdir(final_set))
        ):
            removed = reopen_finished_layout(out)
            comm(
                "selecting the final bins again: the selection options differ from the finished "
                "run's%s" % (" (removed %s)" % ", ".join(removed) if removed else "")
            )
            for stage in ("consolidate", "finalize", "gunc"):
                ckpt.clear(stage)
        elif (
            ckpt.resume
            and not dry_run()
            and not ckpt.finished("finalize")
            and layout_was_interrupted(out)
        ):
            # finalize moves the working sets into work_files before it writes the final set, the
            # input copies and the contig tables, and is marked done only after all of them. A run
            # stopped in between left out/binsO missing, so every later --resume stopped with
            # "Consolidation produced no bins".
            removed = reopen_finished_layout(out) + remove_input_copies(out, folders)
            comm(
                "laying out the final bins again: an earlier run stopped part way through "
                "it%s" % (" (removed %s)" % ", ".join(removed) if removed else "")
            )

        comm("Removing special characters from contig names...")
        rewritten = 0
        for dest, _src in folders:
            for f in listdir(os.path.join(out, dest)):
                if _fix_contig_naming(os.path.join(out, dest, f)):
                    rewritten += 1
        comm("normalised contig headers in %d bin file(s); the rest were already clean" % rewritten)

        if external:
            comm(
                "Skipping bin refinement: %s consolidates the input bin sets directly, without "
                "building combinations." % args.consolidator
            )
        elif candidates and n_binnings >= 2:
            if dry_run():
                comm("(dry run) would build the candidate pool from the %d bin sets" % n_binnings)
            elif ckpt.todo("candidate_pool", params=params["candidate_pool"]):
                announcement("BUILDING CANDIDATE BINS")
                _build_candidate_pool(out, [label for label, _src in folders])
                ckpt.done("candidate_pool")
            else:
                comm("skipping the candidate pool (already built; --resume)")
        elif args.refine and n_binnings >= 2:
            if ckpt.todo("refine", params=params["refine"]):
                announcement("BEGIN BIN REFINEMENT")
                plan = refinement_plan(
                    [label for label, _src in folders], combinations=args.refine_combinations
                )
                comm(
                    "%d bin folders give %d combination(s) to refine (%s). "
                    "Refining each of them."
                    % (
                        n_binnings,
                        len(plan),
                        ", ".join(
                            "+".join(lbl[len("bins") :] for lbl in inputs) for inputs, _dest in plan
                        ),
                    )
                )
                for inputs, dest in bar(
                    plan, desc="refining bin-set combinations", unit=" combo", total=len(plan)
                ):
                    _refine(out, env, inputs, dest)
                comm("Bin refinement finished successfully!")
                ckpt.done("refine")
            else:
                comm("skipping bin refinement (already done; --resume)")
        elif not args.refine:
            comm("Skipping bin refinement; continuing with the %d bin sets given." % n_binnings)
        else:
            comm("There is only one bin folder, so there is nothing to refine.")

        comm("renaming bin files to the .fa extension...")
        for name in _bin_set_dirs(out):
            _normalize_bin_extensions(os.path.join(out, name))

        comm("checking that every refined bin set contains bins...")
        for name in [] if dry_run() else _bin_set_dirs(out):
            if _count_bins(os.path.join(out, name)) == 0:
                comm("Removing bin set %s because it has 0 refined bins" % name)
                shutil.rmtree(os.path.join(out, name))

        # ── CheckM on all bin sets ──────────────────────────────────────────────────────────
        if external:
            # Not run: CheckM on every input set only serves the built-in consolidation, and an
            # external consolidator scores bins itself. It would add the module's largest cost.
            comm(
                "Skipping CheckM on the input bin sets: %s scores the bins itself. The "
                "consolidated set is scored with CheckM below, as with the built-in methods."
                % args.consolidator
            )
        elif args.run_checkm:
            if ckpt.todo("checkm", params=params["checkm"]):
                announcement("RUNNING CHECKM ON ALL SETS OF BINS")
                # CheckM on each of up to 7 independent bin sets, several at once when memory allows.
                sets = _bin_set_dirs(out) or ([d for d, _ in folders] if dry_run() else [])
                jobs = checkm_jobs(args, len(sets)) if sets else 1
                per_threads = max(1, args.threads // jobs)
                per_memory = max(1, args.memory // jobs)
                if jobs > 1:
                    comm(
                        "Scoring %d bin sets %d at a time, with %d thread(s) and %d GB each "
                        "(--checkm-jobs 1 scores them one at a time)"
                        % (len(sets), jobs, per_threads, per_memory)
                    )
                _score_bin_sets(
                    out,
                    sets,
                    args,
                    env,
                    checkm2_env,
                    score_cache,
                    jobs,
                    per_threads,
                    per_memory,
                )
                ckpt.done("checkm")
            else:
                comm("skipping CheckM on bin sets (already done; --resume)")
        else:
            comm("Skipping CheckM. Bins cannot be consolidated without CheckM scores.")

        # ── consolidate ─────────────────────────────────────────────────────────────────────
        best_bin_set: Optional[str] = None
        if external:
            if ckpt.todo("consolidate", params=params["consolidate"]):
                announcement("CONSOLIDATING ALL BIN SETS WITH " + args.consolidator.upper())
                _run_dastool(args, external_env, out, [label for label, _src in folders])
                ckpt.done("consolidate")
            else:
                comm("skipping %s consolidation (already done; --resume)" % args.consolidator)
            best_bin_set = "binsO"
        elif candidates and n_binnings >= 2:
            announcement(
                "CONSOLIDATING ALL BIN SETS FROM INTERSECTION, UNION AND DIFFERENCE CANDIDATES"
            )
            comm("selecting from the candidate pool with --consolidator %s" % args.consolidator)
            if dry_run() and refiner:
                comm(
                    "(dry run) would select candidates into binsO by score and sequence novelty, "
                    "at most %.0f%% of a candidate already covered"
                    % (100.0 * float(getattr(args, "max_covered", 0.20)))
                )
            elif dry_run():
                comm(
                    "(dry run) would select non-overlapping candidates into binsO by completeness "
                    "- %g * contamination" % args.contamination_weight
                )
            elif ckpt.todo("consolidate", params=params["consolidate"]):
                binsO = os.path.join(out, "binsO")
                # A crashed attempt leaves a partial binsO.
                shutil.rmtree(binsO, ignore_errors=True)
                _consolidate_candidates(
                    out,
                    comp,
                    cont,
                    args.contamination_weight,
                    getattr(args, "near_threshold_margins", (0.0, 0.0)),
                    refiner=refiner,
                    max_covered=float(getattr(args, "max_covered", 0.20)),
                    protect=bool(getattr(args, "max_recall", False)),
                    min_bin_length=int(getattr(args, "min_bin_length", REFINER_MIN_BIN_LENGTH)),
                )
                ckpt.done("consolidate")
            else:
                comm("skipping consolidation (already done; --resume)")
            best_bin_set = "binsO"
        elif args.consolidate and args.run_checkm:
            announcement("CONSOLIDATING ALL BIN SETS BY CHOOSING THE BEST VERSION OF EACH BIN")
            if n_binnings == 1:
                comm("There is only one original bin folder, so there is nothing to consolidate.")
                best_bin_set = "binsA"
            else:
                if ckpt.todo("consolidate", params=params["consolidate"]) and not dry_run():
                    comm("Consolidating %d original bin folders and the refined bins." % n_binnings)
                    binsM = os.path.join(out, "binsM")
                    # Clear binsM (and binsO below) left by a crashed consolidation on --resume.
                    shutil.rmtree(binsM, ignore_errors=True)
                    shutil.copytree(os.path.join(out, "binsA"), binsM)
                    shutil.copy(os.path.join(out, "binsA" + STATS_SUFFIX), binsM + STATS_SUFFIX)
                    for name in _bin_set_dirs(out):
                        if name == "binsA":
                            continue
                        stats = os.path.join(out, name + STATS_SUFFIX)
                        if not os.path.isfile(stats):
                            continue
                        comm("merging %s and binsM" % name)
                        tmp = os.path.join(out, "binsM1")
                        _refinement.consolidate(
                            binsM,
                            os.path.join(out, name),
                            binsM + STATS_SUFFIX,
                            stats,
                            tmp,
                            comp,
                            cont,
                        )
                        shutil.rmtree(binsM)
                        os.remove(binsM + STATS_SUFFIX)
                        os.replace(tmp, binsM)
                        os.replace(tmp + STATS_SUFFIX, binsM + STATS_SUFFIX)

                    binsO = os.path.join(out, "binsO")
                    # A crashed attempt leaves a partial binsO; dereplicate writes into it, so stale
                    # bins would reach the final set, and the "keep" move would fail. Cleared once
                    # for all three modes.
                    shutil.rmtree(binsO, ignore_errors=True)
                    if args.dereplicate == "keep":
                        comm("Skipping dereplication of contigs between bins (--keep-ambiguous)")
                        os.replace(binsM, binsO)
                        os.replace(binsM + STATS_SUFFIX, binsO + STATS_SUFFIX)
                    elif args.dereplicate == "partial":
                        comm(
                            "Finding contigs in more than one bin and keeping each only in "
                            "the best bin..."
                        )
                        _refinement.dereplicate(binsM + STATS_SUFFIX, binsM, binsO, mode="best")
                        shutil.copy(binsM + STATS_SUFFIX, binsO + STATS_SUFFIX)
                    elif args.dereplicate == "remove":
                        comm(
                            "Finding contigs in more than one bin and removing them from all "
                            "bins..."
                        )
                        _refinement.dereplicate(binsM + STATS_SUFFIX, binsM, binsO, mode="remove")
                        shutil.copy(binsM + STATS_SUFFIX, binsO + STATS_SUFFIX)
                    ckpt.done("consolidate")
                elif dry_run():
                    comm(
                        "(dry run) would consolidate the bin sets into binsM, then "
                        "dereplicate contigs into binsO"
                    )
                else:
                    comm("skipping bin consolidation (already done; --resume)")
                best_bin_set = "binsO"
        elif not args.consolidate:
            comm("Skipping bin consolidation; picking the best bin set without mixing bins.")
            if not args.run_checkm:
                comm("CheckM was not run, so the best bin set cannot be chosen; using binsA.")
                best_bin_set = "binsA"
            else:
                best, max_good = None, -1
                for name in _bin_set_dirs(out):
                    n = len(good_bins(os.path.join(out, name + STATS_SUFFIX), comp, cont))
                    comm("%d 'good' bins found in %s" % (n, name))
                    if n > max_good:
                        max_good, best = n, name
                best_bin_set = best
                comm("the best bin set (most good bins) is %s" % best_bin_set)
        else:
            best_bin_set = "binsA"
        comm("The best non-reassembled versions of the bins are in %s" % best_bin_set)

        # ── finalize: re-QC the consolidated set and lay out the final outputs ───────────────
        if ckpt.todo("finalize", params=params["finalize"]) and not dry_run():
            # With the built-in consolidation, --keep-ambiguous skips the re-score because binsO is
            # binsM unchanged and already scored. An external consolidator's output has not been
            # scored, so it is always re-scored. The default's bins are scored candidates, so its
            # re-score comes from the score cache and runs no CheckM.
            rescore = args.run_checkm and best_bin_set == "binsO"
            if rescore and args.consolidator == MW1_CONSOLIDATOR and args.dereplicate == "keep":
                rescore = False
            if rescore:
                binsO = os.path.join(out, "binsO")
                if _checkm.count_bins(binsO) == 0:
                    if refiner:
                        error(
                            "Consolidation produced no bins: no candidate offered enough novel "
                            "sequence, or none cleared the limits on the chosen set (at least "
                            "%d bp and at most %g%% contamination).\n"
                            "The per-bin-set scores are in %s/bins*.stats. --min-bin-length "
                            "lowers the length floor, which is the limit a cohort of genuinely "
                            "small genomes hits first."
                            % (
                                int(getattr(args, "min_bin_length", REFINER_MIN_BIN_LENGTH)),
                                refiner_contamination_limit(cont),
                                out,
                            )
                        )
                    # The gated methods take -c/-x as a gate, so nothing meeting them is an
                    # answer, not a failure: a cohort sample with no genome at 90/5 must not stop
                    # the study. The final set is written empty and the run succeeds.
                    warning(
                        "No bin from any bin set met the quality thresholds of >=%s%% "
                        "completeness and <=%s%% contamination; writing an empty final bin set.\n"
                        "The per-bin-set scores are in %s/bins*.stats. Check the best "
                        "completeness there, and re-run with a lower -c (or a higher "
                        "-x) if that suits your analysis. If even the best completeness "
                        "is very low, the assembly or coverage is usually too thin to "
                        "recover genomes." % (comp, cont, out)
                    )
                    final = write_empty_result(out, comp, cont)
                    comm("0 bins -> %s" % final)
                    ckpt.done("finalize")
                    announcement("BIN_REFINEMENT FINISHED WITH NO BINS")
                    return 0
                comm("Re-running CheckM on binsO bins")
                stats = _checkm.run_checkm_cached(
                    binsO,
                    cache=score_cache,
                    prefilter=not args.score_everything,
                    say=comm,
                    threads=args.threads,
                    mem_gb=args.memory,
                    env=env,
                    reduced_tree=not args.full_tree,
                    checkm2=args.checkm2,
                    checkm2_env=checkm2_env,
                    ttable=args.checkm2_ttable,
                )
                comm("Removing bins below the quality thresholds...")
                _margins = getattr(args, "near_threshold_margins", (0.0, 0.0))
                _tiers = _tier_map(out) if any(_margins) else {}
                if refiner:
                    # The cleanup follows the method: under the refiner -c was never a gate, so
                    # re-applying it here would undo the selection at the last step.
                    good = set(good_bins_refiner(stats, cont, REFINER_CONTAMINATION_CEILING))
                elif _tiers:
                    good = set(good_bins_tiered(stats, comp, cont, _margins, _tiers))
                else:
                    good = set(good_bins(stats, comp, cont))
                for f in list(os.listdir(binsO)):
                    if f.endswith(BIN_EXTENSION) and os.path.splitext(f)[0] not in good:
                        print(
                            "Removing %s: it is below the quality thresholds after "
                            "contig dereplication" % os.path.splitext(f)[0]
                        )
                        os.remove(os.path.join(binsO, f))
                # rewrite stats to keep only the good bins
                with open(stats) as fh:
                    lines = fh.readlines()
                with open(stats, "w") as fh:
                    fh.write(lines[0])
                    for line in lines[1:]:
                        cut = line.rstrip("\n").split("\t")
                        # The same tier-aware decision as the removal above, reused rather than
                        # recomputed, so the stats file and the bin directory cannot disagree
                        # about which bins survived.
                        if len(cut) >= 3 and cut[0] in good:
                            fh.write(line)
                comm(
                    "Bin quality re-scored after contig dereplication: %d bins pass the "
                    "thresholds." % len(good)
                )

            if args.run_checkm:
                comm("making completion and contamination ranking plots of final outputs")
                # Runs with cwd=out (the plot is written to the working directory), so paths must
                # be absolute; a relative -o resolved to out/out/binsA.stats.
                stats_files = quoted_words(
                    sorted(
                        os.path.abspath(os.path.join(out, f))
                        for f in os.listdir(out)
                        if f.endswith(STATS_SUFFIX)
                    )
                )
                ensure_dir(os.path.join(out, "figures"))
                run(
                    fill_command(
                        PLOT_BINNING, comp="%g" % comp, cont="%g" % cont, stats=stats_files
                    ),
                    env=None,
                    tool="plot_binning_results",
                    cwd=out,
                )
                png = os.path.join(out, "binning_results.png")
                if os.path.isfile(png):
                    os.replace(png, os.path.join(out, "figures", "binning_results.png"))

            # ── move intermediate files aside and lay out the final outputs ──────────────────
            announcement("MOVING OVER TEMPORARY FILES")
            if n_binnings != 1:
                work = os.path.join(out, "work_files")
                ensure_dir(work)
                # Every working bin set and sidecar, by prefix (a fixed name list missed binsD/binsE
                # with more than three inputs).
                for f in list(os.listdir(out)):
                    if f.startswith("bins"):
                        # The destination exists if this folder was refined before; a plain move
                        # raised FileExistsError at the end of the run.
                        fs_replace_dir(os.path.join(out, f), os.path.join(work, f))

            final = os.path.join(out, refined_bins_dirname(comp, cont))
            if best_bin_set is None:
                # Every branch above sets this; checked for the type checker and future branches.
                error("internal error: no best bin set was chosen")
            best_dir = (
                os.path.join(out, "work_files", best_bin_set)
                if n_binnings != 1
                else os.path.join(out, best_bin_set)
            )
            if os.path.isdir(best_dir):
                # With two or more sets, consolidation already applied the thresholds. With one set
                # they are applied here; previously this folder received every input bin.
                single_set_stats = best_dir + STATS_SUFFIX
                if n_binnings == 1 and args.run_checkm and os.path.isfile(single_set_stats):
                    if refiner:
                        # The candidate-pool branches need two sets, so one set falls through to
                        # this gate even under a method that does not use -c as a gate on two or
                        # more sets. Said out loud because it makes the per-sample bin counts of a
                        # cohort incomparable where one sample's binners produced only one set.
                        warning(
                            "only one bin set, so there is nothing to consolidate and the final "
                            "set is cut at -c %g/-x %g. With two or more sets --consolidator %s "
                            "does not gate on -c, so counts from this sample and from a "
                            "multi-set sample are not comparable." % (comp, cont, args.consolidator)
                        )
                    kept = _refinement.select_passing(best_dir, single_set_stats, final, comp, cont)
                    comm(
                        "%d of the %d bins pass %d%% completeness and %d%% contamination"
                        % (kept, len(fasta_files(best_dir)), int(comp), int(cont))
                    )
                else:
                    shutil.copytree(best_dir, final)
                    if os.path.isfile(single_set_stats):
                        shutil.copy(single_set_stats, final + STATS_SUFFIX)

            # restore the original input bin sets under their input folder names
            for dest, src in folders:
                base = os.path.basename(strip_trailing_slash(src))
                src_dir = (
                    os.path.join(out, "work_files", dest)
                    if n_binnings != 1
                    else os.path.join(out, dest)
                )
                if os.path.isdir(src_dir) and not os.path.exists(os.path.join(out, base)):
                    shutil.copytree(src_dir, os.path.join(out, base))
                    if os.path.isfile(src_dir + STATS_SUFFIX):
                        shutil.copy(src_dir + STATS_SUFFIX, os.path.join(out, base + STATS_SUFFIX))

            if args.run_checkm:
                comm("making contig membership files (for Anvio and other applications)")
                for name in os.listdir(out):
                    d = os.path.join(out, name)
                    if name.endswith("_bins") and os.path.isdir(d):
                        write_contig_table(d, d + CONTIGS_SUFFIX)
            ckpt.done("finalize")
        elif dry_run():
            if args.run_checkm:
                ensure_dir(os.path.join(out, "figures"))
                run(
                    fill_command(
                        PLOT_BINNING,
                        comp="%g" % comp,
                        cont="%g" % cont,
                        stats=os.path.join(out, "<bin-set>.stats"),
                    ),
                    env=None,
                    tool="plot_binning_results",
                    cwd=out,
                )
            comm("(dry run) would lay out the final bins in %s" % refined_bins_dirname(comp, cont))
        else:
            comm("skipping final output layout (already done; --resume)")

        # ── GUNC: chimerism, which CheckM's marker genes do not detect ──────────────────────
        # A separate checkpoint from "finalize", so a resumed run can add GUNC without redoing the
        # layout. Chimeric bins are annotated and reported, not removed.
        final_bins = os.path.join(out, refined_bins_dirname(comp, cont))
        if args.run_gunc and ckpt.todo("gunc", params=params["gunc"]):
            announcement("ASSESSING THE FINAL BINS FOR CHIMERISM WITH GUNC")
            if dry_run():
                # A placeholder so the printed command shows where the database goes.
                _gunc.run_gunc(
                    final_bins,
                    threads=args.threads,
                    db=gunc_db or "<GUNC_DB>",
                    env=gunc_env,
                    out_dir=os.path.join(out, "work_files", "gunc"),
                )
            elif _checkm.count_bins(final_bins) == 0:
                comm("no final bins to assess; skipping GUNC")
                ckpt.done("gunc")
            else:
                report = _gunc.run_gunc(
                    final_bins,
                    threads=args.threads,
                    db=gunc_db,
                    env=gunc_env,
                    out_dir=os.path.join(out, "work_files", "gunc"),
                )
                verdicts = _gunc.parse_report(str(report))
                chimeric = _gunc.chimeric(verdicts)
                n = _gunc.annotate_stats(final_bins + STATS_SUFFIX, verdicts)
                comm(
                    "GUNC scored %d bins; %d annotated in %s"
                    % (len(verdicts), n, os.path.basename(final_bins) + STATS_SUFFIX)
                )
                if chimeric:
                    warning(
                        "GUNC calls %d of %d final bins chimeric (clade separation score above "
                        "%s): %s\nThey are kept, with gunc_pass=no in the stats table. A bin that "
                        "spans two genomes can still score as complete and clean in CheckM."
                        % (len(chimeric), len(verdicts), _gunc.CSS_THRESHOLD, ", ".join(chimeric))
                    )
                else:
                    comm("GUNC found no chimeric bins among the final %d" % len(verdicts))
                ckpt.done("gunc")
        elif args.run_gunc:
            comm("skipping GUNC (already done; --resume)")

        # ── MIMAG tiers for the final bin set ───────────────────────────────────────────────
        # Tagged here, not in checkm.run_checkm, so only the final set gets tiers and not the
        # candidate hybrid sets.
        #
        # Refinement runs before annotate, so no 16S search has been done. Bins passing 90/5 are
        # tagged high_quality_unverified_rrna (completeness passed, rRNA not measured) instead of
        # "medium". Re-running after `annotate --bakta` resolves them.
        if not dry_run() and os.path.isdir(final_bins):
            stats_path = final_bins + STATS_SUFFIX
            assessments = _checkm.tag_mimag(stats_path)
            if assessments:
                comm(_mimag.summarise(assessments))
                counts = _mimag.tally(assessments)
                if counts[_mimag.MimagTag.HIGH_UNVERIFIED]:
                    comm(_mimag.NO_EVIDENCE_HINT)

        # ── complete circular: one circular contig that passes 90/5 (and GUNC) ──────────────
        # Only for a long-read assembly, whose `assembly` run wrote the circularity table beside
        # the assembly given with -a. After GUNC, whose verdict the tier reads.
        table = _circular.table_beside(args.assembly)
        if not dry_run() and table and os.path.isdir(final_bins):
            n = _circular.annotate_stats(
                final_bins + STATS_SUFFIX, final_bins, _circular.read_table(table)
            )
            comm(
                "%d bin(s) are complete circular (one contig the assembler called circular, "
                "near-complete%s); column %s in %s"
                % (
                    n,
                    " and passing GUNC" if args.run_gunc else "",
                    _circular.STATS_COLUMNS[1],
                    os.path.basename(final_bins) + STATS_SUFFIX,
                )
            )

        # ── which tier each delivered bin came from ─────────────────────────────────────────
        # Only with a margin: a run without one delivers the requested tier and nothing else, and
        # a column that reads "requested" in every row would be noise. Written last, so the
        # column order is stable no matter which of the steps above ran.
        if not dry_run() and os.path.isdir(final_bins):
            _final_margins = getattr(args, "near_threshold_margins", (0.0, 0.0))
            if any(_final_margins):
                _final_tiers = _tier_map(out)
                n = annotate_tier(final_bins + STATS_SUFFIX, _final_tiers)
                near = count_tier(final_bins + STATS_SUFFIX, NEAR_THRESHOLD_TIER)
                comm(
                    "tiered %d bins in %s: %d near_threshold, %d requested"
                    % (n, os.path.basename(final_bins) + STATS_SUFFIX, near, n - near)
                )

        # Recovery and chimerism caveats for the final set (see metawrap2.recovery).
        if not dry_run() and args.assembly and os.path.isdir(final_bins):
            recovery = _recovery.measure(args.assembly, final_bins)
            table = os.path.join(args.output, "recovery" + TSV_SUFFIX)
            with open(table, "w", newline="") as fh:
                writer = csv.DictWriter(
                    fh,
                    fieldnames=_recovery.RECOVERY_COLUMNS,
                    delimiter="\t",
                    lineterminator="\n",
                )
                writer.writeheader()
                writer.writerow(_recovery.recovery_row(recovery))
            comm(recovery.describe())
            comm(_recovery.UNBINNED_CAVEAT)
            comm("-> %s" % table)
        comm(_recovery.CHIMERISM_CAVEAT)

        announcement("BIN_REFINEMENT PIPELINE FINISHED SUCCESSFULLY!")
    finally:
        finish_run(rec, args.output)
    return 0


if __name__ == "__main__":
    import sys

    sys.exit(main(sys.argv[1:]))
