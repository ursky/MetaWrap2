"""MetaWrap2 assembly module: produce a metagenomic assembly from paired-end reads.

Assembles QC'd paired-end reads with MEGAHIT and/or metaSPAdes. When both are selected the
reads are first assembled with metaSPAdes, the reads that do not map back to the long
scaffolds are pulled out, and those leftovers are assembled with MEGAHIT (which does better
on low-coverage data); the two assemblies are then combined, sorted, and short contigs are
removed. The final assembly is QC'd with QUAST.

The hybrid path's remapping step only reads whether each read mapped, so the aligner acts as a
filter. `--aligner` picks it from the registry `binning` and `blobology` use
(`metawrap2.aligners`). The default here is bwa, not the registry's minimap2; see
`HYBRID_ALIGNER`.

`--filter-reads` thins the pair before assembling it, with the filter in
:mod:`metawrap2.readfilter`. It is off by default here and the assemblers are the only consumers of
the filtered pair; `metawrap2 filter_reads` runs the same filter on its own reads.

Long reads (`-L`) are assembled with metaFlye by default, or with metaMDBG or myloasm
(`--long-read-assembler`). Each one's contigs are renamed to the assembler's own identifier and
filtered like the short-read paths into `final_assembly.fasta`, and the assembler's circularity
calls go to `contig_circularity.tsv` beside it (:mod:`metawrap2.circular`).

`--keep-graph` puts each assembler's assembly graph at a fixed, named path in the output
directory, for plasmid-aware or graph-aware binners. Without it the graphs stay inside the
assemblers' own directories under different names, and MEGAHIT writes none. It is off by default
and deletes nothing.

Commands are in the COMMANDS block below and tunable values in the CONSTANTS block.

Author: Gherman Uritskiy.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
from typing import Dict, List, Optional

from .. import circular as _circular
from .. import cleanup as _cleanup
from .. import limits as _limits
from .. import longreads as _long
from .. import readfilter as _readfilter
from .. import toolprogress
from ..aligners import ALIGNERS, INDEX_SUFFIXES, index_path, with_index_batch
from ..cliformat import make_parser
from ..config import MODULE_ENVS, load_settings
from ..constants import TSV_SUFFIX
from ..io.seqio import iter_fasta
from ..limits import human
from ..pyrun import PY
from ..scripts import fix_megahit_contig_naming, rm_short_contigs, sort_contigs
from ._common import (
    Raw,
    absolutize_paths,
    announcement,
    check_disk_space,
    check_fastq,
    comm,
    dry_run,
    ensure_dir,
    env_for,
    error,
    expect_file,
    expect_produced,
    fill_command,
    finish_run,
    force,
    fs_move,
    listdir,
    make_checkpoint,
    memory_arg,
    optional_env_for,
    output_existed,
    quoted_words,
    require_file,
    resolve_memory_gb,
    resolve_threads,
    run,
    scratch_dir,
    start_run,
    threads_arg,
    validate_inputs,
    warning,
)

CONDA_ENV = MODULE_ENVS["assembly"]

# ─── COMMANDS (edit flags here) ──────────────────────────────────────────────────────────
METASPADES = "metaspades.py --tmp-dir {tmp} -t {threads} -m {mem} -o {out} -1 {r1} -2 {r2}"
METASPADES_RESTART = (
    "metaspades.py -o {out} --restart-from last -t {threads} -m {mem} --tmp-dir {tmp}"
)
# The aligner streams into the FASTQ conversion, so the alignment is never written to disk.
# pipefail is required because the converter exits 0 on a truncated stream: an aligner that ran out
# of memory would otherwise leave a short FASTQ for the hybrid assembly. PY is the host interpreter
# by absolute path, which resolves even though the left side of the pipe runs in the conda env.
#
# {align} comes from metawrap2.aligners, shared by every module that maps reads to an assembly.
EXTRACT_UNMAPPED = (
    "set -o pipefail; {align}"
    " | " + PY + " -m metawrap2.scripts.sam_to_fastq --unmapped - > {fastq}"
)
#: Where the filtered pair is written, under the output directory. The filtered reads are for the
#: assembler only: `coverage` must still align the raw reads, because thinning flattens the depth
#: signal a binner separates genomes by, so this module rewrites the reads it hands the assemblers
#: and leaves the paths it recorded for the run untouched. The command, the options and the
#: environment are in :mod:`metawrap2.readfilter`, shared with the `filter_reads` module.
FILTERED_READS_DIR = "filtered_reads"
MEGAHIT_LEFTOVERS = "megahit -r {reads} -o {out} -t {threads} -m {mem} --tmp-dir {tmp}"
MEGAHIT_PAIRED = "megahit -1 {r1} -2 {r2} -o {out} --tmp-dir {tmp} -t {threads} -m {mem}"
#: ``--continue`` resumes from MEGAHIT's own checkpoints, and is added only when the output
#: directory can actually be resumed (:func:`megahit_resumable`). It used to be unconditional,
#: which makes one interrupted attempt a permanent failure: MEGAHIT in continue mode skips the
#: steps ``checkpoints.txt`` logs as done and reads their files back from its temporary
#: directory, so when those files are gone it exits in seconds with ``Cannot open ...``, and every
#: later attempt on that directory repeats it. The mechanism is MEGAHIT's own and is what the
#: guard is for. Before 2.1.13 the guard looked for an ``opts.txt`` and read the checkpoint
#: numbers as k values; MEGAHIT 1.2.9 writes ``options.json`` and numbers its steps 0, 1, 2, ...,
#: so no directory ever counted as resumable and every interrupted MEGAHIT started over.
#:
#: A benchmark that lost a day to repeated assembly failures first reported this as the cause and
#: then withdrew it: bypassing MetaWrap2 and calling MEGAHIT directly failed the same way, so
#: their failure was something else. The conditional flag stands on its own terms rather than on
#: that report, and is strictly safer than passing it blind.
MEGAHIT_CONTINUE = " --continue"
# MEGAHIT writes no graph: the de Bruijn graph exists only as the per-k contigs in
# intermediate_contigs/, which MEGAHIT's toolkit converts to FASTG. On an oral sample (117 MB
# final.contigs.fa), k141.contigs.fa converted to a 235 MB fastg in 1.8 s on one core, so it is done
# on demand (--keep-graph).
#
# The graph is written to stdout, so this command uses stdout_path rather than -o.
MEGAHIT_CONTIG2FASTG = "megahit_toolkit contig2fastg {k} {contigs}"
QUAST = "quast -t {threads} -o {out} -m {quast_min} {assembly}"
# ─── CONSTANTS ───────────────────────────────────────────────────────────────────────────
MIN_CONTIG_LEN = 1000  # -l default; contigs shorter than this are dropped
METASPADES_KEEP_LEN = 1500  # floor for the scaffolds the leftover reads are remapped against
QUAST_MIN_CONTIG = 500  # QUAST -m; ignore contigs shorter than this in the report
MEGAHIT_MEM_BYTES = 1_000_000_000  # MEGAHIT -m takes bytes, so memory_gb * this
# --aligner default. Differs from aligners.DEFAULT_ALIGNER (minimap2) because this stage reads only
# the unmapped bit, and the reads that carry it are what MEGAHIT assembles. For binning depth,
# minimap2 and bwa agree closely (Spearman 0.984).
#
# Measured on the 273k-scaffold metaSPAdes assembly from the `assembler` benchmark arm, filtered to
# METASPADES_KEEP_LEN, with the 3-sample co-assembly reads it was built from:
#
#   bwa       5.45 CPU-hours, 4.5 GB peak, recruits 2,867,680 reads as unassembled
#   minimap2  0.62 CPU-hours, 1.7 GB peak, recruits 4,113,486 - 44% more
#
# minimap2 calls 1,249,798 reads unmapped that bwa placed on a scaffold; bwa calls 3,992 unmapped
# that minimap2 placed (Jaccard 0.695). minimap2's `sr` preset is less sensitive on a fragmented
# assembly, so MEGAHIT reassembles sequence metaSPAdes already assembled and _format_assembly keeps
# both copies. `--aligner minimap2` is available for the 8.8x lower cost.
HYBRID_ALIGNER = "bwa"
# metaFlye for long reads. --meta changes Flye's repeat-resolution and coverage assumptions, which
# by default expect one genome at even coverage.
#
# The platform flag comes from metawrap2.longreads, which maps platform names for Flye, minimap2
# and SemiBin2.
#
# --keep-haplotypes is not passed: it keeps strain variants as separate contigs, which binning puts
# in the same bin and CheckM2 counts as contamination.
FLYE = "flye {flag} {reads} --meta --out-dir {out} --threads {threads}"
# metaMDBG and myloasm, `--long-read-assembler metamdbg|myloasm`. Both take several read files as
# one dataset, and the platform flag again comes from metawrap2.longreads. Neither is given a
# memory ceiling; neither has an option for one.
METAMDBG = "metaMDBG asm {flag} {reads} --out-dir {out} --threads {threads}"
MYLOASM = "myloasm {reads} {flag} -o {out} -t {threads}"
# metaMDBG writes no graph during `asm`; `metaMDBG gfa` builds one afterwards from its tmp/
# directory, at one of the k values it kept (`--k 0` lists them). The largest is the resolution
# the contigs were built at, as with MEGAHIT's largest k.
METAMDBG_GFA = "metaMDBG gfa --assembly-dir {out} --k {k} --threads {threads}"
# Flye's default of one polishing round is kept, so the FLYE template passes no --iterations.
# A constant naming the number used to sit here as if it were a knob, and nothing read it.
# --keep-graph: the graph each assembler writes, and the name it is kept under.
#
# From metaSPAdes, assembly_graph_with_scaffolds.gfa: GFA with scaffold paths is what graph-aware
# binners (PlasMAAG, GraphMB) read, and it is smaller (121 MB against 231 MB for
# assembly_graph.fastg, on a gut co-assembly with a 54 MB final_assembly.fasta). metaFlye's
# assembly_graph.gfa was 2.3 MB for a 2.3 MB assembly; its assembly_graph.gv is a 21 KB Graphviz
# rendering that no binner reads, so it is not kept.
#
# Names are per assembler because `-L` with `-1/-2` runs two assemblers in one output directory,
# and metaSPAdes and metaFlye both name their graph assembly_graph.gfa.
SPADES_GRAPH = "assembly_graph_with_scaffolds.gfa"
FLYE_GRAPH = "assembly_graph.gfa"
# myloasm's final graph has one segment per contig in assembly_primary.fa, under the same u<n>ctg
# names final_assembly.fasta uses. metaMDBG's graph has unitig segments (utg<n>); the
# assemblyGraph_k<k>_contigPath.tsv beside it maps each contig to its unitigs.
MYLOASM_GRAPH = "final_contig_graph.gfa"
#: ``tmp/pass_k<k>/assembly_graph.gfa``: the k values metaMDBG can build a GFA for.
METAMDBG_PASS_DIR = re.compile(r"^pass_k(\d+)$")
METAMDBG_TMP = "tmp"
MEGAHIT_INTERMEDIATES = "intermediate_contigs"
KEPT_GRAPHS: Dict[str, str] = {
    "megahit": "assembly_graph.megahit.fastg",
    "metaspades": "assembly_graph.metaspades.gfa",
    "flye": "assembly_graph.flye.gfa",
    "metamdbg": "assembly_graph.metamdbg.gfa",
    "myloasm": "assembly_graph.myloasm.gfa",
}
#: ``k<k>.contigs.fa`` in MEGAHIT's intermediates, the files the FASTG is built from.
MEGAHIT_K_CONTIGS = re.compile(r"^k(\d+)\.contigs\.fa$")
# --cleanup: what an assembly leaves behind that nothing reads once final_assembly.fasta exists.
#
# metaSPAdes keeps `corrected/` (its error-corrected copy of the input reads) and one working
# directory per k after a successful run; `before_rr.fasta` is the assembly before repeat
# resolution and `long_scaffolds.fasta` the filtered reference the hybrid path remaps against.
# MEGAHIT keeps `intermediate_contigs/`, the per-k contigs its final assembly came from. metaFlye
# keeps its numbered stage directories, myloasm its numbered stage directories and binary_temp/,
# metaMDBG its tmp/ (which `metaMDBG gfa` reads, as contig2fastg reads MEGAHIT's intermediates). The
# hybrid path writes the reads metaSPAdes could not place
# as an uncompressed FASTQ, and --filter-reads writes the thinned pair the assemblers read.
#
# Left alone: final_assembly.fasta, each assembler's own assembly (scaffolds.fasta,
# final.contigs.fa, flye's assembly.fasta), the assembly graphs (so --resume --keep-graph can still
# take them), the QUAST report and every log.
SPADES_SPENT_DIRS = ("corrected", "tmp", "misc")
SPADES_SPENT_FILES = ("long_scaffolds.fasta", "before_rr.fasta", "unused_by_metaspades.fastq")
#: metaSPAdes' per-k working directories, ``K21``/``K33``/``K55``.
SPADES_K_DIR = re.compile(r"^K\d+$")
#: metaFlye's numbered stage directories, ``00-assembly`` through ``40-polishing``.
FLYE_STAGE_DIR = re.compile(r"^\d\d-")
#: myloasm's stage directories, ``0-cleaning_and_unitigs`` through ``3-mapping``.
MYLOASM_STAGE_DIR = re.compile(r"^\d-")
MYLOASM_SPENT_DIRS = ("binary_temp",)
# ───────────────────────────────────────────────────────────────────────────────────────────


def _parse_args(argv: List[str]) -> argparse.Namespace:
    p = make_parser(
        prog="metawrap2 assembly",
        usage="metawrap2 assembly [options] -1 reads_1.fastq -2 reads_2.fastq -o output_dir",
        description="Assemble paired-end reads with MEGAHIT and/or metaSPAdes (.gz accepted).",
    )
    # Optional: a long-read assembly has no short reads.
    p.add_argument("-1", dest="reads_1", help="forward fastq reads (short-read assembly)")
    p.add_argument("-2", dest="reads_2", help="reverse fastq reads (short-read assembly)")
    p.add_argument(
        "-L",
        "--long-reads",
        nargs="+",
        metavar="FILE",
        help="long-read fastq/fasta (gzip accepted), assembled with metaFlye unless "
        "--long-read-assembler says otherwise. Several files are assembled together as one "
        "dataset (a co-assembly); there is no need to concatenate them",
    )
    p.add_argument(
        "--long-read-assembler",
        choices=sorted(_long.ASSEMBLERS),
        default=None,
        help="assembler for -L reads (default %s). metamdbg and myloasm take pacbio-hifi and "
        "ont-hq reads only, and run in the opt-in env from `metawrap2 install-env longasm`. "
        "Neither has been benchmarked against metaFlye in MetaWrap2" % _long.DEFAULT_ASSEMBLER,
    )
    p.add_argument(
        "--read-type",
        choices=sorted(_long.READ_TYPES),
        default=_long.DEFAULT_READ_TYPE,
        help="long-read platform (default: %(default)s). It sets the assembler's error model and "
        "the minimap2 preset used downstream; the run checks the read lengths against it",
    )
    p.add_argument("-o", "--output", required=True, help="output directory")
    memory_arg(p)
    threads_arg(p)
    p.add_argument(
        "-l",
        "--min-len",
        type=int,
        default=MIN_CONTIG_LEN,
        help="minimum length of assembled contigs (default 1000)",
    )
    p.add_argument("--megahit", action="store_true", help="assemble with MEGAHIT (default)")
    p.add_argument(
        "--megahit-args",
        metavar="'ARGS'",
        help="extra arguments appended to every MEGAHIT command line, for a flag this module does "
        "not expose (for example --megahit-args '--no-local --min-count 3'). Recorded with the "
        "run, since the result depends on it, and refused when it sets an argument MetaWrap2 sets "
        "itself",
    )
    p.add_argument(
        "--metaspades-args",
        metavar="'ARGS'",
        help="the same for metaSPAdes (for example --metaspades-args '--only-assembler')",
    )
    p.add_argument(
        "--metaspades",
        action="store_true",
        help="assemble with metaSPAdes: longer contigs, but measured at 3x the CPU-hours and "
        "~140 GB peak memory on a 3-sample co-assembly (with --megahit too, runs the hybrid "
        "pipeline)",
    )
    p.add_argument(
        "--aligner",
        choices=sorted(ALIGNERS),
        default=HYBRID_ALIGNER,
        help="aligner used to find the reads metaSPAdes could not place, in the hybrid "
        "(--megahit --metaspades) path only (default %s)" % HYBRID_ALIGNER,
    )
    p.add_argument(
        "--keep-graph",
        action="store_true",
        help="keep each assembler's assembly graph as a named file in the output directory, for "
        "tools that need a graph (plasmid-aware and graph-aware binners, Hi-C placement). "
        "metaSPAdes', metaFlye's and myloasm's GFA files are hard-linked and use no extra disk "
        "(121 MB and 2.3 MB measured for the first two). metaMDBG's is built with `metaMDBG gfa` "
        "at the largest k it kept. MEGAHIT writes no graph, so one is built with megahit_toolkit "
        "contig2fastg from MEGAHIT's intermediate_contigs: 235 MB and 2 seconds of one core for a "
        "117 MB assembly. Off by default. Nothing is deleted either way, and --resume "
        "--keep-graph adds the graph to a finished assembly",
    )
    p.add_argument(
        "--filter-reads",
        dest="filter_reads",
        action="store_true",
        help="thin reads whose k-mers the group already covers before assembling, with mw2norm "
        "(`metawrap2 install-env norm` builds it; `metawrap2 filter_reads` runs the same filter on "
        "its own). The assemblers see the filtered reads and nothing else does, so a later "
        "`coverage` aligns the raw reads and the binners keep the depth signal thinning would "
        "flatten. On six cohorts it removed 59%% to 80%% of read pairs, cut peak assembly memory "
        "by 54%% to 81%% and assembly wall clock by 29%% to 54%%, and recovered as many clean MAGs "
        "as assembling every read. Off by default on this module, because those cohorts were 1 to "
        "20 samples and one 18-sample group lost 16.7 of 118 clean MAGs",
    )
    p.add_argument(
        "--no-filter-reads",
        dest="filter_reads",
        action="store_false",
        help="assemble every read, the default here. It also turns the filter off for the "
        "assembly step of a `run` or `cohort` study (`[modules] assembly` in the sample sheet)",
    )
    p.set_defaults(filter_reads=False)
    _readfilter.add_filter_args(p)
    _cleanup.add_cleanup_arg(
        p,
        "the assemblers' intermediate files (metaSPAdes' per-k directories and its corrected "
        "reads, MEGAHIT's intermediate_contigs, metaFlye's and myloasm's stage directories, "
        "metaMDBG's tmp/, the hybrid path's "
        "unused_by_metaspades.fastq, and the thinned pair --filter-reads wrote)",
        kept="Each assembler's own assembly, the assembly graphs and every log are kept.",
    )
    p.add_argument("--config", help="path to metawrap2.toml")
    return p.parse_args(argv)


def cleanup_targets(out_dir: str, megahit_out: str, spades_out: str, flye_out: str) -> List[str]:
    """What ``--cleanup`` removes from an assembly run.

    Every path is inside *out_dir*, and none of them is a declared input or output of any step in
    the study driver's plan: `metawrap2.commands.run` declares an assembly step's reads as its
    inputs and ``final_assembly.fasta`` as its output, and no step declares anything under
    ``metaspades/``, ``megahit/``, ``flye/``, ``metamdbg/``, ``myloasm/`` or ``filtered_reads/``. The paths that do not exist
    for a given run are dropped by the cleaner.
    """
    targets = [
        os.path.join(out_dir, FILTERED_READS_DIR),
        os.path.join(out_dir, "unused_by_metaspades.fastq"),
        os.path.join(megahit_out, MEGAHIT_INTERMEDIATES),
    ]
    targets += [os.path.join(spades_out, name) for name in SPADES_SPENT_DIRS]
    targets += [os.path.join(spades_out, name) for name in SPADES_SPENT_FILES]
    # The hybrid path removes this index itself once its FASTQ is written; a run killed in between
    # leaves it, and a minimap2 .mmi is larger than the scaffolds it indexes.
    targets += [
        os.path.join(spades_out, "long_scaffolds.fasta" + suffix) for suffix in INDEX_SUFFIXES
    ]
    targets += [
        os.path.join(spades_out, name) for name in listdir(spades_out) if SPADES_K_DIR.match(name)
    ]
    targets += [
        os.path.join(flye_out, name) for name in listdir(flye_out) if FLYE_STAGE_DIR.match(name)
    ]
    myloasm_out = os.path.join(out_dir, _long.ASSEMBLERS["myloasm"].out_dir)
    targets += [
        os.path.join(myloasm_out, name)
        for name in listdir(myloasm_out)
        if MYLOASM_STAGE_DIR.match(name) or name in MYLOASM_SPENT_DIRS
    ]
    targets.append(os.path.join(out_dir, _long.ASSEMBLERS["metamdbg"].out_dir, METAMDBG_TMP))
    return targets


def _cleanup_run(args, ckpt, user_reads: List[str], megahit_out, spades_out, flye_out) -> None:
    """Remove this assembly's intermediates, after its results are written (``--cleanup``).

    *user_reads* are the paths the command line named, not ``args.reads_1``/``args.reads_2``: a
    ``--filter-reads`` run has replaced those with the filtered pair inside the output directory,
    which is a target rather than something to protect.

    The filter stage's marker is cleared with its output, as `binning` clears its alignment stages
    with the BAMs, so a later ``--resume`` filters again instead of handing an assembler a pair
    that is no longer there.
    """
    announcement("REMOVING THE ASSEMBLY'S INTERMEDIATE FILES")
    filtered = os.path.join(args.output, FILTERED_READS_DIR)
    had_filtered = os.path.isdir(filtered)
    cleaner = _cleanup.Cleaner(args.output, keep=user_reads)
    cleaner.remove(
        cleanup_targets(args.output, megahit_out, spades_out, flye_out),
        "the assemblers' intermediate files",
    )
    if had_filtered and not os.path.isdir(filtered):
        ckpt.clear("filter_reads")


def _filter_reads(args, env, out_dir, settings):
    """Thin the reads the assemblers will see, leaving the recorded input paths alone.

    The pair is written under the output directory and the caller points the assemblers at it;
    nothing else in the pipeline sees it, so `coverage` aligns the raw reads and the binners keep
    the differential-coverage signal thinning would flatten.

    Returns the filtered (R1, R2) paths. The filter itself is in :mod:`metawrap2.readfilter`; this
    passes it one pair, since one `assembly` run assembles one pair however many samples went into
    it.
    """
    announcement("FILTERING READS BEFORE ASSEMBLY")
    comm("the assemblers read the filtered pair; coverage and binning keep the raw reads")
    out_1, out_2 = _readfilter.filter_pairs(
        [(args.reads_1, args.reads_2)],
        out_dir,
        k=args.filter_k,
        target=args.filter_target,
        per_sample_cap=args.filter_per_sample_cap,
        threads=args.threads,
        memory=_readfilter.memory_gb(args),
        env=_readfilter.env_for_filter(env),
        asked_by="--filter-reads",
        hint="%s assembles every read instead." % _readfilter.OFF_FLAG,
    )
    if not dry_run():
        kept = _readfilter.kept_share(os.path.join(out_dir, _readfilter.STATS))
        if kept is not None:
            comm("kept %s of the read pairs" % kept)
    return out_1, out_2


def _run_metaspades(args, env, spades_out, settings):
    announcement("ASSEMBLING WITH METASPADES")
    comm("Using reads %s and %s for assembly," % (args.reads_1, args.reads_2))
    tmp = scratch_dir(settings, args.output, "metaspades")
    # `--force` asks for the assembly to be made again, so a leftover log must not send metaSPAdes
    # into restart mode: it would reproduce the previous assembly, with whatever reads and
    # parameters that run used, and report success. The same leftover log is why this cannot key on
    # the directory alone. MEGAHIT's equivalent guard is `megahit_restart` above.
    if force() and os.path.isdir(spades_out) and not dry_run():
        comm(
            "--force: clearing %s so metaspades assembles again rather than restarting" % spades_out
        )
        shutil.rmtree(spades_out, ignore_errors=True)
    # The stage counter reads the lines metaSPAdes prints; the command line is unchanged.
    with toolprogress.spades(spades_out, "assembly: metaSPAdes"):
        if not dry_run() and os.path.isfile(os.path.join(spades_out, "spades.log")):
            run(
                fill_command(
                    METASPADES_RESTART,
                    out=spades_out,
                    threads=args.threads,
                    mem=args.memory,
                    tmp=tmp,
                ),
                env=env,
                tool="metaspades.py",
            )
        else:
            run(
                fill_command(
                    with_assembler_args(METASPADES, getattr(args, "metaspades_args", None)),
                    tmp=tmp,
                    threads=args.threads,
                    mem=args.memory,
                    out=spades_out,
                    r1=args.reads_1,
                    r2=args.reads_2,
                ),
                env=env,
                tool="metaspades.py",
            )
    expect_file(
        os.path.join(spades_out, "scaffolds.fasta"),
        "Something went wrong with metaSPAdes assembly. Exiting.",
    )
    shutil.rmtree(tmp, ignore_errors=True)


def metaspades_keep_len(min_len):
    """Length floor for the metaSPAdes scaffolds a hybrid run keeps.

    The same set is used twice: as the reference the leftover reads are remapped against, and as
    the metaSPAdes half of the combined assembly. The two used to disagree with each other, so a
    `-l 2000` hybrid run shipped metaSPAdes scaffolds of 1500 bp in `final_assembly.fasta` while
    the MEGAHIT half honoured 2000. Taking the larger of the two keeps the user's cutoff and keeps
    the remapping reference at the 1.5 kb the recruitment step was measured at.
    """
    return max(int(min_len), METASPADES_KEEP_LEN)


def _extract_unmapped(args, env, spades_out):
    """Keep long metaSPAdes scaffolds, then pull out reads that do not map back to them."""
    announcement("SORTING OUT UNASSEMBLED READS")
    scaffolds = os.path.join(spades_out, "scaffolds.fasta")
    long_scaffolds = os.path.join(spades_out, "long_scaffolds.fasta")
    keep_len = metaspades_keep_len(args.min_len)
    if not dry_run():
        with open(long_scaffolds, "w") as out:
            rm_short_contigs.remove_short_contigs(keep_len, scaffolds, out)
        if not os.path.getsize(long_scaffolds):
            error(
                "metaSPAdes produced no contigs over %d bp, so the rest of the pipeline cannot "
                "run. Exiting." % keep_len
            )

    aligner = ALIGNERS[args.aligner]
    index = index_path(long_scaffolds, args.aligner)
    index_cmd, _batch = with_index_batch(aligner["index_cmd"], args.aligner, long_scaffolds)
    run(
        fill_command(index_cmd, assembly=long_scaffolds, index=index),
        env=env,
        tool="%s index" % args.aligner,
    )
    unused_fastq = os.path.join(args.output, "unused_by_metaspades.fastq")
    run(
        [
            "bash",
            "-c",
            fill_command(
                EXTRACT_UNMAPPED,
                align=Raw(
                    fill_command(
                        aligner["paired"],
                        threads=args.threads,
                        index=index,
                        r1=args.reads_1,
                        r2=args.reads_2,
                    )
                ),
                fastq=unused_fastq,
            ),
        ],
        env=env,
        tool="%s | sam_to_fastq" % args.aligner,
    )
    if dry_run():
        return
    if not os.path.getsize(unused_fastq):
        error("Something went wrong with pulling out unassembled reads. Exiting.")
    # Remove the index once the FASTQ exists: nothing else reads the alignment, and a --resume
    # that reaches this checkpointed stage rebuilds it. minimap2's .mmi for a 176 MB scaffold set is
    # larger than the fasta.
    for suffix in INDEX_SUFFIXES:
        spent = long_scaffolds + suffix
        if os.path.exists(spent):
            os.remove(spent)


#: Arguments this module sets itself. A pass-through that repeats one of them would either be
#: ignored or would move the output somewhere the module does not look, so it is refused by name
#: rather than silently appended. Both assemblers read the last occurrence of a repeated flag.
RESERVED_ASSEMBLER_ARGS = (
    "-o",
    "--out-dir",
    "-1",
    "-2",
    "-r",
    "-t",
    "--num-cpu-threads",
    "-m",
    "--memory",
    "--tmp-dir",
    "--continue",
    "--restart-from",
)


def with_assembler_args(template: str, extra: Optional[str]) -> str:
    """*template* with *extra* appended, after checking it sets nothing this module sets.

    The templates in this file are the whole of what each assembler is told, so a user who needs
    one upstream flag otherwise has to abandon the module and call the assembler directly, losing
    the contig renaming, the length filter, the graph step and the cost record with it. This is the
    escape hatch; what it cannot be allowed to do is move the output or change the thread and
    memory budgets the rest of the run assumes.
    """
    if not extra or not extra.strip():
        return template
    import shlex

    for token in shlex.split(extra):
        if token.split("=", 1)[0] in RESERVED_ASSEMBLER_ARGS:
            error(
                "%s cannot be passed through to the assembler: MetaWrap2 sets it itself, and a "
                "second one would either be ignored or send the output where this module does not "
                "look for it. Use the module's own option instead (-t, -m, -o and the read "
                "arguments), and keep the pass-through for flags MetaWrap2 does not expose." % token
            )
    return template + " " + extra.strip()


def warn_if_memory_unavailable(mem_gb: int) -> None:
    """Say so when the memory ceiling about to be handed to an assembler is not there to give.

    MEGAHIT and metaSPAdes size their own pools from this number: where the host cannot satisfy it
    the run fails minutes in, having used almost none of it, rather than waiting for memory to free
    up. That looks like a workload failure and is a provisioning one. On a shared machine the
    difference between the host's total memory and what is free right now is exactly the gap that
    bites, and it is the gap a second concurrent run falls into.
    """
    available = _limits.available_memory_bytes()
    if available is None:
        return
    requested = mem_gb * 1024**3
    if requested <= available:
        return
    warning(
        "the assembler is being given a %d GB ceiling and only %.0f GB is free on this machine. "
        "MEGAHIT and metaSPAdes reserve from that number rather than waiting for it, so a run "
        "that cannot have it fails rather than queues. Lower -m, or run fewer assemblies at once."
        % (mem_gb, available / 1024**3)
    )


#: Written into the MEGAHIT directory before a ``--continue`` attempt, holding the last checkpoint
#: that attempt started from. A later call that finds no newer checkpoint knows the continue made
#: no progress and clears the directory, so a directory MEGAHIT cannot resume fails once, not on
#: every attempt.
MEGAHIT_CONTINUE_MARKER = ".metawrap2_continue"


def _megahit_last_checkpoint(out_dir: str) -> Optional[int]:
    """The last checkpoint MEGAHIT logged in *out_dir*, or None when it logged none.

    MEGAHIT 1.2.x numbers its checkpoints in the order its steps run (``0\tdone``, ``1\tdone``,
    ...) and parses them the same way: a line of two fields, an integer and ``done``.
    """
    last = None
    try:
        with open(os.path.join(out_dir, "checkpoints.txt")) as handle:
            for line in handle:
                fields = line.split()
                if len(fields) == 2 and fields[1] == "done" and fields[0].isdigit():
                    last = int(fields[0])
    except OSError:
        return None
    return last


def megahit_resumable(out_dir: str) -> bool:
    """Whether MEGAHIT's ``--continue`` can resume *out_dir*, rather than dying on it.

    Continue mode reloads the options from ``options.json``, skips every step ``checkpoints.txt``
    logs as done, and runs the rest from the files the done steps left in the temporary directory
    those options name. A directory is resumable only when both files are there, a step past
    writing the read library (checkpoint 1) is logged, and the temporary directory still holds
    ``reads.lib.bin``. MetaWrap2 removes its scratch when a run stops on an error or a signal, so
    usually only a killed run (SIGKILL, a lost node) leaves a directory that can be resumed. One
    that a previous ``--continue`` attempt left without a newer checkpoint is not resumable.
    """
    if not os.path.isdir(out_dir):
        return False
    options = os.path.join(out_dir, "options.json")
    last = _megahit_last_checkpoint(out_dir)
    if not os.path.isfile(options) or last is None or last < 1:
        return False
    try:
        with open(options) as handle:
            temp_dir = json.load(handle).get("temp_dir")
    except (OSError, ValueError, AttributeError):
        return False
    final = os.path.join(out_dir, "final.contigs.fa")
    finished = (
        os.path.isfile(os.path.join(out_dir, "done"))
        and os.path.isfile(final)
        and os.path.getsize(final) > 0
    )
    if not finished:
        # every step but the last needs the temporary files; a finished run removed them
        if not isinstance(temp_dir, str) or not temp_dir:
            return False
        if not os.path.isabs(temp_dir):
            temp_dir = os.path.join(out_dir, temp_dir)
        if not os.path.isfile(os.path.join(temp_dir, "reads.lib.bin")):
            return False
    try:
        with open(os.path.join(out_dir, MEGAHIT_CONTINUE_MARKER)) as handle:
            tried_from = int(handle.read().strip())
    except (OSError, ValueError):
        return True
    return last > tried_from


def megahit_restart(command, megahit_out):
    """*command* with ``--continue`` when *megahit_out* can be resumed, clearing it when it cannot.

    MEGAHIT refuses to start on a non-empty output directory, so an interrupted attempt is a
    permanent failure unless it is either resumed or cleared. Both MEGAHIT calls go through this:
    the leftover assembly of a hybrid run used to have neither, so a hybrid run killed during
    MEGAHIT could not be resumed and the user had to delete `OUT/megahit` by hand. ``--force``
    always clears the directory: continue mode would skip every completed step and return the
    previous run's contigs.
    """
    if not force() and megahit_resumable(megahit_out):
        comm("megahit resumes from its own checkpoints in %s" % megahit_out)
        if not dry_run():
            with open(os.path.join(megahit_out, MEGAHIT_CONTINUE_MARKER), "w") as handle:
                # resumable means a checkpoint was logged, so this is never -1 in practice
                last = _megahit_last_checkpoint(megahit_out)
                handle.write("%d\n" % (-1 if last is None else last))
        return command + MEGAHIT_CONTINUE
    if os.path.isdir(megahit_out) and not dry_run():
        # Not resumable, or --force: continue mode would either fail on the missing temporary
        # files, again on every later attempt, or reproduce the previous assembly. The directory
        # is MetaWrap2's own output, so it is cleared and the assembly starts over.
        if force():
            comm("--force: clearing %s so megahit assembles again" % megahit_out)
        else:
            comm(
                "clearing %s: it holds an interrupted megahit attempt that continue mode cannot "
                "resume, so the assembly starts over" % megahit_out
            )
        # rmtree, not fs_remove: fs_remove only unlinks files, so the directory the whole guard
        # exists to clear survived it and MEGAHIT refused to start on it anyway.
        shutil.rmtree(megahit_out, ignore_errors=True)
    return command


def _start_over(ckpt, stage: str, out_dir: str, fresh_reads: bool) -> None:
    """Clear *out_dir* when *stage* is about to assemble reads other than its last attempt's.

    That is when its recorded options changed (the read filter was added, dropped or changed) or a
    stage in this process rewrote its reads. Left in place, the directory sends MEGAHIT into
    continue mode and metaSPAdes into restart mode, and both return the earlier assembly.
    """
    if dry_run() or not os.path.isdir(out_dir):
        return
    if fresh_reads or ckpt.changed_parameters(stage):
        comm("clearing %s: its reads changed since it was last assembled" % out_dir)
        shutil.rmtree(out_dir, ignore_errors=True)


def _run_megahit(args, env, megahit_out, spades_out, hybrid, settings):
    announcement("ASSEMBLING READS WITH MEGAHIT")
    tmp = scratch_dir(settings, args.output, "megahit")
    mem = args.memory * MEGAHIT_MEM_BYTES
    if hybrid:
        unused_fastq = os.path.join(args.output, "unused_by_metaspades.fastq")
        comm("assembling %s with megahit" % unused_fastq)
        command = megahit_restart(
            with_assembler_args(MEGAHIT_LEFTOVERS, getattr(args, "megahit_args", None)),
            megahit_out,
        )
        with toolprogress.megahit("assembly: MEGAHIT"):
            run(
                fill_command(
                    command,
                    reads=unused_fastq,
                    out=megahit_out,
                    threads=args.threads,
                    mem=mem,
                    tmp=tmp,
                ),
                env=env,
                tool="megahit",
            )
        fs_move(unused_fastq, os.path.join(spades_out, "unused_by_metaspades.fastq"))
    else:
        comm("assembling %s and %s with megahit" % (args.reads_1, args.reads_2))
        warn_if_memory_unavailable(args.memory)
        command = megahit_restart(
            with_assembler_args(MEGAHIT_PAIRED, getattr(args, "megahit_args", None)), megahit_out
        )
        with toolprogress.megahit("assembly: MEGAHIT"):
            run(
                fill_command(
                    command,
                    r1=args.reads_1,
                    r2=args.reads_2,
                    out=megahit_out,
                    tmp=tmp,
                    threads=args.threads,
                    mem=mem,
                ),
                env=env,
                tool="megahit",
            )
    expect_file(
        os.path.join(megahit_out, "final.contigs.fa"),
        "Something went wrong with reassembling with Megahit. Exiting.",
    )
    shutil.rmtree(tmp, ignore_errors=True)


def _run_flye(args, env, flye_out, settings):
    """Assemble the long reads with metaFlye, after checking they are what the user said they are."""
    _run_long_reads(args, env, flye_out, "metaflye")


def long_read_command(assembler: str, read_type: str, reads, out: str, threads) -> str:
    """The command line that assembles *reads* with *assembler*, with the platform's flag.

    Raises :class:`metawrap2.longreads.UnsupportedPlatform` for a platform the assembler has no
    mode for.
    """
    flag = _long.assembler_flag(assembler, read_type)
    template = {"metaflye": FLYE, "metamdbg": METAMDBG, "myloasm": MYLOASM}[assembler]
    return fill_command(template, flag=flag, reads=quoted_words(reads), out=out, threads=threads)


def _run_long_reads(args, env, out_dir, assembler: str):
    """Assemble the long reads with *assembler*, after checking they fit the declared platform."""
    spec = _long.ASSEMBLERS[assembler]
    announcement("ASSEMBLING LONG READS WITH %s" % spec.label.upper())
    platform = _long.resolve(args.read_type)
    comm("%s: %s" % (platform.name, platform.description))
    reads = _long.coassembly_inputs(args.long_reads)
    if not reads:
        error("none of the long-read files given exist")
    if len(reads) > 1:
        comm("%d read files, assembled together by %s as one dataset" % (len(reads), spec.label))

    rows = []
    for path in reads:
        stats = _long.scan_reads(path)
        notes = _long.check_type(stats, args.read_type)
        comm(
            "%s: %d reads scanned, N50 %d bp, median %d bp, %.0f%% over 10 kb"
            % (
                os.path.basename(path),
                stats.reads,
                stats.n50,
                stats.median,
                100.0 * stats.fraction_over_10kb,
            )
        )
        for note in notes:
            warning(note)
        rows.append(
            _long.read_report_row(
                os.path.basename(path), args.read_type, stats, notes, assembler=assembler
            )
        )

    report = os.path.join(args.output, "long_read_report" + TSV_SUFFIX)
    if not dry_run():
        ensure_dir(args.output)
        with open(report, "w", newline="") as fh:
            writer = csv.DictWriter(
                fh, fieldnames=_long.READ_REPORT_COLUMNS, delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(rows)
        comm("-> %s" % report)

    run(
        long_read_command(assembler, args.read_type, reads, out_dir, args.threads),
        env=env,
        tool={"metaflye": "flye", "metamdbg": "metaMDBG", "myloasm": "myloasm"}[assembler],
    )
    log = {"metaflye": "flye.log", "metamdbg": "metaMDBG.log", "myloasm": "myloasm_*.log"}
    expect_file(
        os.path.join(out_dir, spec.contigs),
        "%s produced no assembly. Its own log is %s/%s" % (spec.label, out_dir, log[assembler]),
    )
    comm(_long.LONG_READ_CAVEAT)


def long_read_contigs(assembler: str, out_dir: str) -> List[_circular.ContigCall]:
    """Every contig *assembler* wrote, under its final name, with its circularity call.

    The sequences are not returned; :func:`_format_long_reads` reads them again. A contig with no
    call (a Flye contig missing from ``assembly_info.txt``, a header without the field) is
    recorded as not circular with an empty call.
    """
    spec = _long.ASSEMBLERS[assembler]
    flye_calls = (
        _long.flye_circularity(os.path.join(out_dir, _long.FLYE_INFO))
        if assembler == "metaflye"
        else {}
    )
    calls = []
    contigs = os.path.join(out_dir, spec.contigs)
    for header, seq in iter_fasta(contigs, desc="assembly: reading %s contigs" % spec.label):
        name = _long.contig_name(assembler, header)
        raw = (
            flye_calls.get(name)
            if assembler == "metaflye"
            else _long.header_circularity(assembler, header)
        )
        calls.append(
            _circular.ContigCall(
                contig=name,
                length=len(seq),
                circular=_long.is_circular(assembler, raw),
                assembler_call=raw or "",
                assembler=assembler,
            )
        )
    return calls


def _format_long_reads(args, out_dir: str, assembler: str, final_assembly: str) -> str:
    """Write the long-read assembly as ``final_assembly.fasta`` and its circularity table.

    The same length filter and sort as the short-read paths, so a long-read assembly has the same
    shape. Headers are reduced to the assembler's contig identifier (:func:`longreads.contig_name`):
    myloasm's first word otherwise carries the length, depth and circularity call, and metaMDBG's
    header carries them as fields after it.
    """
    spec = _long.ASSEMBLERS[assembler]
    comm("Reads were assembled with %s. Filtering and sorting the assembly..." % spec.label)
    calls = {call.contig: call for call in long_read_contigs(assembler, out_dir)}
    filtered = os.path.join(args.output, "%s_filtered.fasta" % spec.out_dir)
    kept = []
    with open(filtered, "w") as out:
        for header, seq in iter_fasta(
            os.path.join(out_dir, spec.contigs), desc="assembly: filtering %s contigs" % spec.label
        ):
            if len(seq) < args.min_len:
                continue
            name = _long.contig_name(assembler, header)
            out.write(">" + name + "\n" + seq + "\n")
            kept.append(name)
    if len(set(kept)) != len(kept):
        error(
            "%s wrote two contigs that reduce to the same name, so the assembly cannot be "
            "renamed safely. Its contigs are in %s" % (spec.label, out_dir)
        )
    with open(final_assembly, "w") as out:
        sort_contigs.sort_contigs(filtered, out)
    os.remove(filtered)
    if not os.path.getsize(final_assembly):
        error("%s produced no contigs above %d bp. Exiting." % (spec.label, args.min_len))
    table = os.path.join(args.output, _circular.TABLE_NAME)
    circular = _circular.write_table(table, (calls[name] for name in kept))
    comm("%d of %d contigs called circular by %s -> %s" % (circular, len(kept), spec.label, table))
    return final_assembly


def _link_or_copy(src: str, dest: str) -> None:
    """Put *src* at *dest* as a hard link, falling back to a copy.

    The graphs are large (121 MB for the metaSPAdes GFA of a 54 MB assembly), and a link avoids
    storing them twice while keeping the graph if the assembler's directory is cleared. ``os.link``
    fails across filesystems and on some network mounts, hence the fallback; *src* has already
    been checked to exist.
    """
    if os.path.lexists(dest):
        os.remove(dest)
    try:
        os.link(src, dest)
    except OSError:
        shutil.copyfile(src, dest)


def _keep_existing_graph(src: str, dest: str, assembler: str) -> List[str]:
    """Keep the graph *assembler* already wrote at *src* as *dest*. Returns what was kept."""
    if dry_run():
        comm("(dry run) would keep %s's assembly graph as %s" % (assembler, dest))
        return [dest]
    if not os.path.isfile(src) or not os.path.getsize(src):
        # A warning, not an error: the assembly is complete and the graph is optional, with no
        # downstream consumer yet.
        warning(
            "%s wrote no assembly graph at %s, so there is none to keep. The assembly itself is "
            "unaffected." % (assembler, src)
        )
        return []
    _link_or_copy(src, dest)
    comm("%s assembly graph -> %s (%s)" % (assembler, dest, human(os.path.getsize(dest))))
    return [dest]


def _megahit_graph_k(intermediates: str) -> Optional[int]:
    """The largest k MEGAHIT wrote contigs for, or None if it wrote none.

    ``options.json``'s ``k_max`` is not used: MEGAHIT's auto-k stops when a larger k adds nothing
    (a test leftover assembly ran k21..k59 with k_max 141). final.contigs.fa comes from the largest
    k present.
    """
    ks = [
        int(match.group(1))
        for match in (MEGAHIT_K_CONTIGS.match(name) for name in listdir(intermediates))
        if match and os.path.getsize(os.path.join(intermediates, match.group(0)))
    ]
    return max(ks) if ks else None


def _build_megahit_graph(
    args: argparse.Namespace, env: Optional[str], megahit_out: str
) -> List[str]:
    """Convert MEGAHIT's largest-k contigs into a FASTG. Returns what was kept."""
    dest = os.path.join(args.output, KEPT_GRAPHS["megahit"])
    intermediates = os.path.join(megahit_out, MEGAHIT_INTERMEDIATES)
    k = _megahit_graph_k(intermediates)
    if k is None and not dry_run():
        warning(
            "MEGAHIT left no k*.contigs.fa in %s, so its assembly graph cannot be built (MEGAHIT "
            "writes no graph itself). The assembly itself is unaffected." % intermediates
        )
        return []
    # Under --dry-run nothing has been assembled, so print a placeholder for k (as binning._bams
    # shows <sample>.bam).
    label = "<kmax>" if k is None else str(k)
    rc = run(
        fill_command(
            MEGAHIT_CONTIG2FASTG,
            k=label,
            contigs=os.path.join(intermediates, "k%s.contigs.fa" % label),
        ),
        env=env,
        tool="megahit_toolkit contig2fastg",
        stdout_path=dest,
        check=False,
    )
    if dry_run():
        comm("(dry run) would build MEGAHIT's assembly graph as %s" % dest)
        return [dest]
    # stdout_path creates the file before the tool runs, so an empty file means the conversion
    # failed. Do not leave an empty graph where downstream tools would read it.
    if rc != 0 or not os.path.getsize(dest):
        os.remove(dest)
        warning(
            "megahit_toolkit contig2fastg failed on k%s, so no MEGAHIT graph was kept. The "
            "assembly itself is unaffected." % label
        )
        return []
    comm("MEGAHIT assembly graph (k%s) -> %s (%s)" % (label, dest, human(os.path.getsize(dest))))
    return [dest]


def metamdbg_graph_k(out_dir: str) -> Optional[int]:
    """The largest k metaMDBG kept a graph for, or None if it kept none.

    ``metaMDBG gfa`` can build a GFA only at a k whose ``tmp/pass_k<k>/assembly_graph.gfa`` is on
    disk; a 1.4 run on test reads kept every tenth k from 11 to 111.
    """
    tmp = os.path.join(out_dir, METAMDBG_TMP)
    ks = [
        int(match.group(1))
        for match in (METAMDBG_PASS_DIR.match(name) for name in listdir(tmp))
        if match and os.path.isfile(os.path.join(tmp, match.group(0), "assembly_graph.gfa"))
    ]
    return max(ks) if ks else None


def metamdbg_graph_file(out_dir: str, k: int) -> Optional[str]:
    """The GFA ``metaMDBG gfa --k <k>`` wrote, with sequences.

    metaMDBG 1.4 names it ``assemblyGraph_k<k>.gfa``; its README shows ``assemblyGraph_k<k>_<n>bps.gfa``
    from an earlier release. Both are matched, and the ``.noseq.gfa`` copy is not taken.
    """
    prefix = "assemblyGraph_k%d" % k
    for name in sorted(listdir(out_dir)):
        if (
            name.startswith(prefix)
            and name.endswith(".gfa")
            and not name.endswith(".noseq.gfa")
            and name[len(prefix)] in "._"
        ):
            return os.path.join(out_dir, name)
    return None


def _build_metamdbg_graph(args: argparse.Namespace, env: Optional[str], out_dir: str) -> List[str]:
    """Build metaMDBG's graph at its largest kept k and keep it. Returns what was kept."""
    dest = os.path.join(args.output, KEPT_GRAPHS["metamdbg"])
    k = metamdbg_graph_k(out_dir)
    if k is None and not dry_run():
        warning(
            "metaMDBG left no tmp/pass_k*/assembly_graph.gfa in %s, so its assembly graph cannot "
            "be built (it is removed by --cleanup). The assembly itself is unaffected." % out_dir
        )
        return []
    label = "<kmax>" if k is None else str(k)
    rc = run(
        fill_command(METAMDBG_GFA, out=out_dir, k=label, threads=args.threads),
        env=env,
        tool="metaMDBG gfa",
        check=False,
    )
    if dry_run():
        comm("(dry run) would build metaMDBG's assembly graph as %s" % dest)
        return [dest]
    built = metamdbg_graph_file(out_dir, k) if k is not None else None
    if rc != 0 or not built:
        warning(
            "metaMDBG gfa failed at k%s, so no metaMDBG graph was kept. The assembly itself is "
            "unaffected." % label
        )
        return []
    return _keep_existing_graph(built, dest, "metaMDBG")


def _keep_graphs(
    args: argparse.Namespace,
    env: Optional[str],
    megahit_out: str,
    spades_out: str,
    flye_out: str,
    do_megahit: bool,
    do_metaspades: bool,
    do_flye: bool,
    long_assembler: str = _long.DEFAULT_ASSEMBLER,
) -> List[str]:
    """Put every assembler's graph at a fixed path in the output directory, and report sizes.

    A separate stage, so ``--resume --keep-graph`` can add graphs to a finished assembly:
    metaSPAdes', metaFlye's and myloasm's graphs are still in place, and MEGAHIT's intermediates
    and metaMDBG's tmp/ can still be converted.

    *flye_out* and *do_flye* name the long-read assembler's directory and whether it ran, for
    whichever *long_assembler* that is.
    """
    announcement("KEEPING THE ASSEMBLY GRAPHS")
    kept: List[str] = []
    if do_metaspades:
        kept += _keep_existing_graph(
            os.path.join(spades_out, SPADES_GRAPH),
            os.path.join(args.output, KEPT_GRAPHS["metaspades"]),
            "metaSPAdes",
        )
    if do_flye and long_assembler == "metaflye":
        kept += _keep_existing_graph(
            os.path.join(flye_out, FLYE_GRAPH),
            os.path.join(args.output, KEPT_GRAPHS["flye"]),
            "metaFlye",
        )
    elif do_flye and long_assembler == "myloasm":
        kept += _keep_existing_graph(
            os.path.join(flye_out, MYLOASM_GRAPH),
            os.path.join(args.output, KEPT_GRAPHS["myloasm"]),
            "myloasm",
        )
    elif do_flye and long_assembler == "metamdbg":
        kept += _build_metamdbg_graph(args, env, flye_out)
    if do_megahit:
        kept += _build_megahit_graph(args, env, megahit_out)
    if not kept:
        warning("--keep-graph was given but no assembler left a graph to keep.")
    elif not dry_run():
        comm(
            "%d assembly graph(s) kept, %s in total"
            % (len(kept), human(sum(os.path.getsize(p) for p in kept)))
        )
    return kept


def _format_assembly(
    args,
    megahit_out,
    spades_out,
    do_megahit,
    do_metaspades,
    flye_out=None,
    do_flye=False,
    long_assembler=_long.DEFAULT_ASSEMBLER,
):
    """Write ``final_assembly.fasta``. *flye_out*/*do_flye* are the long-read assembler's."""
    announcement("FORMAT THE ASSEMBLY")
    final_assembly = os.path.join(args.output, "final_assembly.fasta")
    if dry_run():
        comm("(dry run) would write the formatted assembly to %s" % final_assembly)
        return final_assembly
    # A circularity table left by an earlier long-read run in this directory would otherwise be
    # read as describing the new assembly.
    stale = os.path.join(args.output, _circular.TABLE_NAME)
    if os.path.exists(stale):
        os.remove(stale)
    if do_flye and not (do_megahit or do_metaspades):
        return _format_long_reads(args, flye_out, long_assembler, final_assembly)
    if do_flye:
        error(
            "long and short reads cannot be assembled together in one run: a merged metagenome "
            "assembly cannot tell a duplicate contig from a new one. Assemble them in separate "
            "runs and bin each assembly"
        )
    if do_megahit and do_metaspades:
        comm("Reads were assembled with metaspades AND megahit")
        long_contigs = os.path.join(megahit_out, "long.contigs.fa")
        with open(long_contigs, "w") as out:
            fix_megahit_contig_naming.fix_naming(
                os.path.join(megahit_out, "final.contigs.fa"), args.min_len, out
            )
        combined = os.path.join(args.output, "combined_assembly.fasta")
        # Filtered again rather than copied, so the stated ">= -l" contract holds for the
        # metaSPAdes half whatever cutoff long_scaffolds.fasta was written at (a resumed run can
        # carry one from an earlier -l).
        with open(combined, "w") as out:
            rm_short_contigs.remove_short_contigs(
                metaspades_keep_len(args.min_len),
                os.path.join(spades_out, "long_scaffolds.fasta"),
                out,
            )
        with open(combined, "a") as out, open(long_contigs) as inp:
            shutil.copyfileobj(inp, out)
        with open(final_assembly, "w") as out:
            sort_contigs.sort_contigs(combined, out)
        os.remove(combined)
    elif do_metaspades:
        comm("Reads were assembled with metaspades")
        with open(final_assembly, "w") as out:
            rm_short_contigs.remove_short_contigs(
                args.min_len, os.path.join(spades_out, "scaffolds.fasta"), out
            )
        if not os.path.getsize(final_assembly):
            error("metaspades failed to produce contigs over %d bp. Exiting." % args.min_len)
    elif do_megahit:
        comm("Reads were assembled with megahit. Formatting and sorting the assembly...")
        with open(final_assembly, "w") as out:
            fix_megahit_contig_naming.fix_naming(
                os.path.join(megahit_out, "final.contigs.fa"), args.min_len, out
            )
        if not os.path.getsize(final_assembly):
            error("megahit failed to produce long (>%d) contigs. Exiting." % args.min_len)
    else:
        error("Reads were NOT assembled with metaspades OR megahit...")

    if not os.path.getsize(final_assembly):
        error("Something went wrong with joining the assemblies. Exiting.")
    return final_assembly


def main(argv: List[str]) -> int:
    args = _parse_args(argv)

    do_flye = bool(args.long_reads)
    do_metaspades = args.metaspades
    # MEGAHIT is the default. On three CAMI2 gut samples co-assembled (2026-09-30), metaSPAdes gave
    # a 38% longer N50 (12.9 kb vs 9.3 kb) for 3.2x the CPU-hours (245 vs 77) and 9.7x the peak RSS
    # (140 GB vs 15 GB), and assembled 14% fewer total bases. --metaspades is available when the
    # memory is. With only long reads, no short-read assembler runs.
    do_megahit = (args.megahit or not args.metaspades) and bool(args.reads_1)
    hybrid = do_megahit and do_metaspades

    settings = load_settings(args.config)
    resolve_threads(args, settings)
    resolve_memory_gb(args, settings)
    absolutize_paths(args)
    if not args.long_reads and not (args.reads_1 and args.reads_2):
        error(
            "nothing to assemble: pass -1/-2 for short reads, or -L for long reads. A "
            "short-read assembly needs both mates"
        )
    # Decidable from argv, like the refusals below, so no assembler starts on a run that cannot
    # finish.
    if args.long_read_assembler and not args.long_reads:
        error(
            "--long-read-assembler applies to long reads (-L) only; MEGAHIT and metaSPAdes "
            "assemble -1/-2"
        )
    long_assembler = args.long_read_assembler or _long.DEFAULT_ASSEMBLER
    if args.long_reads:
        try:
            _long.assembler_flag(long_assembler, args.read_type)
        except _long.UnsupportedPlatform as exc:
            error(str(exc))
    # Decidable from argv, and the refusal used to come from the format stage instead, after
    # metaFlye and MEGAHIT had each run to completion (77 CPU-hours for one MEGAHIT co-assembly).
    if args.long_reads and args.reads_1:
        error(
            "long and short reads cannot be assembled together in one run: a merged metagenome "
            "assembly cannot tell a duplicate contig from a new one. Assemble them in separate "
            "runs, with -1/-2 or with -L, and bin each assembly"
        )
    # The filter counts k-mers over a paired short-read set and writes a pair back. A long-read
    # run has no pair to thin, and without this the command was built with the unset mate paths.
    if args.filter_reads and not (args.reads_1 and args.reads_2):
        error(
            "--filter-reads needs paired short reads (-1/-2). It thins a short-read pair for the "
            "assembler and has nothing to do on a long-read-only run; drop --filter-reads"
        )
    if args.reads_1 and not args.reads_2:
        error("short-read assembly needs both mates: -1 was given without -2")
    checks = []
    if args.reads_1:
        checks.append((check_fastq, args.reads_1, "forward reads (-1)"))
        checks.append((check_fastq, args.reads_2, "reverse reads (-2)"))
    for path in args.long_reads or []:
        checks.append((require_file, path, "long reads (-L)"))
    validate_inputs("assembly", checks)
    # Assembly is the step most likely to fill a filesystem, so check space before starting.
    check_disk_space(
        "assembly",
        settings,
        [path for path in [args.reads_1, args.reads_2, *(args.long_reads or [])] if path],
        args.output,
    )
    env = env_for("assembly", settings)
    # metaMDBG and myloasm run in their opt-in env, checked now rather than when they are reached.
    # QUAST and the read scan stay in the module's env.
    long_spec = _long.ASSEMBLERS[long_assembler]
    long_env = env
    if args.long_reads and long_spec.env_key:
        long_env = optional_env_for(
            long_spec.env_key, settings, "--long-read-assembler %s" % long_assembler
        )
    # Kept before the read filter rewrites args.reads_1/args.reads_2, so --cleanup knows which
    # paths are the user's and which are this run's own copies.
    user_reads = [p for p in [args.reads_1, args.reads_2, *(args.long_reads or [])] if p]
    rec = start_run("assembly", args, env, settings, inputs=list(user_reads))

    ckpt = make_checkpoint(args.output)
    try:

        if output_existed():
            warning("%s already exists." % args.output)
        ensure_dir(args.output)

        spades_out = os.path.join(args.output, "metaspades")
        megahit_out = os.path.join(args.output, "megahit")
        # The long-read assembler's directory: flye/, metamdbg/ or myloasm/.
        flye_out = os.path.join(args.output, long_spec.out_dir)

        # Before any assembler, and only when asked for: the filtered pair replaces the one the
        # assemblers are given. `rec` keeps the raw paths, which is what a later `coverage` reads.
        filter_params = None
        # Whether a stage in this process wrote the reads the next stage assembles; that stage's
        # directory from an earlier attempt then describes other reads and is cleared.
        fresh_reads = False
        if args.filter_reads:
            filtered = os.path.join(args.output, FILTERED_READS_DIR)
            # The stage records what the filtered pair depends on, so a --resume at a different
            # --filter-k or --filter-target filters again instead of assembling the earlier pair.
            filter_params = _readfilter.stage_parameters([(args.reads_1, args.reads_2)], args)
            if ckpt.todo("filter_reads", params=filter_params):
                args.reads_1, args.reads_2 = _filter_reads(args, env, filtered, settings)
                ckpt.done("filter_reads")
                fresh_reads = True
            else:
                comm("skipping the read filter (already done; --resume)")
                args.reads_1 = os.path.join(filtered, _readfilter.OUT_1)
                args.reads_2 = os.path.join(filtered, _readfilter.OUT_2)

        # The format, graph and QUAST stages depend on which long-read assembler ran, so a --resume in the
        # same directory with another one redoes them. Short-read runs record nothing new.
        long_params = {"long_read_assembler": long_assembler} if do_flye else None
        # metaFlye keeps its checkpoint name, so a --resume of an earlier run finds it.
        long_stage = "flye" if long_assembler == "metaflye" else long_assembler
        if do_flye and ckpt.todo(long_stage):
            if long_assembler == "metaflye":
                _run_flye(args, env, flye_out, settings)
            else:
                _run_long_reads(args, long_env, flye_out, long_assembler)
            ckpt.done(long_stage)

        # The short-read stages record whether and how the reads were filtered, so a --resume that
        # adds, drops or changes the filter assembles again instead of keeping the earlier
        # assembly. A stage that runs makes every later stage's marker stale.
        reads_params = {"reads_filter": filter_params}
        assembled = False
        if do_metaspades and ckpt.todo("metaspades", params=reads_params):
            _start_over(ckpt, "metaspades", spades_out, fresh_reads)
            _run_metaspades(args, env, spades_out, settings)
            ckpt.done("metaspades")
            fresh_reads = assembled = True
        if hybrid and ckpt.todo("extract_leftovers", params=reads_params):
            _extract_unmapped(args, env, spades_out)
            ckpt.done("extract_leftovers")
            fresh_reads = assembled = True
        if do_megahit and ckpt.todo("megahit", params=reads_params):
            _start_over(ckpt, "megahit", megahit_out, fresh_reads)
            _run_megahit(args, env, megahit_out, spades_out, hybrid, settings)
            ckpt.done("megahit")
            assembled = True
        if assembled:
            for stage in ("keep_graph", "format", "quast"):
                ckpt.clear(stage)

        # Runs only with --keep-graph; without it the assemblers' output is left as is.
        if args.keep_graph and ckpt.todo("keep_graph", params=long_params):
            _keep_graphs(
                args,
                long_env if long_assembler == "metamdbg" else env,
                megahit_out,
                spades_out,
                flye_out,
                do_megahit,
                do_metaspades,
                do_flye,
                long_assembler=long_assembler,
            )
            ckpt.done("keep_graph")

        if ckpt.todo("format", params=long_params):
            _format_assembly(
                args,
                megahit_out,
                spades_out,
                do_megahit,
                do_metaspades,
                flye_out,
                do_flye,
                long_assembler=long_assembler,
            )
            ckpt.done("format")
        else:
            comm("skipping assembly formatting (already done; --resume)")

        if ckpt.todo("quast", params=long_params):
            announcement("RUNNING ASSEMBLY QC WITH QUAST")
            quast_out = os.path.join(args.output, "QUAST_out")
            run(
                fill_command(
                    QUAST,
                    threads=args.threads,
                    out=quast_out,
                    quast_min=QUAST_MIN_CONTIG,
                    assembly=os.path.join(args.output, "final_assembly.fasta"),
                ),
                env=env,
                tool="quast",
            )
            expect_produced(os.path.join(args.output, "final_assembly.fasta"), "final assembly")
            report = os.path.join(args.output, "assembly_report.html")
            if not dry_run():
                shutil.copyfile(os.path.join(quast_out, "report.html"), report)
                if not os.path.getsize(report):
                    error("Something went wrong with running QUAST. Exiting.")
            ckpt.done("quast")
        else:
            comm("skipping QUAST report (already done; --resume)")

        # Last, so the assembly, its report and any kept graph are already on disk. It also runs
        # on a --resume that skipped every stage, as --keep-graph does, so --cleanup can be added
        # to a finished assembly.
        if args.cleanup:
            _cleanup_run(args, ckpt, user_reads, megahit_out, spades_out, flye_out)

        announcement("ASSEMBLY PIPELINE COMPLETED SUCCESSFULLY!!!")
    finally:
        finish_run(rec, args.output)
    return 0


if __name__ == "__main__":
    import sys

    sys.exit(main(sys.argv[1:]))
