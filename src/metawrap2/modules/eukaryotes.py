"""MetaWrap2 eukaryotes: find the eukaryotic bins and score them with EukCC.

``bin_refinement`` scores every bin with CheckM2 and GUNC, which model prokaryotic genomes. This
module is opt-in and runs on a finished bin folder:

1. Tiara classifies the contigs, and each bin is called ``eukaryote`` when most of its classified
   base pairs are eukaryotic (``--min-eukaryotic-fraction``).
2. EukCC (``eukcc folder --no_merge``) estimates completeness and contamination of the eukaryotic
   bins only. Bins are not merged or changed.
3. With ``--gene-calls``, MetaEuk predicts proteins in the eukaryotic bins against METAEUK_DB.

The output is one table, ``eukaryotic_bins.tsv``, with a row per bin. CheckM2 results of the other
bins are not read or rewritten. See :mod:`metawrap2.eukaryotes` for the domain rule and the tiers.
"""

from __future__ import annotations

import argparse
import os
from typing import Dict, List, Optional, Tuple

from .. import eukaryotes as _euk
from ..cliformat import make_parser
from ..config import load_settings
from ..constants import FASTA_EXTENSIONS, TSV_SUFFIX
from ..io.seqio import contig_id, iter_fasta
from ..progress import bar
from ._common import (
    absolutize_paths,
    announcement,
    check_fasta,
    comm,
    dry_run,
    ensure_dir,
    error,
    fill_command,
    finish_run,
    list_bins,
    make_checkpoint,
    optional_env_for,
    require_nonempty_dir,
    resolve_threads,
    run,
    start_run,
    threads_arg,
    validate_inputs,
    warning,
)

# ─── COMMANDS (edit flags here) ──────────────────────────────────────────────────────────
# Tiara writes one row per sequence of at least -m bp. --probabilities is not set, so the table has
# the three columns eukaryotes.TIARA_COLUMNS describes.
TIARA = "tiara -i {input} -o {output} -t {threads} -m {min_length}"
# eukcc folder scores every .fa in the folder. --no_merge stops it from merging bins, which would
# write new bins this module does not track.
EUKCC = "eukcc folder --out {outdir} --db {db} --threads {threads} --no_merge {bins}"
# MetaEuk takes a protein FASTA or an MMseqs2 database as the reference. Writes {prefix}.fas
# (proteins), {prefix}.codon.fas and {prefix}.headersMap.tsv.
METAEUK = "metaeuk easy-predict {input} {db} {prefix} {tmp} --threads {threads}"
# ─── CONSTANTS ───────────────────────────────────────────────────────────────────────────
#: One row per bin: base pairs by Tiara class, the domain call, and EukCC's scores.
BIN_TABLE = "eukaryotic_bins" + TSV_SUFFIX
#: Where each tool's own output is kept.
TIARA_DIR = "tiara"
EUKCC_DIR = "eukcc"
METAEUK_DIR = "metaeuk"
# ───────────────────────────────────────────────────────────────────────────────────────────


def _parse_args(argv: List[str]) -> argparse.Namespace:
    p = make_parser(
        prog="metawrap2 eukaryotes",
        usage="metawrap2 eukaryotes [options] -b bin_folder -o output_dir",
        description="Find the eukaryotic bins with Tiara and score them with EukCC.",
    )
    p.add_argument("-b", "--bins", required=True, help="a bin folder")
    p.add_argument("-o", "--output", required=True, help="output directory")
    p.add_argument(
        "-a",
        "--assembly",
        help="the assembly the bins came from. Tiara then classifies all of it, and the log "
        "reports how much eukaryotic sequence is in no eukaryotic bin",
    )
    threads_arg(p)
    p.add_argument(
        "--min-eukaryotic-fraction",
        type=float,
        default=_euk.DEFAULT_MIN_EUKARYOTIC_FRACTION,
        metavar="F",
        help="call a bin eukaryotic when more than this fraction of its classified bp is "
        "eukaryotic or organellar, 0-1 (default: %(default)s, a simple majority)",
    )
    p.add_argument(
        "--eukcc-db",
        help="path to the EukCC database directory (default: EUKCC_DB from metawrap2.toml)",
    )
    p.add_argument(
        "--gene-calls",
        action="store_true",
        help="also predict proteins in the eukaryotic bins with MetaEuk",
    )
    p.add_argument(
        "--metaeuk-db",
        help="MetaEuk reference, a protein FASTA or MMseqs2 database (default: METAEUK_DB from "
        "metawrap2.toml). Used with --gene-calls",
    )
    p.add_argument("--config", help="path to metawrap2.toml")
    args = p.parse_args(argv)
    if not 0.0 <= args.min_eukaryotic_fraction < 1.0:
        p.error("--min-eukaryotic-fraction must be at least 0 and below 1")
    return args


def _database(path: Optional[str], settings, key: str, what: str, flag: str, install: str) -> str:
    """The database path from *flag* or the config; stops with how to get one if neither is set."""
    db = path or settings.db(key)
    if not db:
        error(
            "no %s database. Install it with 'metawrap2 install-db %s', which sets %s in "
            "metawrap2.toml, or pass %s." % (what, install, key, flag)
        )
    return db


def _bin_contigs(bins: str, names: List[str]) -> Dict[str, List[Tuple[str, int]]]:
    """``{bin stem: [(contig_id, length), ...]}`` for every bin in the folder."""
    return {
        _euk.bin_stem(name): [
            (contig_id(header), len(seq)) for header, seq in iter_fasta(os.path.join(bins, name))
        ]
        for name in names
    }


def _tiara_input(args, work: str, contigs: Dict[str, List[Tuple[str, int]]]) -> str:
    """The FASTA Tiara reads: the assembly, or every bin's contigs written into one file.

    The bins are concatenated so the model loads once. Contig ids are kept, which assumes no two
    bins share a contig id; bins from one assembly do not.
    """
    if args.assembly:
        return args.assembly
    path = os.path.join(work, "bin_contigs.fasta")
    if dry_run():
        return path
    with open(path, "w") as out:
        for name in sorted(contigs):
            out.writelines(
                ">%s\n%s\n" % (contig_id(header), seq)
                for header, seq in iter_fasta(_bin_path(args.bins, name))
            )
    return path


def _bin_path(folder: str, stem: str) -> str:
    for ext in FASTA_EXTENSIONS + tuple(e + ".gz" for e in FASTA_EXTENSIONS):
        path = os.path.join(folder, stem + ext)
        if os.path.isfile(path):
            return path
    return os.path.join(folder, stem)


def _stage_bins(args, work: str, stems: List[str]) -> str:
    """Link the eukaryotic bins into one folder, each as ``<bin>.fa``, for ``eukcc folder``.

    EukCC scores every FASTA in the folder it is given, and accepts .fa/.fna/.fasta only.
    """
    folder = os.path.join(work, "eukaryotic_bins")
    ensure_dir(folder)
    for name in os.listdir(folder):
        os.remove(os.path.join(folder, name))
    for stem in stems:
        source = _bin_path(args.bins, stem)
        suffix = ".fa.gz" if source.endswith(".gz") else ".fa"
        os.symlink(source, os.path.join(folder, stem + suffix))
    return folder


def _report_assembly(args, calls: Dict[str, str], eukaryotic_bins: List[str], contigs) -> None:
    """Log how much of the assembly's eukaryotic sequence is in a eukaryotic bin."""
    total = 0
    for header, seq in iter_fasta(args.assembly, desc="eukaryotes: reading the assembly"):
        call = calls.get(contig_id(header))
        if call in _euk.EUKARYOTIC_CLASSES or call in _euk.ORGANELLE_CLASSES:
            total += len(seq)
    binned = sum(
        size
        for stem in eukaryotic_bins
        for contig, size in contigs[stem]
        if calls.get(contig) in _euk.EUKARYOTIC_CLASSES | _euk.ORGANELLE_CLASSES
    )
    if not total:
        comm("Tiara found no eukaryotic contigs in the assembly")
        return
    comm(
        "the assembly has %d bp of eukaryotic or organellar contigs (Tiara); %d bp (%.1f%%) of "
        "it is in eukaryotic bins" % (total, binned, 100.0 * binned / total)
    )


def main(argv: List[str]) -> int:
    args = _parse_args(argv)
    settings = load_settings(args.config)
    resolve_threads(args, settings)
    absolutize_paths(args, extra=["metaeuk_db", "eukcc_db"])

    checks = [
        (
            lambda path, what: require_nonempty_dir(path, what, FASTA_EXTENSIONS),
            args.bins,
            "bin folder (-b)",
        )
    ]
    if args.assembly:
        checks.append((check_fasta, args.assembly, "assembly (-a)"))
    validate_inputs("eukaryotes", checks)

    tiara_env = optional_env_for("tiara", settings, "eukaryotes")
    eukcc_env = optional_env_for("eukcc", settings, "eukaryotes")
    eukcc_db = _database(args.eukcc_db, settings, "EUKCC_DB", "EukCC", "--eukcc-db DIR", "eukcc")
    metaeuk_db = (
        _database(
            args.metaeuk_db, settings, "METAEUK_DB", "MetaEuk", "--metaeuk-db PATH", "metaeuk"
        )
        if args.gene_calls
        else None
    )
    inputs = [path for path in (args.bins, args.assembly) if path]
    rec = start_run("eukaryotes", args, tiara_env, settings, inputs=inputs)

    ckpt = make_checkpoint(args.output)
    try:
        announcement("BEGIN EUKARYOTES PIPELINE!")
        ensure_dir(args.output)
        work = os.path.join(args.output, "work_files")
        ensure_dir(work)
        names = list_bins(args.bins)
        if not names and not dry_run():
            error("No fasta input found (%s). Exiting." % "/".join(FASTA_EXTENSIONS))
        contigs = _bin_contigs(args.bins, names)
        comm("%d bin(s) to classify" % len(contigs))

        tiara_out = os.path.join(args.output, TIARA_DIR, "tiara.tsv")
        if ckpt.todo("tiara", params=args.assembly or ""):
            ensure_dir(os.path.dirname(tiara_out))
            rc = run(
                fill_command(
                    TIARA,
                    input=_tiara_input(args, work, contigs),
                    output=tiara_out,
                    threads=args.threads,
                    min_length=_euk.TIARA_MIN_LENGTH,
                ),
                env=tiara_env,
                tool="tiara",
                check=False,
            )
            if not dry_run() and (rc != 0 or not os.path.isfile(tiara_out)):
                error("Tiara failed, so no bin can be called eukaryotic. See the log above.")
            ckpt.done("tiara")
        else:
            comm("skipping Tiara (already done; --resume)")

        if dry_run():
            announcement("EUKARYOTES PIPELINE SUCCESSFULLY FINISHED!!!")
            return 0

        try:
            calls = _euk.parse_tiara(tiara_out)
        except ValueError as exc:
            error(str(exc))
        domains = {stem: _euk.bin_domain(stem, contigs[stem], calls) for stem in sorted(contigs)}
        fraction = args.min_eukaryotic_fraction
        eukaryotic = [s for s, d in domains.items() if d.domain(fraction) == _euk.EUKARYOTE]
        comm(
            "%d of %d bin(s) are eukaryotic (more than %g of classified bp; Tiara classifies "
            "contigs of at least %d bp)"
            % (len(eukaryotic), len(domains), fraction, _euk.TIARA_MIN_LENGTH)
        )
        if args.assembly:
            _report_assembly(args, calls, eukaryotic, contigs)

        scores: Dict[str, _euk.EukccScore] = {}
        if eukaryotic:
            eukcc_out = os.path.join(args.output, EUKCC_DIR)
            # The bins EukCC scores depend on the threshold, so a resume with another one reruns it.
            if ckpt.todo("eukcc", params=eukaryotic):
                staged = _stage_bins(args, work, eukaryotic)
                # Removed first, so a failed rerun does not leave the last run's scores behind.
                for table in (_euk.EUKCC_TABLE, _euk.EUKCC_POOR_TABLE):
                    if os.path.isfile(os.path.join(eukcc_out, table)):
                        os.remove(os.path.join(eukcc_out, table))
                rc = run(
                    fill_command(
                        EUKCC, outdir=eukcc_out, db=eukcc_db, threads=args.threads, bins=staged
                    ),
                    env=eukcc_env,
                    tool="eukcc",
                    check=False,
                )
                if rc != 0:
                    warning(
                        "EukCC failed. The table is still written, but the eukaryotic bins are "
                        "tier `unscored`."
                    )
                ckpt.done("eukcc")
            else:
                comm("skipping EukCC (already done; --resume)")
            scores = _euk.parse_eukcc(eukcc_out)
            missing = [s for s in eukaryotic if s not in scores]
            if missing:
                warning(
                    "EukCC reported nothing for %d eukaryotic bin(s) (%s); they are tier "
                    "`unscored`" % (len(missing), ", ".join(missing[:5]))
                )

        proteins: Dict[str, int] = {}
        if args.gene_calls and eukaryotic:
            metaeuk_root = os.path.join(args.output, METAEUK_DIR)
            ensure_dir(metaeuk_root)
            for stem in bar(eukaryotic, desc="metaeuk", unit=" bin", total=len(eukaryotic)):
                prefix = os.path.join(metaeuk_root, stem)
                rc = run(
                    fill_command(
                        METAEUK,
                        input=_bin_path(args.bins, stem),
                        db=metaeuk_db,
                        prefix=prefix,
                        tmp=os.path.join(work, "metaeuk_tmp", stem),
                        threads=args.threads,
                    ),
                    env=eukcc_env,
                    tool="metaeuk",
                    check=False,
                )
                if rc != 0:
                    warning("MetaEuk failed on %s; it has no protein count" % stem)
                    continue
                proteins[stem] = _euk.count_proteins(prefix + ".fas")

        rows = [
            _euk.bin_row(domains[stem], fraction, scores.get(stem), proteins.get(stem))
            for stem in sorted(domains)
        ]
        table = os.path.join(args.output, BIN_TABLE)
        _euk.write_table(table, rows)
        tiers: Dict[str, int] = {}
        for row in rows:
            if row["domain"] == _euk.EUKARYOTE:
                tiers[row["eukcc_quality_tier"]] = tiers.get(row["eukcc_quality_tier"], 0) + 1
        if tiers:
            comm("EukCC tiers: %s" % ", ".join("%d %s" % (n, t) for t, n in sorted(tiers.items())))
        comm("%d row(s) -> %s" % (len(rows), table))
        announcement("EUKARYOTES PIPELINE SUCCESSFULLY FINISHED!!!")
    finally:
        finish_run(rec, args.output)
    return 0


if __name__ == "__main__":
    import sys

    sys.exit(main(sys.argv[1:]))
