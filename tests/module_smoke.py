#!/usr/bin/env python3
"""Run every module, and the flags the docs describe, on the committed tiny fixture.

Driven by .github/workflows/module-smoke.yml, one job per group of modules that share their
conda environments:

    python tests/module_smoke.py --list-groups          # the matrix
    python tests/module_smoke.py --group bins --envs    # modules whose envs the group installs
    python tests/module_smoke.py --group bins --dbs     # databases the group installs
    python tests/module_smoke.py --group bins -w work   # run the group's cases

Each case runs ``metawrap2 <module> ...`` and checks the outputs: the module's declared results
(:data:`metawrap2.outputs.MODULE_OUTPUTS`, which the run also enforces before recording success)
and the extra files the case's flags add. Every check names the file, its expected header and
whether rows are required. With ``--dry-run`` each case only plans its commands, which checks the
argument wiring without any tool installed.

Not collected by pytest (no ``test_`` prefix); tests/test_module_smoke_plan.py checks that the
plan covers every module.
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import random
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "src"))

from metawrap2 import outputs as _outputs
from metawrap2.outputs import DIR, TABLE, Output

FIXTURE = os.path.join(ROOT, "benchmarks", "fixtures", "tiny")


@dataclass(frozen=True)
class Case:
    """One ``metawrap2 <module>`` invocation and what it must leave behind."""

    name: str
    module: str
    #: Arguments after the module name. ``{w}`` is the work directory, ``{out}`` this case's -o.
    argv: Tuple[str, ...]
    #: Checked as well as the module's declared outputs, for files a flag adds.
    extra: Tuple[Output, ...] = ()
    #: Names of cases whose output this one reads; it is reported as not run if one failed.
    after: Tuple[str, ...] = ()


@dataclass
class Group:
    """Cases that share their conda environments, run in order in one CI job."""

    name: str
    #: Names passed to ``metawrap2 install-env``: modules, or OPTIONAL_ENVS keys.
    envs: Tuple[str, ...]
    cases: List[Case] = field(default_factory=list)
    #: Databases passed to ``metawrap2 install-db --small``.
    dbs: Tuple[str, ...] = ()
    #: pip extras the in-process modules of this group need.
    extras: Tuple[str, ...] = ()


R1 = "{w}/reads/tiny_1.fastq"
R2 = "{w}/reads/tiny_2.fastq"
ASM = "{w}/assembly.fa"
BINS = "{w}/gold_bins"


def _c(name: str, module: str, *argv: str, extra: Sequence[Output] = (), after=()) -> Case:
    return Case(name, module, tuple(argv), tuple(extra), tuple(after))


GROUPS: List[Group] = [
    Group(
        "reads",
        # mw2norm: the read filter behind filter_reads and assembly --filter-reads.
        envs=("read_qc", "mw2norm"),
        cases=[
            _c("read_qc", "read_qc", "-1", R1, "-2", R2, "-o", "{out}", "--skip-bmtagger"),
            _c(
                "read_qc-fastp",
                "read_qc",
                "-1",
                R1,
                "-2",
                R2,
                "-o",
                "{out}",
                "--skip-bmtagger",
                "--trimmer",
                "fastp",
                "--fastp-quality-trim",
                extra=[Output("final_pure_reads_2.fastq"), Output("post-QC_report", DIR)],
            ),
            _c(
                "read_qc-trim-galore-cleanup",
                "read_qc",
                "-1",
                R1,
                "-2",
                R2,
                "-o",
                "{out}",
                "--skip-bmtagger",
                "--trimmer",
                "trim-galore",
                "--cleanup",
                "--skip-pre-qc-report",
            ),
            _c("filter_reads", "filter_reads", "-1", R1, "-2", R2, "-o", "{out}"),
            _c("assembly-megahit", "assembly", "-1", R1, "-2", R2, "-o", "{out}", "--megahit"),
            _c(
                "assembly-keep-graph",
                "assembly",
                "-1",
                R1,
                "-2",
                R2,
                "-o",
                "{out}",
                "--keep-graph",
                extra=[Output("assembly_graph.megahit.fastg")],
            ),
            _c(
                "assembly-filter-reads",
                "assembly",
                "-1",
                R1,
                "-2",
                R2,
                "-o",
                "{out}",
                "--filter-reads",
                extra=[Output("filtered_reads", DIR)],
            ),
            _c("nonpareil", "nonpareil", "-r", R1, "-o", "{out}"),
            _c("nonpareil-kmer", "nonpareil", "-r", R1, "-o", "{out}", "--kernel", "kmer"),
            _c(
                "nonpareil-alignment",
                "nonpareil",
                "-r",
                R1,
                "-o",
                "{out}",
                "--kernel",
                "alignment",
                "--seed",
                "1",
            ),
        ],
    ),
    Group(
        "bins",
        envs=("binning", "group_samples"),
        extras=("stats",),
        cases=[
            _c(
                "binning-metabat2",
                "binning",
                "-a",
                ASM,
                "-o",
                "{out}",
                "-1",
                R1,
                "-2",
                R2,
                "--metabat2",
                extra=[
                    Output("work_files/contig_depth.txt", TABLE, header=("contigName", "contigLen"))
                ],
            ),
            _c(
                "binning-maxbin2",
                "binning",
                "-a",
                ASM,
                "-o",
                "{out}",
                "-1",
                R1,
                "-2",
                R2,
                "--maxbin2",
                # MaxBin2 finds too few marker genes on the tiny fixture and stops with "the dataset
                # cannot be binned"; since 2.1.12 that leaves an empty set and the run succeeds
                # (GitHub issue 15), which is the path this case now exercises.
                extra=[
                    Output(
                        "maxbin2_bins",
                        DIR,
                        allow_empty="too few marker genes on the tiny fixture, an empty set by design",
                    )
                ],
            ),
            _c(
                "binning-concoct",
                "binning",
                "-a",
                ASM,
                "-o",
                "{out}",
                "-1",
                R1,
                "-2",
                R2,
                "--concoct",
                extra=[Output("concoct_bins", DIR)],
            ),
            _c(
                "binning-keep-bams",
                "binning",
                "-a",
                ASM,
                "-o",
                "{out}",
                "-1",
                R1,
                "-2",
                R2,
                "--metabat2",
                "--keep-bams",
                extra=[Output("work_files/*.bam")],
            ),
            _c("coverage", "coverage", "-a", "tiny=" + ASM, "-o", "{out}", "-1", R1, "-2", R2),
            _c(
                "coverage-split-bams",
                "coverage",
                "-a",
                "tiny=" + ASM,
                "-o",
                "{out}",
                "-1",
                R1,
                "-2",
                R2,
                "--split-bams",
                "--keep-catalogue",
                extra=[Output("bams", DIR)],
            ),
            _c(
                "binning-depth",
                "binning",
                "-a",
                ASM,
                "-o",
                "{out}",
                "--metabat2",
                "--depth",
                "{w}/out/coverage/depth/tiny.txt",
                after=("coverage",),
            ),
            _c(
                "quant_bins-sylph",
                "quant_bins",
                "-b",
                BINS,
                "-o",
                "{out}",
                R1,
                R2,
                extra=[Output("sylph_profile.tsv")],
            ),
            _c(
                "quant_bins-salmon",
                "quant_bins",
                "-b",
                BINS,
                "-o",
                "{out}",
                "-a",
                ASM,
                "--quantifier",
                "salmon",
                R1,
                R2,
            ),
            _c(
                "quant_bins-depth",
                "quant_bins",
                "-b",
                BINS,
                "-o",
                "{out}",
                "--quantifier",
                "depth",
                "--depth",
                "{w}/out/coverage/depth/tiny.txt",
                extra=[Output("bin_depth_details.tsv", TABLE)],
                after=("coverage",),
            ),
            _c("dereplicate", "dereplicate", "-b", BINS, "-o", "{out}", extra=[Output("ani.tsv")]),
            _c(
                "dereplicate-copy-ani",
                "dereplicate",
                "-b",
                BINS,
                "-b",
                "{w}/gold_bins_b",
                "-o",
                "{out}",
                "--copy",
                "--ani",
                "95",
                "--min-aligned-fraction",
                "0.2",
            ),
            _c(
                "group_samples",
                "group_samples",
                "-o",
                "{out}",
                "{w}/reads/s1_1.fastq",
                "{w}/reads/s1_2.fastq",
                "{w}/reads/s2_1.fastq",
                "{w}/reads/s2_2.fastq",
                extra=[Output("grouping_stats.tsv", TABLE, header=("group", "samples"))],
            ),
            _c(
                "group_samples-k",
                "group_samples",
                "-o",
                "{out}",
                "-k",
                "1",
                "--ksize",
                "21",
                "{w}/reads/s1_1.fastq",
                "{w}/reads/s1_2.fastq",
                "{w}/reads/s2_1.fastq",
                "{w}/reads/s2_2.fastq",
            ),
            _c(
                "quantify_function",
                "quantify_function",
                "-o",
                "{out}",
                "-k",
                "{w}/kos.tsv",
                "-a",
                "{w}/out/quant_bins-sylph/bin_abundance_table.tsv",
                extra=[Output("ko_abundance_relative.tsv", TABLE, header=("sample", "feature"))],
                after=("quant_bins-sylph",),
            ),
            _c(
                "diff_abundance",
                "diff_abundance",
                "-o",
                "{out}",
                "-i",
                "{w}/long_table.tsv",
                "-g",
                "{w}/groups.tsv",
                extra=[
                    Output(
                        "differential_abundance_settings.tsv", TABLE, header=("setting", "value")
                    )
                ],
            ),
            _c(
                "diff_abundance-biom",
                "diff_abundance",
                "-o",
                "{out}",
                "-i",
                "{w}/long_table.tsv",
                "-g",
                "{w}/groups.tsv",
                "--biom",
                "--min-prevalence",
                "0.5",
            ),
        ],
    ),
    Group(
        "binqc",
        envs=("bin_refinement",),
        cases=[
            # --skip-checkm and --skip-gunc: see the CheckM2 and GUNC entries in the workflow.
            _c(
                "bin_refinement",
                "bin_refinement",
                "-o",
                "{out}",
                "-b",
                BINS + "," + "{w}/gold_bins_b",
                "--skip-checkm",
                "--skip-gunc",
            ),
        ],
    ),
    Group(
        "annotate",
        # quant_bins: `catalogue --quantify` maps reads to the catalogue with salmon, which lives in
        # quant_bins' env, not in annotate's.
        envs=("annotate", "pathways", "quant_bins"),
        dbs=("pfam", "kegg"),
        cases=[
            _c(
                "annotate-bins",
                "annotate",
                "-b",
                BINS,
                "-o",
                "{out}",
                extra=[Output("genes/*.faa")],
            ),
            _c("annotate-assembly", "annotate", "-a", ASM, "-o", "{out}"),
            _c(
                "annotate-bgc",
                "annotate",
                "-b",
                BINS,
                "-o",
                "{out}",
                "--bgc",
                extra=[
                    Output(
                        "gene_cluster_summary.tsv",
                        TABLE,
                        header=("genome",),
                        allow_empty="random fixture genomes have no gene cluster",
                    )
                ],
            ),
            _c(
                "annotate-pfam",
                "annotate",
                "-b",
                BINS,
                "-o",
                "{out}",
                "--pfam",
                extra=[
                    Output(
                        "pfam_architectures.tsv",
                        TABLE,
                        header=("genome", "gene"),
                        allow_empty="random fixture genomes may have no domain",
                    )
                ],
            ),
            _c(
                "catalogue",
                "catalogue",
                "-o",
                "{out}",
                "-d",
                "{w}/out/annotate-bins",
                extra=[Output("catalogue_summary.tsv", TABLE, header=("source",))],
                after=("annotate-bins",),
            ),
            _c(
                "catalogue-quantify",
                "catalogue",
                "-o",
                "{out}",
                "-d",
                "{w}/out/annotate-bins",
                "--identity",
                "0.95",
                "--coverage",
                "0.8",
                "--quantify",
                "tiny=%s,%s" % (R1, R2),
                "--unit",
                "reads",
                extra=[Output("gene_abundance.tsv", TABLE, header=("sample", "feature"))],
                after=("annotate-bins",),
            ),
            _c("annotate_bins", "annotate_bins", "-b", BINS, "-o", "{out}"),
            _c("pathways", "pathways", "-k", "{w}/kos.tsv", "-o", "{out}", "--skip-krona"),
            _c(
                "pathways-brite-krona",
                "pathways",
                "-k",
                "{w}/kos.tsv",
                "-o",
                "{out}",
                "--evidence",
                "all",
                extra=[
                    Output("hierarchy/genome_hierarchy.tsv", TABLE, header=("unit", "name")),
                    Output("hierarchy/krona/*.html"),
                ],
            ),
        ],
    ),
    Group(
        "comparative",
        envs=("pangenome",),
        cases=[
            _c(
                "pangenome",
                "pangenome",
                "-g",
                BINS,
                "-o",
                "{out}",
                "--min-genomes",
                "3",
                extra=[Output("pangenomes.tsv", TABLE, header=("group", "genomes"))],
            ),
            _c(
                "pangenome-msa",
                "pangenome",
                "-g",
                BINS,
                "-o",
                "{out}",
                "--min-genomes",
                "3",
                "--msa",
                extra=[Output("groups/*/msa", DIR)],
            ),
            _c(
                "phylogeny-fast",
                "phylogeny",
                "-a",
                "{w}/alignment.fasta",
                "-o",
                "{out}",
                "--fast",
                extra=[Output("trees/*.treefile")],
            ),
            _c(
                "phylogeny-iqtree",
                "phylogeny",
                "-a",
                "{w}/alignment.fasta",
                "-o",
                "{out}",
                "--replicates",
                "1000",
                "--support-threshold",
                "95",
                extra=[Output("trees/*.treefile")],
            ),
        ],
    ),
    Group(
        "strains",
        envs=("strains",),
        cases=[
            _c("strains", "strains", "-b", BINS, "-o", "{out}", "-r", "tiny=%s,%s" % (R1, R2)),
            _c(
                "strains-skip-compare",
                "strains",
                "-b",
                BINS,
                "-o",
                "{out}",
                "-r",
                "tiny=%s,%s" % (R1, R2),
                "--skip-compare",
                "--aligner",
                "bwa",
            ),
        ],
    ),
    Group(
        "amr",
        envs=("amr",),
        dbs=("amrfinder",),
        cases=[
            _c(
                "amr-bins",
                "amr",
                "-b",
                BINS,
                "-o",
                "{out}",
                extra=[
                    Output(
                        "amr_clusters.tsv",
                        TABLE,
                        header=("genome", "contig"),
                        allow_empty="random fixture genomes carry no resistance gene",
                    ),
                    Output(
                        "amrfinder_reports/*.tsv",
                        TABLE,
                        allow_empty="header only for a genome with no hit",
                    ),
                ],
            ),
            _c(
                "amr-assembly",
                "amr",
                "-a",
                ASM,
                "-o",
                "{out}",
                "--skip-hamronize",
                "--mobility-window",
                "5000",
            ),
        ],
    ),
]

#: Modules not run here, and why. Mirrored in the header of module-smoke.yml.
SKIPPED: Dict[str, str] = {
    "kraken2": "needs a Kraken2 database (8 GB even for the capped build)",
    "blobology": "needs NCBI nt (2 GB even for the small build) and the taxdump",
    "classify_bins": "needs NCBI nt and the taxdump, or GTDB-Tk's 110 GB reference",
    "viruses": "needs the geNomad (1.5 GB) and CheckV (6.4 GB) databases",
    "appraise": "needs the SingleM metapackage (2.2 GB download, 9.7 GB on disk)",
    "reassemble_bins": "needs reads SPAdes accepts; it cannot detect the quality encoding of the "
    "fixture's simulated reads and stops in read error correction, on every bin",
    "eukaryotes": "needs the EukCC database (6.2 GB download)",
}

#: Flags the docs describe that no case runs, and why.
SKIPPED_FLAGS: Dict[str, str] = {
    "binning --semibin2/--vamb/--comebin": "the learned binners need the 1.5 GB pytorch env and "
    "train for longer than the rest of the job on a CPU runner",
    "bin_refinement and reassemble_bins scoring": "CheckM2 needs its 1.7 GB database; the cases "
    "run with --skip-checkm, and GUNC (6.7 GB) with --skip-gunc",
    "read_qc host removal": "the bmtagger host index is 9 GB even for chr21",
    "annotate --kofam/--eggnog/--cazy/--bakta": "KOfam 1.5 GB, eggNOG 12 GB, dbCAN 7.4 GB, Bakta "
    "1.3 GB; pathways and quantify_function read a small KO table built from the fixture",
    "amr --rgi": "RGI needs its own env, solved fresh, for 4 MB of calls",
    "strains --backend tracs": "TRACS needs its own env, which has no lockfile",
    "assembly --metaspades": "SPAdes cannot detect the quality encoding of the fixture's simulated "
    "reads and stops in read error correction",
    "bin_refinement --consolidator dastool": "the fixture's genomes carry too few single-copy genes "
    "for DAS Tool, which stops with 'No single copy genes predicted'",
}


def group(name: str) -> Group:
    for g in GROUPS:
        if g.name == name:
            return g
    raise SystemExit("no smoke group %r (groups: %s)" % (name, ", ".join(g.name for g in GROUPS)))


# ── inputs built from the fixture ────────────────────────────────────────────────────────────


def _read_fasta(path: str) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    name, seq = None, []  # type: ignore[var-annotated]
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(seq)))
                name, seq = line[1:].split()[0], []
            elif line:
                seq.append(line)
    if name is not None:
        records.append((name, "".join(seq)))
    return records


def _write_fasta(path: str, records: Sequence[Tuple[str, str]]) -> None:
    with open(path, "w") as out:
        for name, seq in records:
            out.write(">%s\n" % name)
            out.writelines(seq[i : i + 70] + "\n" for i in range(0, len(seq), 70))


#: KOs of KEGG module M00001 (glycolysis), so pathways has a module to complete.
_KOS = ("K00844", "K01810", "K00850", "K01623", "K01803", "K00134", "K00927", "K01834", "K01689")


def prepare(work: str) -> None:
    """Write the inputs every case reads into *work*, from the committed fixture only."""
    os.makedirs(os.path.join(work, "reads"), exist_ok=True)
    for mate in ("1", "2"):
        src = os.path.join(FIXTURE, "reads", "sample_1_%s.fq.gz" % mate)
        dest = os.path.join(work, "reads", "tiny_%s.fastq" % mate)
        with gzip.open(src, "rb") as fin, open(dest, "wb") as fout:
            shutil.copyfileobj(fin, fout)
        # Two "samples" for group_samples, which needs more than one.
        for sample in ("s1", "s2"):
            shutil.copy(dest, os.path.join(work, "reads", "%s_%s.fastq" % (sample, mate)))
    shutil.copy(os.path.join(FIXTURE, "assembly.fa"), os.path.join(work, "assembly.fa"))

    # Gold-standard bins (one per genome) and a second set with genome_C split in two, so
    # bin_refinement has two different sets to consolidate.
    contigs = dict(_read_fasta(os.path.join(FIXTURE, "assembly.fa")))
    members: Dict[str, List[str]] = {}
    with open(os.path.join(FIXTURE, "gold_standard_binning.tsv")) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[0] in contigs:
                members.setdefault(parts[1], []).append(parts[0])
    for folder in ("gold_bins", "gold_bins_b"):
        os.makedirs(os.path.join(work, folder), exist_ok=True)
    for genome, names in sorted(members.items()):
        _write_fasta(
            os.path.join(work, "gold_bins", genome + ".fa"), [(n, contigs[n]) for n in names]
        )
        if genome == "genome_C":
            half = len(names) // 2
            for part, chunk in (("a", names[:half]), ("b", names[half:])):
                _write_fasta(
                    os.path.join(work, "gold_bins_b", "%s_%s.fa" % (genome, part)),
                    [(n, contigs[n]) for n in chunk],
                )
        else:
            _write_fasta(
                os.path.join(work, "gold_bins_b", genome + ".fa"), [(n, contigs[n]) for n in names]
            )

    # A KO table in annotate --kofam's layout, one gene per KO per genome.
    with open(os.path.join(work, "kos.tsv"), "w") as fh:
        fh.write("genome\tgene_id\tko\tscore\tthreshold\tevalue\tevidence\n")
        for genome in sorted(members):
            fh.writelines(
                "%s\t%s_%05d\t%s\t200\t100\t1e-50\tcurated\n" % (genome, genome, i, ko)
                for i, ko in enumerate(_KOS)
            )

    # A long feature table for diff_abundance: 8 samples in two groups, one feature shifted.
    rng = random.Random(1)
    samples = ["s%d" % i for i in range(1, 9)]
    with open(os.path.join(work, "groups.tsv"), "w") as fh:
        fh.write("sample\tgroup\n")
        for i, sample in enumerate(samples):
            fh.write("%s\t%s\n" % (sample, "control" if i < 4 else "treated"))
    with open(os.path.join(work, "long_table.tsv"), "w") as fh:
        fh.write("sample\tfeature\tvalue\tunit\n")
        for i, sample in enumerate(samples):
            for f in range(6):
                base = 100 + rng.randint(0, 20)
                if f == 0 and i >= 4:
                    base *= 8
                fh.write("%s\tfeature_%d\t%d\treads\n" % (sample, f, base))

    # A six-taxon nucleotide alignment for phylogeny, with a little signal.
    root = "".join(rng.choice("ACGT") for _ in range(600))
    taxa = []
    for t in range(6):
        seq = list(root)
        for pos in rng.sample(range(600), 20 + 15 * t):
            seq[pos] = rng.choice("ACGT")
        taxa.append(("taxon_%d" % t, "".join(seq)))
    _write_fasta(os.path.join(work, "alignment.fasta"), taxa)


# ── running and checking ─────────────────────────────────────────────────────────────────────


def _params(outdir: str) -> Dict[str, object]:
    """The parsed arguments the run recorded, for the declarations that depend on a flag."""
    try:
        with open(os.path.join(outdir, "run_config.json")) as fh:
            data = json.load(fh)
        params = data.get("parameters") if isinstance(data, dict) else None
        return params if isinstance(params, dict) else {}
    except (OSError, ValueError):
        return {}


def run_case(case: Case, work: str, threads: int, dry_run: bool, log_dir: str) -> Tuple[bool, str]:
    """Run one case; (passed, one-line detail)."""
    out = os.path.join(work, "out", case.name)
    argv = [a.format(w=work, out=out) for a in case.argv]
    cmd = ["metawrap2"] + (["--dry-run"] if dry_run else []) + [case.module] + argv
    if "-t" not in argv:
        cmd += ["-t", str(threads)]
    log = os.path.join(log_dir, case.name + ".log")
    started = time.time()
    with open(log, "w") as fh:
        fh.write("$ %s\n" % " ".join(cmd))
        fh.flush()
        rc = subprocess.call(cmd, stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
    took = time.time() - started
    if rc != 0:
        return False, "exited %d after %.0fs (log: %s)" % (rc, took, log)
    if dry_run:
        return True, "planned in %.0fs" % took
    params = _params(out)
    problems = _outputs.module_problems(case.module, out, params)
    problems += _outputs.check(case.extra, out, params)
    if problems:
        return False, "exited 0 but: " + "; ".join(problems)
    checked = len(_outputs.MODULE_OUTPUTS.get(case.module, [])) + len(case.extra)
    return True, "%d output declaration(s) checked, %.0fs" % (checked, took)


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--group", help="which group of cases to use")
    ap.add_argument("--list-groups", action="store_true", help="print the groups as JSON")
    ap.add_argument("--envs", action="store_true", help="print the group's install-env modules")
    ap.add_argument("--dbs", action="store_true", help="print the group's install-db names")
    ap.add_argument("--extras", action="store_true", help="print the group's pip extras")
    ap.add_argument("-w", "--work", help="work directory (created)")
    ap.add_argument("-t", "--threads", type=int, default=2)
    ap.add_argument("--only", nargs="*", help="run only these case names")
    ap.add_argument("--dry-run", action="store_true", help="plan each case, run no tool")
    args = ap.parse_args(argv)

    if args.list_groups:
        print(json.dumps([g.name for g in GROUPS]))
        return 0
    if not args.group:
        ap.error("--group is required")
    g = group(args.group)
    if args.envs:
        print(" ".join(g.envs))
        return 0
    if args.dbs:
        print(" ".join(g.dbs))
        return 0
    if args.extras:
        print(",".join(g.extras))
        return 0
    if not args.work:
        ap.error("-w/--work is required to run cases")

    work = os.path.abspath(args.work)
    log_dir = os.path.join(work, "logs")
    os.makedirs(log_dir, exist_ok=True)
    prepare(work)
    results: List[Tuple[str, str, str]] = []
    failed: set = set()
    for case in g.cases:
        if args.only and case.name not in args.only:
            continue
        blocked = [c for c in case.after if c in failed]
        if blocked:
            results.append(("NOT RUN", case.name, "needs %s, which failed" % ", ".join(blocked)))
            failed.add(case.name)
            continue
        ok, detail = run_case(case, work, args.threads, args.dry_run, log_dir)
        results.append(("PASS" if ok else "FAIL", case.name, detail))
        print("%-8s %-32s %s" % (results[-1][0], case.name, detail), flush=True)
        if not ok:
            failed.add(case.name)

    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary:
        with open(summary, "a") as fh:
            fh.write("## Module smoke: %s\n\n| result | case | detail |\n|---|---|---|\n" % g.name)
            for status, name, detail in results:
                fh.write("| %s | `%s` | %s |\n" % (status, name, detail.replace("|", "/")))
            fh.write("\n")
    bad = [r for r in results if r[0] != "PASS"]
    print("\n%d of %d case(s) passed in group %s" % (len(results) - len(bad), len(results), g.name))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
