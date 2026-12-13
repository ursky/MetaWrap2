"""``--cleanup``: what each module deletes, and what it must never delete.

The flag is off by default in every module, because the intermediates belong to whoever ran the
step. When it is given, three properties have to hold whatever the module:

- nothing another step reads goes, which is checked against the study driver's own plan rather
  than against a reading of the module;
- the path the user typed on the command line stays, even where the module copied it;
- a ``--dry-run`` removes nothing and says what it would have removed.

`metawrap2.cleanup` is the shared helper, and each module contributes a ``cleanup_targets``
function that names its own files.
"""

from __future__ import annotations

import os

import pytest

from metawrap2 import cleanup, command
from metawrap2.commands import run as driver
from metawrap2.modules import assembly, binning, coverage, read_qc, reassemble_bins


@pytest.fixture(autouse=True)
def _a_real_run():
    """Every test here is a real run unless it says otherwise; conftest restores the runner."""
    command.runner.configure(dry_run=False, resume=False, force=False)


def _write(path: str, size: int = 4096) -> str:
    """Write a file of *size* bytes, making its directory. Returns the path."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as handle:
        handle.write(b"x" * size)
    return path


# --- off by default ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "module,argv",
    [
        (read_qc, ["-1", "r1.fq", "-2", "r2.fq", "-o", "out"]),
        (assembly, ["-1", "r1.fq", "-2", "r2.fq", "-o", "out"]),
        (binning, ["-a", "asm.fa", "-o", "out", "--metabat2", "r_1.fastq", "r_2.fastq"]),
        (reassemble_bins, ["-b", "bins", "-o", "out", "-1", "r1.fq", "-2", "r2.fq"]),
    ],
)
def test_cleanup_is_off_unless_it_is_asked_for(module, argv):
    assert module._parse_args(argv).cleanup is False
    assert module._parse_args(argv + ["--cleanup"]).cleanup is True


def test_every_module_spells_the_flag_the_same_way():
    """One name and one meaning: the flag comes from the shared helper, never from a string."""
    assert cleanup.FLAG == "--cleanup"
    for module in (read_qc, assembly, binning, reassemble_bins):
        assert module._cleanup is cleanup


def test_the_driver_passes_the_flag_to_the_steps_that_have_something_to_remove(tmp_path):
    study = driver.Study(
        samples=[driver.Sample(name="A", r1="a_1.fq", r2="a_2.fq")],
        steps=("read_qc", "assembly", "binning", "bin_refinement", "reassemble_bins"),
    )
    layout = driver.Layout(str(tmp_path / "study"))
    steps = driver.with_cleanup(driver.plan_steps(study, layout))
    carried = {step.module for step in steps if cleanup.FLAG in step.argv}
    assert carried == {"read_qc", "assembly", "binning", "reassemble_bins"}
    # bin_refinement has no large intermediates of its own and is not handed a flag it lacks.
    refinement = next(step for step in steps if step.module == "bin_refinement")
    assert cleanup.FLAG not in refinement.argv
    # Planning twice over the same steps must not repeat the flag.
    again = driver.with_cleanup(steps)
    assert next(s for s in again if s.module == "assembly").argv.count(cleanup.FLAG) == 1


def test_adding_cleanup_to_a_resume_does_not_re_run_the_study(tmp_path):
    """The flag changes which intermediates survive, not what a step produces.

    In the resume key it would differ from the recorded run, and `Manifest.can_skip` would re-run
    every assembly and every binning step of a finished study to free some disk.
    """
    study = driver.Study(samples=[driver.Sample(name="A", r1="a_1.fq", r2="a_2.fq")])
    layout = driver.Layout(str(tmp_path / "study"))
    plain = {s.name: s.resume_key for s in driver.plan_steps(study, layout)}
    cleaned = {s.name: s.resume_key for s in driver.with_cleanup(driver.plan_steps(study, layout))}
    assert plain == cleaned


# --- nothing another step reads ---------------------------------------------------------------


def _module_targets(module: str, out: str) -> list:
    """One module's cleanup targets for a step whose ``-o`` is *out*."""
    if module == "read_qc":
        return read_qc.cleanup_targets(out, "A")
    if module == "assembly":
        return assembly.cleanup_targets(
            out,
            os.path.join(out, "megahit"),
            os.path.join(out, "metaspades"),
            os.path.join(out, "flye"),
        )
    if module == "binning":
        work = os.path.join(out, "work_files")
        for name in ("assembly.fa", "contig_depth.txt", "A.bam", "concoct_depth.txt"):
            _write(os.path.join(work, name))
        _write(os.path.join(work, "semibin2_out", "data.csv"))
        return binning.cleanup_targets(work)
    if module == "reassemble_bins":
        return reassemble_bins.cleanup_targets(out)
    if module == "coverage":
        # The catalogue-wide table only. The per-label tables split out of it are declared outputs
        # that the binning steps read, so this is the module whose target set most needs the
        # collision check below.
        _write(os.path.join(out, "catalogue_depth.txt"))
        return coverage.cleanup_targets(out)
    raise AssertionError("no cleanup targets known for %s" % module)


def _collides(target: str, declared: str) -> bool:
    """Whether removing *target* would take *declared* with it, or part of it."""
    target, declared = os.path.abspath(target), os.path.abspath(declared)
    return (
        target == declared
        or declared.startswith(target + os.sep)
        or target.startswith(declared + os.sep)
    )


@pytest.mark.parametrize("coassemble", [True, False])
def test_no_cleanup_target_is_a_file_another_step_declares(tmp_path, coassemble):
    """Checked against the plan, which is where a step's inputs and outputs are declared.

    `plan_steps` gives every step's ``inputs`` and ``outputs``, so this is the whole of what one
    step hands another. A target that is one of them, holds one of them, or sits inside one of
    them would break a later step or delete a result.
    """
    study = driver.Study(
        samples=[
            driver.Sample(name="A", r1="a_1.fq", r2="a_2.fq"),
            driver.Sample(name="B", r1="b_1.fq", r2="b_2.fq"),
        ],
        coassemble=coassemble,
        steps=driver.DEFAULT_STEPS if coassemble else driver.COHORT_STEPS + ("reassemble_bins",),
        groups={} if coassemble else {"A": "G", "B": "G"},
    )
    layout = driver.Layout(str(tmp_path / "study"))
    steps = driver.plan_steps(study, layout)
    declared = sorted({path for step in steps for path in step.inputs + step.outputs})
    assert declared, "the plan declares nothing, so this test would pass on nothing"

    for step in steps:
        if step.module not in driver.CLEANUP_MODULES:
            continue
        out = driver._option_value(step.argv, "-o", "--output")
        for target in _module_targets(step.module, out):
            for path in declared:
                assert not _collides(target, path), "%s would take %s" % (target, path)


def test_the_concatenated_reads_stay_because_two_steps_declare_them(tmp_path):
    """ALL_READS is the largest thing the driver writes, and it is not a cleanup target.

    `assembly` and `reassemble_bins` both declare it as an input, and `Manifest.can_skip` re-runs
    a step whose declared input is missing, so deleting it would trade the disk for a repeated
    co-assembly on the next --resume. The driver therefore deletes nothing itself.
    """
    study = driver.Study(samples=[driver.Sample(name="A", r1="a_1.fq", r2="a_2.fq")])
    layout = driver.Layout(str(tmp_path / "study"))
    steps = driver.with_cleanup(driver.plan_steps(study, layout))
    all_reads = os.path.join(layout.clean_reads, "ALL_READS_1.fastq")
    readers = [step.name for step in steps if all_reads in step.inputs]
    assert readers == ["assembly", "reassemble_bins"]


# --- the user's own files ---------------------------------------------------------------------


def test_the_input_path_is_kept_even_when_an_identical_copy_was_made(tmp_path):
    """The copy inside the output directory goes; the path the user typed stays.

    `binning` copies the assembly it was given into ``work_files/assembly.fa``. The two can hold
    the same bytes, so the decision is made on the path, not the contents.
    """
    given = _write(str(tmp_path / "reference" / "assembly.fa"))
    work = str(tmp_path / "out" / "work_files")
    copy = _write(os.path.join(work, "assembly.fa"))

    cleaner = cleanup.Cleaner(str(tmp_path / "out"), keep=[given])
    cleaner.remove(binning.cleanup_targets(work), "the binners' working data")

    assert os.path.isfile(given), "the assembly given with -a must survive"
    assert not os.path.exists(copy)


def test_an_input_inside_the_output_directory_is_refused(tmp_path, capsys):
    """``-o`` pointed at the directory the reads are in is the case the path check is for."""
    out = str(tmp_path / "out")
    reads = _write(os.path.join(out, "host_reads_1.fastq"))
    cleaner = cleanup.Cleaner(out, keep=[reads])

    cleaner.remove(read_qc.cleanup_targets(out, "A"), "the QC intermediates")

    assert os.path.isfile(reads)
    assert "not removed" in "".join(capsys.readouterr())


def test_nothing_outside_the_output_directory_can_be_a_target(tmp_path, capsys):
    outside = _write(str(tmp_path / "elsewhere" / "reads_1.fastq"))
    cleaner = cleanup.Cleaner(str(tmp_path / "out"))

    assert cleaner.refusal(outside) is not None
    assert cleaner.remove([outside], "a stray file") == 0
    assert os.path.isfile(outside)
    assert "outside" in "".join(capsys.readouterr())


def test_the_output_directory_itself_is_never_removed(tmp_path):
    out = str(tmp_path / "out")
    os.makedirs(out)
    assert cleanup.Cleaner(out).refusal(out) is not None
    cleanup.Cleaner(out).remove([out], "everything")
    assert os.path.isdir(out)


def test_a_symlink_is_left_alone_because_the_data_is_not_ours(tmp_path, capsys):
    """``binning --bams`` links supplied BAMs into work_files and must not delete them."""
    supplied = _write(str(tmp_path / "coverage" / "A.bam"))
    work = str(tmp_path / "out" / "work_files")
    os.makedirs(work)
    link = os.path.join(work, "A.bam")
    os.symlink(supplied, link)

    cleanup.Cleaner(str(tmp_path / "out")).remove(binning.cleanup_targets(work), "working data")

    assert os.path.islink(link) and os.path.isfile(supplied)
    assert "symlinked" in "".join(capsys.readouterr())


# --- what it says ------------------------------------------------------------------------------


def test_a_cleaned_run_reports_what_went_and_how_much_it_freed(tmp_path, capsys):
    out = str(tmp_path / "out")
    _write(os.path.join(out, "host_reads_1.fastq"), size=3 * 1024**2)
    _write(os.path.join(out, "host_reads_2.fastq"), size=1 * 1024**2)
    _write(os.path.join(out, "bmtagger_tmp", "scratch.bin"), size=2 * 1024**2)

    freed = cleanup.Cleaner(out).remove(
        read_qc.cleanup_targets(out, "A"), "the QC intermediates and the host reads"
    )

    assert freed == 6 * 1024**2
    # The banner wraps long lines, so the message is checked in pieces.
    said = "".join(capsys.readouterr())
    assert "2 file(s) and 1 directory(ies)" in said
    assert "6.0 MB" in said
    assert "the QC intermediates" in said


def test_a_target_that_has_already_gone_is_the_outcome_wanted(tmp_path, capsys):
    """A file removed by hand, or by an earlier run, must not fail a step whose work is written."""
    out = str(tmp_path / "out")
    kept = _write(os.path.join(out, "host_reads_1.fastq"), size=1024)
    missing = os.path.join(out, "host_reads_2.fastq")

    freed = cleanup.Cleaner(out).remove([kept, missing], "the host reads")

    assert freed == 1024
    assert "removed 1 file(s)" in "".join(capsys.readouterr())


def test_a_failure_to_delete_warns_and_the_run_goes_on(tmp_path, monkeypatch, capsys):
    out = str(tmp_path / "out")
    target = _write(os.path.join(out, "host_reads_1.fastq"))

    def refuse(_path):
        raise OSError(13, "Permission denied")

    monkeypatch.setattr(cleanup.os, "remove", refuse)
    assert cleanup.Cleaner(out).remove([target], "the host reads") == 0
    assert "could not remove" in "".join(capsys.readouterr())


def test_a_dry_run_removes_nothing_and_says_what_it_would_remove(tmp_path, capsys):
    out = str(tmp_path / "out")
    host = _write(os.path.join(out, "host_reads_1.fastq"), size=2 * 1024**2)
    command.runner.configure(dry_run=True)

    assert cleanup.Cleaner(out).remove(read_qc.cleanup_targets(out, "A"), "the host reads") == 0

    assert os.path.isfile(host)
    said = "".join(capsys.readouterr())
    assert "(dry run)" in said and "would remove" in said and "2.0 MB" in said


# --- per-module target sets -------------------------------------------------------------------


def test_the_assembly_keeps_its_results_and_drops_the_assemblers_work(tmp_path):
    out = str(tmp_path / "ASSEMBLY")
    keep = [
        _write(os.path.join(out, "final_assembly.fasta")),
        _write(os.path.join(out, "assembly_report.html")),
        _write(os.path.join(out, "assembly_graph.metaspades.gfa")),
        _write(os.path.join(out, "metaspades", "scaffolds.fasta")),
        _write(os.path.join(out, "metaspades", "spades.log")),
        _write(os.path.join(out, "metaspades", "assembly_graph_with_scaffolds.gfa")),
        _write(os.path.join(out, "megahit", "final.contigs.fa")),
        _write(os.path.join(out, "flye", "assembly.fasta")),
        _write(os.path.join(out, "QUAST_out", "report.html")),
    ]
    gone = [
        _write(os.path.join(out, "filtered_reads", "filtered_1.fastq.gz")),
        _write(os.path.join(out, "metaspades", "corrected", "reads.fastq.gz")),
        _write(os.path.join(out, "metaspades", "K55", "graph.gfa")),
        _write(os.path.join(out, "metaspades", "long_scaffolds.fasta")),
        _write(os.path.join(out, "metaspades", "before_rr.fasta")),
        _write(os.path.join(out, "metaspades", "unused_by_metaspades.fastq")),
        _write(os.path.join(out, "megahit", "intermediate_contigs", "k99.contigs.fa")),
        _write(os.path.join(out, "flye", "40-polishing", "contigs.fasta")),
    ]

    cleanup.Cleaner(out).remove(
        assembly.cleanup_targets(
            out,
            os.path.join(out, "megahit"),
            os.path.join(out, "metaspades"),
            os.path.join(out, "flye"),
        ),
        "the assemblers' intermediate files",
    )

    assert all(os.path.exists(path) for path in keep)
    assert not any(os.path.exists(path) for path in gone)


def test_the_filter_stage_is_marked_unfinished_when_its_pair_is_removed(tmp_path):
    """Its output is gone, so a later --resume has to filter again rather than assemble nothing.

    This is what `binning` does with the alignment stages when it discards the BAMs.
    """
    from metawrap2.checkpoint import Checkpoint

    out = str(tmp_path / "ASSEMBLY")
    _write(os.path.join(out, assembly.FILTERED_READS_DIR, "filtered_1.fastq.gz"))
    ckpt = Checkpoint(out, resume=True)
    ckpt.done("filter_reads")
    ckpt.done("megahit")
    args = assembly._parse_args(["-1", "r1.fq", "-2", "r2.fq", "-o", out, "--cleanup"])

    assembly._cleanup_run(
        args,
        ckpt,
        ["r1.fq", "r2.fq"],
        os.path.join(out, "megahit"),
        os.path.join(out, "metaspades"),
        os.path.join(out, "flye"),
    )

    assert not ckpt.finished("filter_reads")
    assert ckpt.finished("megahit"), "only the stage whose output went is cleared"


def test_binning_keeps_the_depth_table_so_a_resume_can_add_a_binner(tmp_path):
    """metaBAT2 and MaxBin2 read it, and it is small beside the alignments it was measured from.

    It is also what the benchmark runner hands `quant_bins --quantifier depth` instead of aligning
    the reads again (`metawrap2.benchmark.runner.depth_table_for`), so the path matters as well as
    the file.
    """
    from metawrap2.benchmark.runner import depth_table_for

    work = str(tmp_path / "out" / "work_files")
    table = _write(os.path.join(work, binning.DEPTH_TABLE))
    gone = [
        _write(os.path.join(work, "assembly.fa")),
        _write(os.path.join(work, "assembly_10K.fa")),
        _write(os.path.join(work, "concoct_depth.txt")),
        _write(os.path.join(work, "mb2_abund_list.txt")),
        _write(os.path.join(work, "comebin_out", "data_augmentation", "aug_0.fa")),
        _write(os.path.join(work, "vamb_out", "latent.npz")),
    ]

    cleanup.Cleaner(str(tmp_path / "out")).remove(
        binning.cleanup_targets(work), "the binners' working data"
    )

    assert os.path.isfile(table)
    assert depth_table_for(str(tmp_path / "out")) == table
    assert not any(os.path.exists(path) for path in gone)


def test_keep_bams_still_keeps_the_alignments_when_cleanup_is_given(tmp_path, capsys):
    """The two are not in conflict: ``--keep-bams`` is the narrower request and decides the BAMs.

    Without this, a study whose sheet asks binning for ``--keep-bams`` would either lose them to
    the driver's ``--cleanup`` or fail at the step.
    """
    out = str(tmp_path / "out")
    work = os.path.join(out, "work_files")
    bam = _write(os.path.join(work, "A.bam"))
    bai = _write(os.path.join(work, "A.bam.bai"))
    index = _write(os.path.join(work, "assembly.fa.bwt"))
    other = _write(os.path.join(work, "concoct_out", "clustering.csv"))
    args = binning._parse_args(
        ["-a", "asm.fa", "-o", out, "--metabat2", "--keep-bams", "--cleanup", "r_1.fastq"]
    )

    binning._cleanup_work_files(args, work)

    assert os.path.isfile(bam) and os.path.isfile(bai) and os.path.isfile(index)
    assert not os.path.exists(other)
    assert "--keep-bams was given with --cleanup" in "".join(capsys.readouterr())


def test_without_keep_bams_the_alignments_are_targets_too(tmp_path):
    work = str(tmp_path / "out" / "work_files")
    bam = _write(os.path.join(work, "A.bam"))
    index = _write(os.path.join(work, "assembly.fa.bwt"))

    targets = binning.cleanup_targets(work, keep_bams=False)

    assert bam in targets and index in targets
    assert binning.cleanup_targets(work, keep_bams=True) == []


def test_read_qc_drops_the_host_reads_and_keeps_the_clean_ones(tmp_path):
    out = str(tmp_path / "READ_QC" / "A")
    clean = [
        _write(os.path.join(out, "final_pure_reads_1.fastq")),
        _write(os.path.join(out, "final_pure_reads_2.fastq")),
        _write(os.path.join(out, "fastp.json")),
        _write(os.path.join(out, "post-QC_report", "report.html")),
    ]
    gone = [
        _write(os.path.join(out, "host_reads_1.fastq")),
        _write(os.path.join(out, "host_reads_2.fastq")),
        _write(os.path.join(out, "trimmed_1.fastq")),
        _write(os.path.join(out, "A_deinterleaved_1.fastq")),
        _write(os.path.join(out, "A.bmtagger.list")),
    ]

    cleanup.Cleaner(out).remove(read_qc.cleanup_targets(out, "A"), "the QC intermediates")

    assert all(os.path.exists(path) for path in clean)
    assert not any(os.path.exists(path) for path in gone)


def test_the_reassembly_drops_its_work_files_and_its_copy_of_the_bins(tmp_path):
    out = str(tmp_path / "BIN_REASSEMBLY")
    given_bins = _write(str(tmp_path / "bins" / "bin.1.fa"))
    keep = [
        _write(os.path.join(out, "reassembled_bins", "bin.1.fa")),
        _write(os.path.join(out, "reassembled_bins.stats.tsv")),
        _write(os.path.join(out, "original_bins.stats.tsv")),
        _write(os.path.join(out, "reassembly_results.png")),
    ]
    gone = [
        _write(os.path.join(out, "work_files", "reads_for_reassembly", "bin.1.strict_1.fastq")),
        _write(os.path.join(out, "work_files", "reassemblies", "bin.1.strict", "scaffolds.fasta")),
        _write(os.path.join(out, "work_files", "binned_assembly", "assembly.fa.bwt")),
        _write(os.path.join(out, "original_bins", "bin.1.fa")),
    ]

    cleanup.Cleaner(out, keep=[str(tmp_path / "bins")]).remove(
        reassemble_bins.cleanup_targets(out), "the reassembly's working data"
    )

    assert os.path.isfile(given_bins), "the folder given with -b must survive"
    assert all(os.path.exists(path) for path in keep)
    assert not any(os.path.exists(path) for path in gone)


# --- measuring ---------------------------------------------------------------------------------


def test_a_tree_is_measured_without_counting_what_a_link_points_at(tmp_path):
    tree = str(tmp_path / "work")
    _write(os.path.join(tree, "a.bam"), size=1024)
    _write(os.path.join(tree, "nested", "b.bam"), size=2048)
    outside = _write(str(tmp_path / "big.bam"), size=1024**2)
    os.symlink(outside, os.path.join(tree, "linked.bam"))

    assert cleanup.tree_size(tree) == 3072
    assert cleanup.tree_size(os.path.join(tree, "linked.bam")) == 0
    assert cleanup.tree_size(os.path.join(tree, "gone.bam")) == 0
