"""The runner's command for a bin_refinement comparison: every input set, and the assembly."""

import os

from metawrap2.benchmark import runner as _runner
from metawrap2.benchmark.registry import Comparison, Variant


def test_every_bin_set_reaches_refinement_and_a_leftover_answer_does_not(tmp_path):
    """All bin sets are passed with --bins, a previous consolidated set is not, and -a is passed.

    The sets used to be zipped onto ("-A", "-B", "-C"), so with six binners only the three that
    sorted first were refined. DAS Tool needs the assembly (``-a``) and exits immediately without
    it.
    """
    binners = ("comebin", "concoct", "maxbin2", "metabat2", "semibin2", "vamb")
    for name in binners:
        (tmp_path / ("%s_bins" % name)).mkdir()
    (tmp_path / "metawrap_70_10_bins").mkdir()  # a previous refinement's output
    assembly = tmp_path / "asm.fa"
    assembly.write_text(">c1\nACGT\n")
    comparison = Comparison(name="consolidator", module="bin_refinement")
    variant = Variant(name="dastool", args=("--consolidator", "dastool"))
    inputs = _runner.Inputs(pairs=[], assembly=str(assembly), bins_from=str(tmp_path))
    argv = _runner.build_argv(comparison, variant, inputs, str(tmp_path / "out"), 4, 8)
    passed = {os.path.basename(argv[i + 1]) for i, tok in enumerate(argv) if tok == "-b"}
    assert passed == {"%s_bins" % name for name in binners}
    assert "metawrap_70_10_bins" not in passed
    assert argv[argv.index("-a") + 1] == str(assembly)


def test_a_grouping_arm_gets_every_sample_and_the_memory_grant(tmp_path):
    """`group_samples` is fed every selected sample at once, with -m.

    The grouping is a property of the cohort, so an arm given a subset answers a different
    question; and -m is what the groupers convert into the k-mer ceiling they work to, so without
    it every arm would plan for the whole machine.
    """
    comparison = Comparison(name="sample_grouping", module="group_samples")
    variant = Variant(name="linkage_k5", args=("--grouper", "linkage", "-k", "5"))
    pairs = [("s%d" % i, "s%d_1.fq" % i, "s%d_2.fq" % i) for i in range(3)]
    inputs = _runner.Inputs(pairs=pairs)
    argv = _runner.build_argv(comparison, variant, inputs, str(tmp_path / "out"), 4, 8)
    assert argv[-6:] == [path for _sample, r1, r2 in pairs for path in (r1, r2)]
    # The last -m, not `python -m metawrap2.cli`'s.
    assert argv[len(argv) - 1 - argv[::-1].index("-m") + 1] == "8"
    assert argv[argv.index("--grouper") + 1] == "linkage"
    assert argv[argv.index("-o") + 1] == str(tmp_path / "out")


# ── read preparation that can be interrupted ──────────────────────────────────────────────────


def _interleaved_dataset(root, samples=(1,)):
    """A committed interleaved dataset laid out as CAMI2 publishes one."""
    from metawrap2.benchmark.registry import Dataset, Remote

    for sample in samples:
        reads = os.path.join(root, "2017.12.04_18.56.22_sample_%d" % sample, "reads")
        os.makedirs(reads, exist_ok=True)
        with open(os.path.join(reads, "anonymous_reads.fq"), "w") as fh:
            fh.writelines(
                "@r%d/%d\nACGT\n+\nIIII\n" % (index, mate) for index in range(3) for mate in (1, 2)
            )
    return Dataset(
        name="probe",
        title="an interleaved stand-in",
        local="probe",
        local_root=root,
        samples=tuple(samples),
        reads_glob="*/reads/anonymous_reads.fq",
        reads_layout="interleaved",
        files=tuple(Remote(path="sample_%d.tar.gz" % s, sample=s) for s in samples),
    )


def test_an_interrupted_read_split_is_redone_rather_than_reused(tmp_path, monkeypatch):
    """A split killed halfway leaves nothing that the next run reads as finished.

    The mates were written straight to their final names, and the "already split" test was the
    existence of a non-empty r1. A split killed after 4 GB of a 10 GB sample was then reused, and
    every variant was measured for cost and accuracy on truncated, mate-mismatched reads.
    """
    dataset = _interleaved_dataset(str(tmp_path / "data"))
    work = tmp_path / "work"

    real = _runner._reads.deinterleave

    def die_halfway(path, out_r1, out_r2):
        with open(out_r1, "w") as fh:
            fh.write("@r0/1\nACGT\n+\nIIII\n")
        raise KeyboardInterrupt

    monkeypatch.setattr(_runner._reads, "deinterleave", die_halfway)
    try:
        _runner.prepare_reads(dataset, "", str(work), say=lambda _m: None)
    except KeyboardInterrupt:
        pass
    assert not os.path.exists(work / "reads" / "sample_1_1.fastq")
    assert not [name for name in os.listdir(work / "reads") if name.endswith(".part")]

    monkeypatch.setattr(_runner._reads, "deinterleave", real)
    said = []
    pairs = _runner.prepare_reads(dataset, "", str(work), say=said.append)
    assert [pair[0] for pair in pairs] == ["sample_1"]
    assert "splitting interleaved reads" in "\n".join(said)
    with open(pairs[0][1]) as fh:
        assert fh.read().count("@") == 3, "the whole sample, not the first record"

    # A finished split is reused, which is what the caching is for.
    said = []
    _runner.prepare_reads(dataset, "", str(work), say=said.append)
    assert "already split" in "\n".join(said)


def test_an_interrupted_coassembly_concatenation_is_redone_rather_than_reused(
    tmp_path, monkeypatch
):
    """A half-written coassembly file is non-empty and newer than its sources, so it looked current.

    The two mate files could also end up with different numbers of reads, which the assembler is
    not told about.
    """
    sources = []
    for sample in ("a", "b"):
        for mate in (1, 2):
            path = tmp_path / ("%s_%d.fastq" % (sample, mate))
            path.write_text("@%s%d\nACGT\n+\nIIII\n" % (sample, mate))
            sources.append(str(path))
    inputs = _runner.Inputs(
        pairs=[("a", sources[0], sources[1]), ("b", sources[2], sources[3])],
        assembly=None,
        bins_from=None,
    )
    work = tmp_path / "work"
    work.mkdir()

    real = _runner.shutil.copyfileobj

    def die_halfway(src, dest, length=0):
        dest.write(b"@partial\n")
        raise KeyboardInterrupt

    monkeypatch.setattr(_runner.shutil, "copyfileobj", die_halfway)
    try:
        _runner.prepare_coassembly(inputs, str(work), say=lambda _m: None)
    except KeyboardInterrupt:
        pass
    assert not os.path.exists(work / "coassembly_1.fastq")

    monkeypatch.setattr(_runner.shutil, "copyfileobj", real)
    said = []
    joined = _runner.prepare_coassembly(inputs, str(work), say=said.append)
    assert "concatenating" in "\n".join(said)
    with open(joined.pairs[0][1]) as fh:
        assert fh.read().count("@") == 2, "both samples' forward reads"


def test_a_sample_label_comes_from_the_nearest_path_component(tmp_path):
    """The file's own directory decides the label, not an ancestor that happens to match.

    Under ``--data /mnt/scratch/sample_2024/cami2_gi`` every read file resolved to ``sample_2024``:
    an interleaved dataset then refused to run, and a paired one got one label for every sample, so
    ``--max-samples 3`` kept everything.
    """
    root = tmp_path / "sample_2024" / "cami2_gi" / "extracted"
    for sample in (0, 1, 2):
        reads = root / ("2017.12.04_18.56.22_sample_%d" % sample) / "reads"
        reads.mkdir(parents=True)
        (reads / "anonymous_reads.fq").write_text("@r/1\nACGT\n+\nIIII\n")
        assert _runner._sample_label(str(reads / "anonymous_reads.fq")) == "sample_%d" % sample
