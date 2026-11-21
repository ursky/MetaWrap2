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
