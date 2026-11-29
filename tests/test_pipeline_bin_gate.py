"""`metawrap2 run` hands the steps after refinement only the bins meeting -c/-x.

``bin_refinement`` delivers every bin its consolidator chose, and the refiner, its default, applies
no completeness gate, so its folder holds bins below ``-c``. Passing that folder straight on would
change what a pipeline reassembles, quantifies and dereplicates without anyone asking for it. The
driver writes a gated folder beside it (`gate_refined_bins`) and passes that on; the module's own
folder keeps the full set under its own name.
"""

from __future__ import annotations

import os

from metawrap2.commands import run as driver
from metawrap2.constants import BIN_EXTENSION, STATS_SUFFIX

COASSEMBLY_SHEET = """
[settings]
coassemble = true
steps = ["binning", "bin_refinement", "reassemble_bins", "quant_bins"]

[modules]
binning = "--metabat2 --semibin2"
bin_refinement = "-c 70 -x 10"

[[samples]]
name = "A"
r1 = "raw/A_1.fastq.gz"
r2 = "raw/A_2.fastq.gz"
"""

COHORT_SHEET = """
[settings]
coassemble = false
steps = ["binning", "bin_refinement", "dereplicate", "quant_bins"]

[modules]
binning = "--metabat2 --semibin2"
bin_refinement = "-c 70 -x 10"

[[samples]]
name = "A"
r1 = "raw/A_1.fastq.gz"
r2 = "raw/A_2.fastq.gz"

[[samples]]
name = "B"
r1 = "raw/B_1.fastq.gz"
r2 = "raw/B_2.fastq.gz"
"""

#: (completeness, contamination) per delivered bin, as the refiner leaves them: a
#: clean genome, one below -c because -c is not a gate under it, and one above -x.
DELIVERED = [
    ("bin_001", 95.0, 1.0),  # passes
    ("bin_002", 12.2, 0.5),  # below -c 70, which the refiner does not gate on
    ("bin_003", 88.0, 24.0),  # above -x 10
    ("bin_004", 71.0, 9.9),  # passes, just
]


def _sheet(tmp_path, body, name="samples.toml"):
    path = tmp_path / name
    path.write_text(body)
    return str(path)


def _write_refined_set(directory, rows=DELIVERED):
    """Write a bin folder and its stats table, as bin_refinement leaves them."""
    os.makedirs(directory, exist_ok=True)
    lines = ["bin\tcompleteness\tcontamination\tGC\tlineage\tN50\tsize\n"]
    for stem, comp, cont in rows:
        with open(os.path.join(directory, stem + BIN_EXTENSION), "w") as fh:
            fh.write(">%s_contig\nACGT\n" % stem)
        lines.append("%s\t%.2f\t%.2f\t0.5\tBacteria\t1000\t2000\n" % (stem, comp, cont))
    with open(directory + STATS_SUFFIX, "w") as fh:
        fh.writelines(lines)


def _bins_in(directory):
    return sorted(
        os.path.splitext(f)[0] for f in os.listdir(directory) if f.endswith(BIN_EXTENSION)
    )


def test_the_pipeline_passes_on_only_the_bins_meeting_the_thresholds(tmp_path):
    """The gated folder holds the passing bins; the module's folder still holds all of them."""
    study = driver.load_sheet(_sheet(tmp_path, COASSEMBLY_SHEET))
    layout = driver.Layout(str(tmp_path / "study"))
    comp, cont = driver._quality_thresholds(study)
    assert (comp, cont) == (70, 10)

    refined = layout.refined_bins(comp, cont)
    _write_refined_set(refined)
    driver.gate_refined_bins(layout, study, dry_run=False)

    gated = layout.passing_bins(comp, cont)
    assert _bins_in(gated) == [
        "bin_001",
        "bin_004",
    ], "the gated folder is not the set meeting -c 70 -x 10: %s" % _bins_in(gated)
    # The module's own output is untouched, under its own name.
    assert _bins_in(refined) == ["bin_001", "bin_002", "bin_003", "bin_004"]
    assert os.path.basename(refined) == "metawrap_70_10_bins"

    # The gated folder carries its own stats table, holding exactly its own bins.
    with open(gated + STATS_SUFFIX) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    assert rows[0][0] == "bin"
    assert [r[0] for r in rows[1:]] == ["bin_001", "bin_004"]
    # Names are kept, so a gated bin is the same bin under the same name in the refined folder.
    for stem in _bins_in(gated):
        with open(os.path.join(gated, stem + BIN_EXTENSION)) as fh:
            copied = fh.read()
        with open(os.path.join(refined, stem + BIN_EXTENSION)) as fh:
            assert copied == fh.read()


def test_the_downstream_steps_read_the_gated_folder(tmp_path):
    """Planning, not the filesystem: every step after refinement is given the gated path."""
    study = driver.load_sheet(_sheet(tmp_path, COASSEMBLY_SHEET))
    layout = driver.Layout(str(tmp_path / "study"))
    steps = driver.plan_steps(study, layout)
    comp, cont = driver._quality_thresholds(study)
    gated = layout.passing_bins(comp, cont)
    refined = layout.refined_bins(comp, cont)

    reassemble = next(s for s in steps if s.name == "reassemble_bins")
    assert reassemble.argv[reassemble.argv.index("-b") + 1] == gated
    assert refined not in reassemble.argv

    # bin_refinement still declares its own folder as its output, so --resume checks that.
    refinement = next(s for s in steps if s.name == "bin_refinement")
    assert refinement.outputs == [refined]


def test_a_cohort_dereplicates_the_gated_folders(tmp_path):
    """The same gate per co-assembly group, which is what dereplicate is handed."""
    study = driver.load_sheet(_sheet(tmp_path, COHORT_SHEET))
    layout = driver.Layout(str(tmp_path / "study"))
    comp, cont = driver._quality_thresholds(study)
    for group in ("A", "B"):
        _write_refined_set(layout.sample_refined_bins(group, comp, cont))
    driver.gate_refined_bins(layout, study, dry_run=False)

    steps = driver.plan_steps(study, layout)
    argv = next(s.argv for s in steps if s.name == "dereplicate")
    for group in ("A", "B"):
        gated = layout.sample_passing_bins(group, comp, cont)
        assert gated in argv
        assert layout.sample_refined_bins(group, comp, cont) not in argv
        assert _bins_in(gated) == ["bin_001", "bin_004"]


def test_the_gate_is_the_same_whichever_consolidator_ran(tmp_path):
    """The gate reads the delivered stats, so it does not depend on how the bins were chosen.

    The two consolidators leave different bins behind: the strict refiner delivers nothing outside
    -c/-x already, the refiner delivers bins below -c. The gate applies one rule to both, so a
    pipeline run hands on the same thing either way: the bins that meet the thresholds.
    """
    study = driver.load_sheet(_sheet(tmp_path, COHORT_SHEET))
    layout = driver.Layout(str(tmp_path / "study"))
    comp, cont = driver._quality_thresholds(study)

    # Group A stands in for a --consolidator strict-refiner run: everything it delivered passes.
    gated_run = [row for row in DELIVERED if row[1] > comp and row[2] < cont]
    _write_refined_set(layout.sample_refined_bins("A", comp, cont), gated_run)
    # Group B stands in for the refiner: the same passing bins plus the ones it does not gate out.
    _write_refined_set(layout.sample_refined_bins("B", comp, cont), DELIVERED)

    driver.gate_refined_bins(layout, study, dry_run=False)

    from_gated = _bins_in(layout.sample_passing_bins("A", comp, cont))
    from_default = _bins_in(layout.sample_passing_bins("B", comp, cont))
    assert from_gated == from_default == ["bin_001", "bin_004"]
    # And the gate is a no-op on a set that was already gated: nothing is dropped from group A.
    assert from_gated == _bins_in(layout.sample_refined_bins("A", comp, cont))


def test_the_gate_drops_a_bin_that_no_longer_passes_on_a_rerun(tmp_path):
    """The gated folder is rebuilt, not added to, so a stale bin cannot survive a re-run."""
    study = driver.load_sheet(_sheet(tmp_path, COASSEMBLY_SHEET))
    layout = driver.Layout(str(tmp_path / "study"))
    comp, cont = driver._quality_thresholds(study)
    refined = layout.refined_bins(comp, cont)

    _write_refined_set(refined)
    driver.gate_refined_bins(layout, study, dry_run=False)
    assert _bins_in(layout.passing_bins(comp, cont)) == ["bin_001", "bin_004"]

    # A re-run of refinement whose bin_004 now scores below the thresholds.
    rerun = [row if row[0] != "bin_004" else ("bin_004", 40.0, 9.9) for row in DELIVERED]
    _write_refined_set(refined, rerun)
    driver.gate_refined_bins(layout, study, dry_run=False)
    assert _bins_in(layout.passing_bins(comp, cont)) == ["bin_001"]


def test_a_refined_set_with_no_stats_is_passed_on_whole(tmp_path, capsys):
    """--skip-checkm leaves nothing to gate on, so the next steps still get a folder."""
    study = driver.load_sheet(_sheet(tmp_path, COASSEMBLY_SHEET))
    layout = driver.Layout(str(tmp_path / "study"))
    comp, cont = driver._quality_thresholds(study)
    refined = layout.refined_bins(comp, cont)
    _write_refined_set(refined)
    os.remove(refined + STATS_SUFFIX)

    driver.gate_refined_bins(layout, study, dry_run=False)
    assert _bins_in(layout.passing_bins(comp, cont)) == _bins_in(refined)
    assert "cannot be selected on quality" in capsys.readouterr().out


def test_a_dry_run_writes_nothing(tmp_path):
    study = driver.load_sheet(_sheet(tmp_path, COASSEMBLY_SHEET))
    layout = driver.Layout(str(tmp_path / "study"))
    comp, cont = driver._quality_thresholds(study)
    _write_refined_set(layout.refined_bins(comp, cont))
    driver.gate_refined_bins(layout, study, dry_run=True)
    assert not os.path.exists(layout.passing_bins(comp, cont))
