"""What the driver predicts from a module's own option list, and what it declares as outputs.

The driver re-parses the ``[modules]`` options from the sheet to predict output paths and to
decide what each later step reads. A spelling it failed to read gave it a path the module never
wrote.
"""

import pytest

from metawrap2.commands import run as driver


def _study(modules=None, **kwargs):
    samples = kwargs.pop("samples", None) or [
        driver.Sample(name="A", r1="a_1.fq", r2="a_2.fq"),
        driver.Sample(name="B", r1="b_1.fq", r2="b_2.fq"),
    ]
    return driver.Study(samples=samples, module_options=modules or {}, **kwargs)


# --- -c/-x name the refined bin directory -------------------------------------------------


@pytest.mark.parametrize(
    "options",
    [
        ["-c", "50", "-x", "5"],
        ["--completeness", "50", "--contamination", "5"],
        ["--completeness=50", "--contamination=5"],
        ["-c50", "-x5"],
    ],
)
def test_every_spelling_of_the_refinement_thresholds_is_read(options):
    """bin_refinement names its output folder from -c/-x, and only the short forms were read.

    `--completeness 50 --contamination 5` left the driver predicting metawrap_70_10_bins while
    the module wrote metawrap_50_5_bins, so gate_refined_bins did nothing and every later step
    was pointed at a directory that does not exist.
    """
    assert driver._quality_thresholds(_study({"bin_refinement": options})) == (50, 5)


def test_the_refinement_defaults_apply_when_the_sheet_says_nothing():
    assert driver._quality_thresholds(_study()) == (70, 10)


def test_a_threshold_that_is_not_a_number_falls_back_to_the_default():
    assert driver._quality_thresholds(_study({"bin_refinement": ["-c", "high"]})) == (70, 10)


def test_the_last_threshold_wins_as_argparse_takes_it():
    """The planner read the first occurrence and argparse the last, so a repeated flag made the
    two disagree about the output directory name."""
    study = _study({"bin_refinement": ["-c", "70", "-c", "50", "-x", "5"]})
    assert driver._quality_thresholds(study) == (50, 5)


def test_the_plan_points_the_later_steps_at_the_thresholds_the_module_will_use(tmp_path):
    study = _study(
        {"bin_refinement": ["--completeness", "50", "--contamination", "5"]},
        steps=("bin_refinement", "quant_bins"),
    )
    layout = driver.Layout(str(tmp_path / "study"))
    steps = driver.plan_steps(study, layout)
    refinement = next(s for s in steps if s.name == "bin_refinement")
    assert refinement.outputs == [layout.refined_bins(50, 5)]
    quant = next(s for s in steps if s.name == "quant_bins")
    assert layout.passing_bins(50, 5) in quant.argv


# --- --preset names the binners -----------------------------------------------------------


@pytest.mark.parametrize("spelling", [["--preset", "very-fast"], ["--preset=very-fast"]])
def test_both_spellings_of_preset_select_the_same_binners(spelling):
    """`--preset=very-fast` was not read, so the planner fell back to the default pair and
    asked bin_refinement for a semibin2_bins directory the module never wrote."""
    assert driver.selected_binners(spelling) == ["metabat2"]


def test_a_named_binner_still_wins_over_a_preset():
    assert driver.selected_binners(["--preset=deep", "--concoct"]) == ["concoct"]


def test_the_last_preset_wins_as_argparse_takes_it():
    assert driver.selected_binners(["--preset", "deep", "--preset", "very-fast"]) == ["metabat2"]


def test_an_unknown_preset_leaves_the_default_binners():
    assert driver.selected_binners(["--preset", "nonsense"]) == [
        b.lstrip("-") for b in driver.DEFAULT_BINNERS
    ]


# --- a non-binner option must not wipe out the default binners ----------------------------


def test_a_sheet_option_that_names_no_binner_keeps_the_defaults():
    """`binning = "-l 2500"` replaced DEFAULT_BINNERS instead of extending them.

    The module then aborted with "You must select at least one binning method", while the plan,
    the banner and the declared outputs all said metaBAT2 + SemiBin2.
    """
    study = _study({"binning": ["-l", "2500"]})
    options = driver.binning_options(study)
    assert options == ["-l", "2500", "--metabat2", "--semibin2"]
    assert driver.selected_binners(options) == ["metabat2", "semibin2"]


def test_a_sheet_that_names_binners_replaces_the_defaults():
    study = _study({"binning": ["--concoct"]})
    assert driver.binning_options(study) == ["--concoct"]


@pytest.mark.parametrize("preset", [["--preset", "very-fast"], ["--preset=very-fast"]])
def test_a_sheet_that_names_a_preset_replaces_the_defaults(preset):
    study = _study({"binning": preset})
    assert driver.binning_options(study) == preset


def test_a_sheet_option_beside_a_named_binner_is_left_as_it_is():
    study = _study({"binning": ["-l", "2500", "--concoct"]})
    assert driver.binning_options(study) == ["-l", "2500", "--concoct"]


def test_the_binning_step_gets_a_binner_when_the_sheet_sets_only_a_contig_length(tmp_path):
    study = _study({"binning": ["-l", "2500"]}, steps=("binning",))
    layout = driver.Layout(str(tmp_path / "study"))
    steps = driver.plan_steps(study, layout)
    binning = next(s for s in steps if s.name == "binning")
    assert "--metabat2" in binning.argv and "-l" in binning.argv
    assert binning.outputs == [layout.binner_bins(b) for b in ("metabat2", "semibin2")]


# --- a co-assembly of mixed layouts -------------------------------------------------------


MIXED = [
    driver.Sample(name="A", r1="a_1.fq", r2="a_2.fq"),
    driver.Sample(name="B", r1="b.fq", layout="single"),
]


def test_a_co_assembly_with_one_single_end_sample_is_single_end_throughout(tmp_path):
    """ALL_READS_2 holds only the paired samples' R2, so it has a different record count and
    order from ALL_READS_1.

    `assembly` decided pairedness over all samples and was right; `reassemble_bins` decided it
    from the first sample alone and was handed the two mismatched files, which makes the aligner
    either fail or produce garbage mate pairings.
    """
    study = driver.Study(samples=MIXED, steps=("assembly", "reassemble_bins"))
    layout = driver.Layout(str(tmp_path / "study"))
    assert driver.coassembly_is_paired(layout, study) is False
    steps = driver.plan_steps(study, layout)
    for name in ("assembly", "reassemble_bins"):
        argv = next(s.argv for s in steps if s.name == name)
        assert "-2" not in argv, "%s was given a truncated ALL_READS_2" % name


def test_a_co_assembly_of_paired_samples_keeps_its_pair(tmp_path):
    study = _study(steps=("assembly", "reassemble_bins"))
    layout = driver.Layout(str(tmp_path / "study"))
    assert driver.coassembly_is_paired(layout, study) is True
    steps = driver.plan_steps(study, layout)
    for name in ("assembly", "reassemble_bins"):
        assert "-2" in next(s.argv for s in steps if s.name == name)


def test_the_mirror_case_is_single_end_too(tmp_path):
    """First sample single-end, later ones paired: the co-assembly silently dropped every later
    sample's R2 instead."""
    samples = [
        driver.Sample(name="A", r1="a.fq", layout="single"),
        driver.Sample(name="B", r1="b_1.fq", r2="b_2.fq"),
    ]
    study = driver.Study(samples=samples, steps=("assembly", "reassemble_bins"))
    layout = driver.Layout(str(tmp_path / "study"))
    assert driver.coassembly_is_paired(layout, study) is False


def test_the_concatenation_writes_one_file_for_a_mixed_co_assembly(tmp_path, monkeypatch):
    study = driver.Study(samples=MIXED, steps=("assembly",))
    layout = driver.Layout(str(tmp_path / "study"))
    said = []
    monkeypatch.setattr(driver, "comm", said.append)
    driver.concatenate_for_coassembly(layout, study, dry_run=True)
    assert len([m for m in said if "ALL_READS_1.fastq" in m]) == 1
    assert not [m for m in said if "ALL_READS_2.fastq" in m]


# --- the memory share must not override an explicit request -------------------------------


@pytest.mark.parametrize("spelling", [["--memory", "500"], ["-m", "500"], ["--memory=500"]])
def test_a_module_that_asks_for_its_own_memory_keeps_it(spelling):
    """The guard looked for "-m" only, so `--memory 500` got the driver's share appended after
    it and lost on the shared argparse dest."""
    step = driver.Step(name="assembly", module="assembly", argv=["-o", "a"] + spelling)
    command = step.command(16, None, [], memory_gb=60)
    assert "60" not in command[command.index("assembly") :]


def test_a_module_that_asks_for_nothing_gets_the_drivers_share():
    step = driver.Step(name="assembly", module="assembly", argv=["-o", "a"])
    command = step.command(16, None, [], memory_gb=60)
    # From the module name on, so `python -m metawrap2.cli` is not read as the module's -m.
    tail = command[command.index("assembly") :]
    assert tail[tail.index("-m") + 1] == "60"


def test_a_module_that_does_not_take_memory_is_not_given_any():
    step = driver.Step(name="kraken2", module="kraken2", argv=["-o", "k"])
    command = step.command(16, None, [], memory_gb=60)
    assert "-m" not in command[command.index("kraken2") :]


def test_the_sheet_setting_threads_for_a_module_is_reported(tmp_path, monkeypatch):
    """The driver divides its own -t between concurrent steps, so a module's -t is replaced.
    Nothing said so, in the help, in the example sheet or at run time."""
    sheet = tmp_path / "samples.toml"
    sheet.write_text(
        '[settings]\nsteps = ["assembly"]\n\n[modules]\nassembly = "--threads 64"\n\n'
        '[[samples]]\nname = "A"\nr1 = "a_1.fq"\nr2 = "a_2.fq"\n'
    )
    warned = []
    monkeypatch.setattr(driver, "warning", warned.append)
    monkeypatch.setattr(driver, "execute", lambda *a, **k: 0)
    monkeypatch.setattr(driver, "preflight_databases", lambda *a: None)
    assert driver.main([str(sheet), "-o", str(tmp_path / "out")]) == 0
    assert any("sets threads for assembly" in m for m in warned)


# --- declared outputs ---------------------------------------------------------------------


def test_coverage_declares_the_bam_directories_it_is_asked_to_split(tmp_path):
    """A cohort whose BAM directories were deleted to reclaim disk skipped coverage on its
    intact depth tables, and every binning step was then handed a --bams directory that was
    gone."""
    study = driver.Study(
        samples=[driver.Sample(name=n, r1="%s_1.fq" % n, r2="%s_2.fq" % n) for n in "AB"],
        coassemble=False,
        steps=("coverage", "binning"),
    )
    layout = driver.Layout(str(tmp_path / "study"))
    steps = driver.plan_steps(study, layout)
    coverage = next(s for s in steps if s.name == "coverage")
    assert "--split-bams" in coverage.argv
    for group in ("A", "B"):
        assert layout.coverage_bams(group) in coverage.outputs
        assert layout.coverage_depth(group) in coverage.outputs


def test_coverage_declares_no_bam_directories_when_it_does_not_split_them(tmp_path):
    study = driver.Study(
        samples=[driver.Sample(name=n, r1="%s_1.fq" % n, r2="%s_2.fq" % n) for n in "AB"],
        coassemble=False,
        steps=("coverage", "binning"),
        module_options={"binning": ["--metabat2"]},  # a depth-table binner only
    )
    layout = driver.Layout(str(tmp_path / "study"))
    steps = driver.plan_steps(study, layout)
    coverage = next(s for s in steps if s.name == "coverage")
    assert "--split-bams" not in coverage.argv
    assert coverage.outputs == [layout.coverage_depth(g) for g in ("A", "B")]


# --- the layout builds the refined-bin name through constants -----------------------------


def test_the_refined_bin_directory_name_comes_from_constants(tmp_path):
    """constants.py exists so callers build and recognise this name through one function; run.py
    formatted it itself, in two places."""
    from metawrap2.constants import is_refined_bins_dirname, refined_bins_dirname

    layout = driver.Layout(str(tmp_path / "study"))
    assert layout.refined_bins(70, 10).endswith(refined_bins_dirname(70, 10))
    assert is_refined_bins_dirname(layout.refined_bins(50, 5))
    assert is_refined_bins_dirname(layout.sample_refined_bins("A", 50, 5))


# --- the local path validates its resource flags -------------------------------------------


@pytest.mark.parametrize("flag,value", [("-t", "0"), ("-m", "0"), ("-j", "0"), ("-t", "-4")])
def test_a_resource_flag_below_one_is_refused_on_the_local_path(tmp_path, flag, value):
    """`-t 0` fell through `args.threads or settings.threads` to the budget on the local path and
    was an error under --executor slurm, so the same command did two different things."""
    sheet = tmp_path / "samples.toml"
    sheet.write_text(
        '[settings]\nsteps = ["assembly"]\n\n[[samples]]\nname = "A"\n'
        'r1 = "a_1.fq"\nr2 = "a_2.fq"\n'
    )
    with pytest.raises(SystemExit):
        driver.main([str(sheet), "-o", str(tmp_path / "out"), flag, value])


# --- sheet labels go into paths -----------------------------------------------------------


@pytest.mark.parametrize("label", ["../escape", "a/b", "..", "-o"])
def test_a_sample_name_that_would_leave_its_directory_is_refused(tmp_path, label):
    """`name` and `group` are interpolated straight into READ_QC/<name>,
    CLEAN_READS/<name>_1.fastq and ASSEMBLY/<group>, and were checked only for emptiness and
    uniqueness. SlurmRun.job_name already sanitises for the same reason."""
    sheet = tmp_path / "samples.toml"
    sheet.write_text('[[samples]]\nname = "%s"\nr1 = "a_1.fq"\nr2 = "a_2.fq"\n' % label)
    with pytest.raises(ValueError):
        driver.load_sheet(str(sheet))


@pytest.mark.parametrize("label", ["../escape", "g/h", "-o"])
def test_a_group_label_that_would_leave_its_directory_is_refused(tmp_path, label):
    sheet = tmp_path / "samples.toml"
    sheet.write_text(
        '[[samples]]\nname = "A"\nr1 = "a_1.fq"\nr2 = "a_2.fq"\ngroup = "%s"\n' % label
    )
    with pytest.raises(ValueError):
        driver.load_sheet(str(sheet))


def test_an_ordinary_label_is_accepted(tmp_path):
    sheet = tmp_path / "samples.toml"
    sheet.write_text(
        '[[samples]]\nname = "ERR011347"\nr1 = "a_1.fq"\nr2 = "a_2.fq"\ngroup = "G1"\n'
    )
    study = driver.load_sheet(str(sheet))
    assert study.samples[0].name == "ERR011347" and study.groups == {"ERR011347": "G1"}


def test_an_unusual_but_harmless_label_is_reported_and_kept(tmp_path, monkeypatch):
    """Every step is built as an argument list, so a space runs; it still ends up in the paths."""
    warned = []
    monkeypatch.setattr(driver, "warning", warned.append)
    sheet = tmp_path / "samples.toml"
    sheet.write_text('[[samples]]\nname = "sample one"\nr1 = "a_1.fq"\nr2 = "a_2.fq"\n')
    study = driver.load_sheet(str(sheet))
    assert study.samples[0].name == "sample one"
    assert any("sample one" in m for m in warned)


# --- a run that leaves out a bin-producing step --------------------------------------------


def test_a_run_that_skips_a_finished_bin_step_says_the_bins_differ(tmp_path, monkeypatch):
    """`--steps quant_bins` on a finished study plans quant_bins against the raw metaBAT2 bins.

    study.steps is read both as "what to run" and as "what exists upstream", and
    warn_if_cohort_steps_pinned covers only steps pinned in the sheet and runs before --skip is
    applied, so neither case produced a warning.
    """
    from metawrap2.manifest import COMPLETED

    layout = driver.Layout(str(tmp_path / "study"))
    state = driver.StepState(layout, resume=True)
    done = driver.Step(name="reassemble_bins", module="reassemble_bins", argv=[])
    started = state.start(done, ["echo"], key=done.resume_key)
    state.finish(done, started, COMPLETED)

    warned = []
    monkeypatch.setattr(driver, "warning", warned.append)
    study = _study(steps=("quant_bins",))
    driver.warn_if_bins_come_from_an_earlier_set(state, study)
    assert any("reassemble_bins" in m and "different set of genomes" in m for m in warned)


def test_a_run_that_keeps_the_bin_step_says_nothing(tmp_path, monkeypatch):
    from metawrap2.manifest import COMPLETED

    layout = driver.Layout(str(tmp_path / "study"))
    state = driver.StepState(layout, resume=True)
    done = driver.Step(name="reassemble_bins", module="reassemble_bins", argv=[])
    started = state.start(done, ["echo"], key=done.resume_key)
    state.finish(done, started, COMPLETED)

    warned = []
    monkeypatch.setattr(driver, "warning", warned.append)
    driver.warn_if_bins_come_from_an_earlier_set(
        state, _study(steps=("reassemble_bins", "quant_bins"))
    )
    assert warned == []


def test_a_fresh_study_says_nothing_about_bin_sets(tmp_path, monkeypatch):
    layout = driver.Layout(str(tmp_path / "study"))
    state = driver.StepState(layout, resume=False)
    warned = []
    monkeypatch.setattr(driver, "warning", warned.append)
    driver.warn_if_bins_come_from_an_earlier_set(state, _study(steps=("quant_bins",)))
    assert warned == []


# --- the driver's own messages are recorded ------------------------------------------------


def test_the_driver_writes_its_own_messages_into_the_study_directory(tmp_path, monkeypatch):
    """Each step has a log in LOGS/, but nothing recorded what the driver itself decided."""
    from metawrap2 import logging as mw2_logging

    sheet = tmp_path / "samples.toml"
    sheet.write_text(
        '[settings]\nsteps = ["assembly"]\n\n[[samples]]\nname = "A"\n'
        'r1 = "a_1.fq"\nr2 = "a_2.fq"\n'
    )
    out = tmp_path / "out"

    def fake_execute(*args, **kwargs):
        driver.comm("a decision the driver made")
        return 0

    monkeypatch.setattr(driver, "execute", fake_execute)
    monkeypatch.setattr(driver, "preflight_databases", lambda *a: None)
    assert driver.main([str(sheet), "-o", str(out)]) == 0
    log = out / mw2_logging.RUN_LOG_NAME
    assert log.is_file()
    assert "a decision the driver made" in log.read_text()
    # Declared as the driver's own, so the end-of-run audit does not call it undeclared.
    assert mw2_logging.RUN_LOG_NAME in driver.Layout.DRIVER_OWNED


def test_a_dry_run_writes_no_driver_log(tmp_path, monkeypatch):
    from metawrap2 import logging as mw2_logging

    sheet = tmp_path / "samples.toml"
    sheet.write_text(
        '[settings]\nsteps = ["assembly"]\n\n[[samples]]\nname = "A"\n'
        'r1 = "a_1.fq"\nr2 = "a_2.fq"\n'
    )
    out = tmp_path / "out"
    monkeypatch.setattr(driver, "execute", lambda *a, **k: 0)
    monkeypatch.setattr(driver, "preflight_databases", lambda *a: None)
    assert driver.main([str(sheet), "-o", str(out), "--dry-run"]) == 0
    assert not (out / mw2_logging.RUN_LOG_NAME).exists()
