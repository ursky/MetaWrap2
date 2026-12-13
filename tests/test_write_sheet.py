"""`--write-sheet`: a directory of reads to an editable sheet, and nothing else.

A directory run discovers its read pairs and has nowhere to put a module's options; a sheet has
the options and makes you re-derive the pairs. This writes one from the other, so the pairs come
from the same discovery either way. The tests hold the three things that make it safe to run on a
directory someone cares about: it starts no workflow, it never overwrites an existing sheet, and a
directory it cannot pair leaves no file behind.

From pull request 14 by Matthew Nguyen.
"""

from pathlib import Path

import pytest

from metawrap2 import readfilter
from metawrap2.commands import cohort
from metawrap2.commands import run as driver


@pytest.fixture
def reads_dir(tmp_path):
    # A space and a quote in the directory name, because the sheet writes these paths back out as
    # TOML strings and an unescaped quote there is a sheet that cannot be read.
    reads = tmp_path / 'reads "batch 1"'
    reads.mkdir()
    for sample in ("A", "B"):
        for mate in (1, 2):
            (reads / ("%s_%d.fastq" % (sample, mate))).touch()
    return reads


@pytest.mark.parametrize(
    ("main", "flags", "coassemble"),
    [
        pytest.param(driver.main, [], True, id="run"),
        pytest.param(driver.main, ["--no-coassembly"], False, id="run-per-sample"),
        pytest.param(cohort.main, [], False, id="cohort"),
    ],
)
def test_write_sheet_round_trip(tmp_path, reads_dir, monkeypatch, main, flags, coassemble):
    """The sheet it writes is a sheet this driver loads, with the pairs it discovered."""
    monkeypatch.chdir(tmp_path)
    sheet = tmp_path / "samples.toml"

    def unexpected_setup(*args, **kwargs):
        pytest.fail("--write-sheet entered workflow setup")

    monkeypatch.setattr(driver, "load_settings", unexpected_setup)

    # A relative input directory and no -o: writing a sheet needs neither an output directory nor
    # a settings file.
    assert main([reads_dir.name, "--write-sheet", str(sheet), *flags]) == 0

    # Read it back from somewhere else, which is what absolute paths in the sheet are for.
    monkeypatch.chdir(reads_dir)
    study = driver.load_sheet(str(sheet))
    assert study.coassemble is coassemble
    # No `steps` line: the sheet must not pin a plan the mode would otherwise choose.
    assert not study.steps_chosen
    assert study.extra("assembly") == []
    assert sorted((s.name, Path(s.r1), Path(s.r2)) for s in study.samples) == [
        (name, reads_dir / ("%s_1.fastq" % name), reads_dir / ("%s_2.fastq" % name))
        for name in ("A", "B")
    ]


def test_write_sheet_names_the_flag_that_turns_the_filter_off(tmp_path, reads_dir):
    """The commented line is the one that changes behaviour from this release's default.

    `run` and `cohort` ask for the read filter themselves from 2.1.11, so a sheet written for them
    has nothing to gain from `--filter-reads` and needs `--no-filter-reads` to opt out.
    """
    sheet = tmp_path / "samples.toml"
    assert driver.main([str(reads_dir), "--write-sheet", str(sheet)]) == 0
    text = sheet.read_text()
    assert readfilter.OFF_FLAG in text
    assert '# assembly = ["%s"]' % readfilter.OFF_FLAG in text
    # Commented out, so loading the sheet does not turn the filter off by writing one.
    assert driver.load_sheet(str(sheet)).extra("assembly") == []


def test_write_sheet_preserves_existing_file(tmp_path, reads_dir):
    """A hand-edited study is never overwritten by a regenerated one."""
    sheet = tmp_path / "samples.toml"
    original = b"# hand-edited study\n"
    sheet.write_bytes(original)

    with pytest.raises(SystemExit) as exc:
        driver.main([str(reads_dir), "--write-sheet", str(sheet)])

    assert exc.value.code == 2
    assert sheet.read_bytes() == original


def test_write_sheet_missing_mate_leaves_no_sheet(tmp_path, reads_dir):
    """Discovery fails as it would for a run, and no half-written sheet is left on disk."""
    (reads_dir / "B_2.fastq").unlink()
    sheet = tmp_path / "samples.toml"

    with pytest.raises(SystemExit) as exc:
        driver.main([str(reads_dir), "--write-sheet", str(sheet)])

    assert exc.value.code == 2
    assert not sheet.exists()


def test_write_sheet_requires_a_directory_and_a_toml_name(tmp_path, reads_dir):
    """The two argument mistakes are named rather than left to fail later."""
    for argv in (
        [str(reads_dir / "A_1.fastq"), "--write-sheet", str(tmp_path / "s.toml")],
        [str(reads_dir), "--write-sheet", str(tmp_path / "s.yaml")],
    ):
        with pytest.raises(SystemExit) as exc:
            driver.main(argv)
        assert exc.value.code == 2
