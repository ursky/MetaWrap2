from pathlib import Path

import pytest

from metawrap2.commands import cohort
from metawrap2.commands import run as driver


@pytest.fixture
def reads_dir(tmp_path):
    # Spaces and quotes exercise TOML escaping with ordinary sample names.
    reads = tmp_path / 'reads "batch 1"'
    reads.mkdir()
    for sample in ("A", "B"):
        for mate in (1, 2):
            (reads / f"{sample}_{mate}.fastq").touch()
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
    monkeypatch.chdir(tmp_path)
    sheet = tmp_path / "samples.toml"

    def unexpected_setup(*args, **kwargs):
        pytest.fail("--write-sheet entered workflow setup")

    monkeypatch.setattr(driver, "load_settings", unexpected_setup)

    # Relative input directory, no -o, and no workflow setup.
    assert main([reads_dir.name, "--write-sheet", str(sheet), *flags]) == 0

    # Read the sheet from a different working directory.
    monkeypatch.chdir(reads_dir)
    study = driver.load_sheet(str(sheet))
    assert study.coassemble is coassemble
    assert not study.steps_chosen
    assert study.extra("assembly") == []
    assert sorted((s.name, Path(s.r1), Path(s.r2)) for s in study.samples) == [
        (name, reads_dir / f"{name}_1.fastq", reads_dir / f"{name}_2.fastq")
        for name in ("A", "B")
    ]


def test_write_sheet_preserves_existing_file(tmp_path, reads_dir):
    sheet = tmp_path / "samples.toml"
    original = b"# hand-edited study\n"
    sheet.write_bytes(original)

    with pytest.raises(SystemExit) as exc:
        driver.main([str(reads_dir), "--write-sheet", str(sheet)])

    assert exc.value.code == 2
    assert sheet.read_bytes() == original


def test_write_sheet_missing_mate_leaves_no_sheet(tmp_path, reads_dir):
    (reads_dir / "B_2.fastq").unlink()
    sheet = tmp_path / "samples.toml"

    with pytest.raises(SystemExit) as exc:
        driver.main([str(reads_dir), "--write-sheet", str(sheet)])

    assert exc.value.code == 2
    assert not sheet.exists()