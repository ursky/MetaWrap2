"""The viruses module's fan-out loop: what happens when geNomad fails, and the plasmid table.

Both failures here were silent. geNomad failing on every input announced success with empty
output and recorded the step as done, and the plasmid table lost its header whenever the first
input had no plasmids, which made the amr module drop every plasmid mobility call.
"""

from __future__ import annotations

import os

import pytest

from metawrap2 import amr as _amr
from metawrap2 import viruses as _viruses
from metawrap2.modules import viruses


def _bins(tmp_path, names):
    folder = tmp_path / "bins"
    folder.mkdir()
    for name in names:
        (folder / (name + ".fa")).write_text(">%s_c1\n%s\n" % (name, "ACGT" * 800))
    return str(folder)


def _summary(outdir, name, kind, rows):
    """Write a geNomad summary where _genomad_summary looks for it."""
    folder = os.path.join(outdir, viruses.GENOMAD_DIR, name, "%s_summary" % name)
    os.makedirs(folder, exist_ok=True)
    columns = (
        _viruses.GENOMAD_VIRUS_COLUMNS if kind == "virus" else _viruses.GENOMAD_PLASMID_COLUMNS
    )
    path = os.path.join(folder, "%s_%s_summary.tsv" % (name, kind))
    with open(path, "w") as out:
        out.write("\t".join(columns) + "\n")
        out.writelines(
            "\t".join(str(row.get(column, "")) for column in columns) + "\n" for row in rows
        )
    return path


def test_genomad_failing_on_every_input_is_an_error_not_a_successful_empty_run(
    tmp_path, monkeypatch
):
    """Every launch failing stops the run instead of announcing success.

    The usual cause is a wrong or absent database. Warning and carrying on left an empty viral
    set reported as finished, and recorded the geNomad step as done so a later --resume skipped
    it.
    """
    monkeypatch.setattr(viruses, "run", lambda *a, **k: 1)
    with pytest.raises(SystemExit):
        viruses.main(
            [
                "-b",
                _bins(tmp_path, ["bin.1", "bin.2"]),
                "-o",
                str(tmp_path / "out"),
                "--genomad-db",
                str(tmp_path),
                "--skip-checkv",
            ]
        )


def test_no_virus_summary_for_any_input_is_an_error(tmp_path, monkeypatch):
    """geNomad exiting 0 and writing nothing is still a failed run, not "nothing viral"."""
    monkeypatch.setattr(viruses, "run", lambda *a, **k: 0)
    with pytest.raises(SystemExit):
        viruses.main(
            [
                "-b",
                _bins(tmp_path, ["bin.1"]),
                "-o",
                str(tmp_path / "out"),
                "--genomad-db",
                str(tmp_path),
                "--skip-checkv",
            ]
        )


def test_the_plasmid_table_keeps_its_header_when_the_first_input_has_no_plasmids(
    tmp_path, monkeypatch
):
    """The header is written once, whichever input first has a plasmid.

    Deriving the append flag from the loop index created a headerless file, and amr's DictReader
    then read the first plasmid row as the column names and skipped every row, so resistance
    genes on plasmid contigs were reported as context_unknown.
    """
    out_dir = tmp_path / "out"
    bins = _bins(tmp_path, ["bin.1", "bin.2"])

    def fake_run(*_args, **_kwargs):
        # geNomad's output for this run, written where the module looks for it.
        _summary(str(out_dir), "bin.1", "virus", [])
        _summary(str(out_dir), "bin.2", "virus", [])
        _summary(
            str(out_dir),
            "bin.2",
            "plasmid",
            [
                {
                    "seq_name": "bin.2_c1",
                    "length": "3200",
                    "topology": "linear",
                    "n_genes": "4",
                    "n_hallmarks": "1",
                    "plasmid_score": "0.98",
                }
            ],
        )
        return 0

    monkeypatch.setattr(viruses, "run", fake_run)
    viruses.main(
        [
            "-b",
            bins,
            "-o",
            str(out_dir),
            "--genomad-db",
            str(tmp_path),
            "--skip-checkv",
        ]
    )

    table = os.path.join(str(out_dir), viruses.PLASMID_TABLE)
    with open(table) as handle:
        assert handle.readline().rstrip("\n").split("\t") == list(viruses.PLASMID_COLUMNS)
    assert _amr.read_contig_calls(table, _amr.PLASMID_KIND) == {"bin.2_c1": _amr.PLASMID_KIND}


def test_every_genome_after_the_first_appends_under_the_one_header(tmp_path):
    """The writer decides the header from the file, so two genomes give one header, two rows."""
    table = str(tmp_path / "plasmid_contigs.tsv")
    rows = {"c1": {"length": "900", "topology": "linear", "plasmid_score": "0.9"}}
    assert viruses._write_plasmids(table, rows, "bin.1") == 1
    assert viruses._write_plasmids(table, rows, "bin.2") == 1
    with open(table) as handle:
        lines = handle.read().splitlines()
    assert len(lines) == 3, "one header and one row per genome"
    assert lines[0].startswith("genome\t")
