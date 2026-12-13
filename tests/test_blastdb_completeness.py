"""`blastdb.find` accepts a BLAST database only when every file blastn needs is there.

An interrupted `update_blastdb.pl` leaves a directory with some volume files and not others.
Reporting that as present made `install-db blast` skip it, `doctor` and `check` call it OK, and
`blobology`/`classify_bins` fail inside blastn with "Could not open input file nt.nsq" after the
assembly had already run.
"""

from __future__ import annotations

import pytest

from metawrap2 import blastdb
from metawrap2.config import Settings


def _settings(directory, name="nt"):
    return Settings(databases={"BLASTDB": str(directory), "BLASTDB_NAME": name})


def test_a_database_with_every_required_file_is_found(tmp_path):
    for ext in (".nin", ".nsq"):
        (tmp_path / ("nt" + ext)).write_text("x")
    present, problem = blastdb.find(_settings(tmp_path))
    assert present and problem is None


@pytest.mark.parametrize("only", [".nin", ".nsq"])
def test_a_database_missing_one_required_file_is_not_found(only, tmp_path):
    """One of the two is not enough. The check used to return on the first match it saw."""
    (tmp_path / ("nt" + only)).write_text("x")
    present, problem = blastdb.find(_settings(tmp_path))
    assert not present
    assert problem is not None and "nt" in problem


def test_volume_numbering_still_counts(tmp_path):
    """A multi-volume database has no unsuffixed files, and both extensions are numbered."""
    for ext in (".nin", ".nsq"):
        (tmp_path / ("nt.000" + ext)).write_text("x")
        (tmp_path / ("nt.001" + ext)).write_text("x")
    present, _problem = blastdb.find(_settings(tmp_path))
    assert present


def test_a_numbered_database_missing_one_extension_is_not_found(tmp_path):
    (tmp_path / "nt.000.nin").write_text("x")
    present, _problem = blastdb.find(_settings(tmp_path))
    assert not present


def test_an_alias_file_is_still_enough_on_its_own(tmp_path):
    """An alias file stands in for a set of volumes and has no .nin/.nsq of its own."""
    (tmp_path / "nt.nal").write_text("x")
    present, problem = blastdb.find(_settings(tmp_path))
    assert present and problem is None


def test_the_configured_database_name_is_honoured(tmp_path):
    for ext in (".nin", ".nsq"):
        (tmp_path / ("core_nt" + ext)).write_text("x")
    assert blastdb.find(_settings(tmp_path, "core_nt"))[0]
    assert not blastdb.find(_settings(tmp_path, "nt"))[0]
