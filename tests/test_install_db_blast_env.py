"""The small BLAST build runs where BLAST is, not on the user's PATH.

GitHub issue 13: `metawrap2 install-db blast` failed for a user whose own environment had no BLAST,
and their workaround was to install BLAST into it. The build script ends in `makeblastdb`, which
ships in `metawrap2-taxonomy`; the full-database path already ran inside that env and the `--small`
path did not. A user should never have to install a tool MetaWrap2 ships an env for.
"""

import pytest

from metawrap2.commands import install_db
from metawrap2.config import MODULE_ENVS


@pytest.fixture
def no_real_work(tmp_path, monkeypatch):
    """Capture what would have been run instead of running it."""
    calls = []
    monkeypatch.setattr(install_db, "_run", lambda cmd, **kw: calls.append((cmd, kw)) or 0)
    monkeypatch.setattr(install_db, "_already_installed", lambda *a, **k: False)
    return calls


def test_the_small_build_runs_inside_the_blast_env(tmp_path, no_real_work):
    install_db._install_blast(str(tmp_path), small=True, jobs=3)
    cmd, kw = no_real_work[-1]
    assert cmd[:2] == ["mamba", "run"]
    assert MODULE_ENVS["classify_bins"] in cmd
    assert "bash" in cmd and cmd[-1] == "3"
    assert kw.get("cwd") == str(tmp_path)


def test_the_script_is_still_written_where_it_runs(tmp_path, no_real_work):
    install_db._install_blast(str(tmp_path), small=True)
    assert (tmp_path / "build_small_nt.sh").is_file()
    assert "makeblastdb" in (tmp_path / "build_small_nt.sh").read_text()


def test_mamba_run_passes_the_working_directory_through(monkeypatch):
    """`cwd` has to reach `_run`, or the build writes into the wrong place."""
    seen = {}
    monkeypatch.setattr(install_db, "_run", lambda cmd, **kw: seen.update(cmd=cmd, kw=kw) or 0)
    install_db._mamba_run("metawrap2-taxonomy", ["true"], cwd="/somewhere")
    assert seen["kw"]["cwd"] == "/somewhere"
    assert seen["cmd"][-1] == "true"


def test_the_full_build_still_runs_in_the_same_env(tmp_path, no_real_work):
    install_db._install_blast(str(tmp_path), small=False)
    cmd, _kw = no_real_work[-1]
    assert MODULE_ENVS["classify_bins"] in cmd
    assert "update_blastdb.pl" in cmd
