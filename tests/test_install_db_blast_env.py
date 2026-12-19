"""The small BLAST build runs where BLAST is, not on the user's PATH.

GitHub issue 13: `metawrap2 install-db blast` failed for a user whose own environment had no BLAST,
and their workaround was to install BLAST into it. The build script ends in `makeblastdb`, which
ships in `metawrap2-taxonomy`; the full-database path already ran inside that env and the `--small`
path did not. A user should never have to install a tool MetaWrap2 ships an env for.
"""

import pytest

from metawrap2.commands import install_db
from metawrap2.config import MODULE_ENVS


@pytest.fixture(autouse=True)
def an_env_manager(monkeypatch):
    """Resolve envs as if mamba were installed, which a clean CI runner does not have.

    `_mamba_run` builds its prefix through the runner, which refuses with EnvManagerMissing when no
    mamba or conda is found. That refusal is right for a user, and it is not what these tests are
    about: they check where the build runs and what it is passed. They passed on any machine with
    mamba on PATH and failed on CI, which has none.
    """
    from metawrap2 import command

    monkeypatch.setattr(command.runner, "env_prefix", lambda env: ["mamba", "run", "-n", env])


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


def test_the_full_build_downloads_into_the_install_directory(tmp_path, no_real_work):
    """`update_blastdb.pl` has no destination option and writes into its working directory.

    Without `cwd` the ~300 GB of nt volumes landed wherever the user ran the command, usually
    $HOME, while the install directory the config key was set to stayed empty. The disk
    pre-check measured --dir too, so no headroom warning fired either.
    """
    install_db._install_blast(str(tmp_path), small=False)
    cmd, kw = no_real_work[-1]
    assert "update_blastdb.pl" in cmd
    assert kw.get("cwd") == str(tmp_path), "the full download has no destination but its cwd"


def test_the_full_build_is_not_reported_installed_without_a_database(tmp_path, monkeypatch):
    """A downloader that exits 0 having fetched nothing is a failure, not a success.

    `_install_blast` returned True unconditionally, so install-db printed "OK: blast installed",
    wrote BLASTDB pointing at an empty directory, and `check classify_bins` then said it was
    missing.
    """
    monkeypatch.setattr(install_db, "_run", lambda cmd, **kw: 0)
    assert install_db._install_blast(str(tmp_path), small=False) is False


def test_the_full_build_is_reported_installed_once_the_volumes_are_there(tmp_path, monkeypatch):
    """The same check passes for a directory that really holds a database."""
    monkeypatch.setattr(install_db, "_run", lambda cmd, **kw: 0)

    def write_volumes(cmd, **kw):
        for ext in (".nin", ".nsq"):
            (tmp_path / ("nt" + ext)).write_text("x")
        return 0

    monkeypatch.setattr(install_db, "_run", write_volumes)
    assert install_db._install_blast(str(tmp_path), small=False) is True
