"""An env created with ``--prefix`` is found, wherever its parent directory is named.

GitHub issue 11: on an HPC install, ``mamba env create --prefix
/path/to/conda/environments/metawrap2-reads -f reads.yaml`` succeeded, the tools ran, and
``metawrap2 doctor reads`` still reported "MISSING conda env not created".

The cause was in :func:`metawrap2.config.env_dirs`, which turns ``conda env list`` output into
directories to search. A named env is listed as ``<root>/envs/<name>``, so its parent is the
directory of envs; the code recognised that. Anything else it appended whole, as if the env were
itself a directory of envs, so the lookup asked for ``<prefix>/<name>`` and found nothing. The
reporter's own workaround, putting the env in a directory literally named ``envs``, follows
exactly from that.
"""

import os

import pytest

from metawrap2 import config


def _fake_env(path):
    """A directory that looks enough like a conda env to be found."""
    os.makedirs(os.path.join(path, "bin"), exist_ok=True)
    return path


@pytest.fixture
def no_conda_prefix(monkeypatch):
    """Remove the ambient conda so a test's own `conda env list` output is the only source."""
    for var in ("CONDA_PREFIX", "MAMBA_ROOT_PREFIX", "CONDA_ROOT"):
        monkeypatch.delenv(var, raising=False)


def _listing(monkeypatch, paths):
    """Make `conda env list` report *paths* and nothing else."""
    monkeypatch.setattr(config.shutil, "which", lambda name: "/usr/bin/" + name)

    class _Out:
        stdout = "\n".join(["# conda environments:", "#"] + list(paths)) + "\n"

    monkeypatch.setattr(config.subprocess, "run", lambda *a, **k: _Out())


def test_an_env_under_a_directory_not_named_envs_is_found(tmp_path, monkeypatch, no_conda_prefix):
    """The reported case, verbatim: the parent is called `environments`, not `envs`."""
    prefix = _fake_env(str(tmp_path / "conda" / "environments" / "metawrap2-reads"))
    _listing(monkeypatch, [prefix])
    assert config.conda_env_exists("metawrap2-reads") is True
    assert config.env_prefix("metawrap2-reads") == prefix


def test_the_reporters_workaround_keeps_working(tmp_path, monkeypatch, no_conda_prefix):
    """An env under a directory named `envs` was the one case that already worked."""
    prefix = _fake_env(str(tmp_path / "conda" / "envs" / "metawrap2-reads"))
    _listing(monkeypatch, [prefix])
    assert config.conda_env_exists("metawrap2-reads") is True
    assert config.env_prefix("metawrap2-reads") == prefix


def test_a_conda_root_still_yields_its_own_directory_of_envs(
    tmp_path, monkeypatch, no_conda_prefix
):
    """The base env is listed as the root itself; its named envs live under `<root>/envs`."""
    root = _fake_env(str(tmp_path / "miniforge3"))
    prefix = _fake_env(os.path.join(root, "envs", "metawrap2-bins"))
    _listing(monkeypatch, [root, prefix])
    assert config.conda_env_exists("metawrap2-bins") is True
    assert config.env_prefix("metawrap2-bins") == prefix
    # And the root is not treated as a container of an env named after itself.
    assert config.conda_env_exists("miniforge3") is False


def test_an_env_that_does_not_exist_is_still_reported_missing(
    tmp_path, monkeypatch, no_conda_prefix
):
    """The fix must not make every name look installed."""
    _listing(monkeypatch, [_fake_env(str(tmp_path / "environments" / "metawrap2-reads"))])
    assert config.conda_env_exists("metawrap2-binqc") is False
    assert config.env_prefix("metawrap2-binqc") is None


def test_a_name_in_a_directory_of_envs_wins_over_a_prefix_of_the_same_name(
    tmp_path, monkeypatch, no_conda_prefix
):
    """Two envs can share a name; the one `-n` would reach is the one to prefer."""
    named = _fake_env(str(tmp_path / "root" / "envs" / "metawrap2-reads"))
    loose = _fake_env(str(tmp_path / "elsewhere" / "metawrap2-reads"))
    _listing(monkeypatch, [str(tmp_path / "root"), named, loose])
    assert config.env_prefix("metawrap2-reads") == named


def test_listed_env_prefixes_maps_basenames_to_prefixes(tmp_path, monkeypatch, no_conda_prefix):
    first = _fake_env(str(tmp_path / "a" / "metawrap2-reads"))
    second = _fake_env(str(tmp_path / "b" / "metawrap2-bins"))
    _listing(monkeypatch, [first, second])
    found = config.listed_env_prefixes()
    assert found["metawrap2-reads"] == first
    assert found["metawrap2-bins"] == second


def test_a_directory_that_is_gone_is_not_reported(tmp_path, monkeypatch, no_conda_prefix):
    """`~/.conda/environments.txt` outlives deleted envs, so a listed path may not exist."""
    _listing(monkeypatch, [str(tmp_path / "environments" / "metawrap2-reads")])
    assert config.conda_env_exists("metawrap2-reads") is False


def _with_conda_envs(monkeypatch, module):
    """`doctor` reports envs only when they are in use; this machine may have them off."""
    settings = config.load_settings(None)
    settings.use_conda_envs = True
    monkeypatch.setattr(module, "load_settings", lambda cfg=None: settings)


def test_doctor_prints_the_prefix_of_an_out_of_root_env(tmp_path, monkeypatch, capsys):
    """The reporter could not tell which environment `doctor` was looking at."""
    from metawrap2.commands import check as _check

    prefix = _fake_env(str(tmp_path / "environments" / "metawrap2-reads"))
    monkeypatch.setattr(_check, "conda_env_exists", lambda env: True)
    monkeypatch.setattr(_check, "env_prefix", lambda env: prefix)
    monkeypatch.setattr(_check, "prefix_in_active_root", lambda p: False)
    monkeypatch.setattr(_check, "envs_for_command", lambda module, argv: ["metawrap2-reads"])
    _with_conda_envs(monkeypatch, _check)
    _check.check_command("read_qc")
    printed = capsys.readouterr().out
    assert "conda env at %s" % prefix in printed


def test_doctor_stays_quiet_about_a_prefix_inside_the_active_root(tmp_path, monkeypatch, capsys):
    """The ordinary case prints no path, because the name is enough to find it."""
    from metawrap2.commands import check as _check

    prefix = _fake_env(str(tmp_path / "root" / "envs" / "metawrap2-reads"))
    monkeypatch.setattr(_check, "conda_env_exists", lambda env: True)
    monkeypatch.setattr(_check, "env_prefix", lambda env: prefix)
    monkeypatch.setattr(_check, "prefix_in_active_root", lambda p: True)
    monkeypatch.setattr(_check, "envs_for_command", lambda module, argv: ["metawrap2-reads"])
    _with_conda_envs(monkeypatch, _check)
    _check.check_command("read_qc")
    printed = capsys.readouterr().out
    assert prefix not in printed
    assert "conda env" in printed
