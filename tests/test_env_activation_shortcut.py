"""Running a tool inside a conda env without one activation per call.

``<env_manager> run -n env`` activates the environment in a subshell for every command, and the
``coverage`` module launches one per sample. The runner therefore executes the env's own binary when
the env holds it and falls back to the env manager when it does not. This is a cost change and not a
fix for any known hang: an earlier attribution of a cohort-level hang to concurrent wrappers was
withdrawn after groups of 50, 36, 26 and 22 samples all completed.
"""

from __future__ import annotations

import os
from typing import ClassVar, Dict

import pytest

from metawrap2 import command


@pytest.fixture()
def runner():
    r = command.CommandRunner()
    r.configure(env_manager="mamba", dry_run=False)
    return r


def _fake_env(tmp_path, name, tool):
    prefix = tmp_path / "envs" / name
    (prefix / "bin").mkdir(parents=True)
    binary = prefix / "bin" / tool
    binary.write_text("#!/bin/sh\nexit 0\n")
    binary.chmod(0o755)
    return prefix


def test_a_tool_in_the_env_is_run_directly(runner, tmp_path, monkeypatch):
    prefix = _fake_env(tmp_path, "metawrap2-binning", "metabat2")
    monkeypatch.setattr("metawrap2.config.env_prefix", lambda env: str(prefix))
    argv, extra = runner.in_env("metawrap2-binning", ["metabat2", "-i", "a.fa"])
    assert argv == [str(prefix / "bin" / "metabat2"), "-i", "a.fa"]
    assert "mamba" not in argv[0]
    # Activation is what a tool can observe of it: its own env first on PATH, and CONDA_PREFIX.
    assert extra["PATH"].split(os.pathsep)[0] == str(prefix / "bin")
    assert extra["CONDA_PREFIX"] == str(prefix)


def test_a_sibling_tool_of_the_same_env_is_still_reachable(runner, tmp_path, monkeypatch):
    """CheckM2 calls diamond, GTDB-Tk calls prodigal: the env's bin has to stay on PATH."""
    prefix = _fake_env(tmp_path, "metawrap2-binqc", "checkm2")
    sibling = prefix / "bin" / "diamond"
    sibling.write_text("#!/bin/sh\nexit 0\n")
    sibling.chmod(0o755)
    monkeypatch.setattr("metawrap2.config.env_prefix", lambda env: str(prefix))
    _, extra = runner.in_env("metawrap2-binqc", ["checkm2", "predict"])
    for directory in extra["PATH"].split(os.pathsep):
        if os.access(os.path.join(directory, "diamond"), os.X_OK):
            return
    raise AssertionError("the env's own diamond is not on the child's PATH: %s" % extra["PATH"])


def test_a_tool_the_env_does_not_hold_falls_back_to_the_env_manager(runner, tmp_path, monkeypatch):
    """The fallback enters the env by prefix, because this one is outside the active root.

    A tmp_path env is exactly the case GitHub issue 11 reports: it exists and works, and ``-n``
    could never find it, so the fallback has to name the prefix.
    """
    prefix = _fake_env(tmp_path, "metawrap2-binning", "metabat2")
    monkeypatch.setattr("metawrap2.config.env_prefix", lambda env: str(prefix))
    monkeypatch.setattr("metawrap2.config.prefix_in_active_root", lambda p: False)
    monkeypatch.setattr(command.shutil, "which", lambda name: "/usr/bin/" + name)
    argv, extra = runner.in_env("metawrap2-binning", ["semibin2", "single_easy_bin"])
    assert argv[:2] == ["mamba", "run"]
    assert argv[-4:] == ["-p", str(prefix), "semibin2", "single_easy_bin"]
    assert extra == {}


def test_an_env_inside_the_active_root_is_still_entered_by_name(runner, tmp_path, monkeypatch):
    """`-n` stays the form for a normal named env, which is what every existing install uses."""
    prefix = _fake_env(tmp_path, "metawrap2-binning", "metabat2")
    monkeypatch.setattr("metawrap2.config.env_prefix", lambda env: str(prefix))
    monkeypatch.setattr("metawrap2.config.prefix_in_active_root", lambda p: True)
    # An active root to compare with; without one the env is entered by prefix (see below).
    monkeypatch.setattr("metawrap2.config.active_conda_root", lambda: str(tmp_path))
    monkeypatch.setattr(command.shutil, "which", lambda name: "/usr/bin/" + name)
    argv, _extra = runner.in_env("metawrap2-binning", ["semibin2", "single_easy_bin"])
    assert argv[-4:] == ["-n", "metawrap2-binning", "semibin2", "single_easy_bin"]


def test_a_dry_run_never_embeds_a_machine_path(runner, tmp_path, monkeypatch):
    """A printed plan has to be runnable by hand on another machine, so it keeps `-n`."""
    prefix = _fake_env(tmp_path, "metawrap2-binning", "metabat2")
    monkeypatch.setattr("metawrap2.config.env_prefix", lambda env: str(prefix))
    monkeypatch.setattr("metawrap2.config.prefix_in_active_root", lambda p: False)
    runner.dry_run = True
    argv = runner.env_prefix("metawrap2-binning")
    assert argv[-2:] == ["-n", "metawrap2-binning"]
    assert str(prefix) not in " ".join(argv)


def test_a_missing_env_falls_back_to_the_env_manager(runner, monkeypatch):
    monkeypatch.setattr("metawrap2.config.env_prefix", lambda env: None)
    monkeypatch.setattr(command.shutil, "which", lambda name: "/usr/bin/" + name)
    argv, extra = runner.in_env("metawrap2-binning", ["metabat2"])
    assert argv[:2] == ["mamba", "run"] and extra == {}


def test_no_env_is_left_alone(runner):
    assert runner.in_env(None, ["metabat2", "-i", "a.fa"]) == (["metabat2", "-i", "a.fa"], {})


def test_a_dry_run_prints_the_portable_form(runner, tmp_path, monkeypatch):
    """The printed plan must be runnable on another machine, so it keeps the env-manager form."""
    prefix = _fake_env(tmp_path, "metawrap2-binning", "metabat2")
    monkeypatch.setattr("metawrap2.config.env_prefix", lambda env: str(prefix))
    monkeypatch.setattr(command.shutil, "which", lambda name: "/usr/bin/" + name)
    runner.configure(dry_run=True)
    argv, extra = runner.in_env("metawrap2-binning", ["metabat2"])
    assert argv[:2] == ["mamba", "run"] and extra == {}


def test_the_recorded_command_names_the_env_not_this_machine(tmp_path, monkeypatch):
    """A provenance record with an absolute env path is neither portable nor reproducible."""
    prefix = _fake_env(tmp_path, "metawrap2-binning", "metabat2")
    monkeypatch.setattr("metawrap2.config.env_prefix", lambda env: str(prefix))

    recorded = []

    class Rec:
        databases: ClassVar[Dict[str, str]] = {}

        def record_command(self, cmd):
            recorded.append(cmd)

    r = command.CommandRunner()
    r.configure(env_manager="mamba", dry_run=False, recorder=Rec())
    r.run(["metabat2", "-i", "a.fa"], env="metawrap2-binning", tool="metabat2")
    assert recorded == ["mamba run -n metawrap2-binning metabat2 -i a.fa"]
    assert str(prefix) not in recorded[0]


def test_an_env_with_activation_hooks_goes_through_the_env_manager(runner, tmp_path, monkeypatch):
    """A hook can export a database or library path, which PATH and CONDA_PREFIX cannot replace.

    The naive form of this shortcut, run at scale on another machine, left 1,159 bins binned but
    unscoreable because the tool it launched could not find a sibling binary. The env manager is
    the only thing that runs the hooks, so an env carrying any is never shortcut.
    """
    prefix = _fake_env(tmp_path, "metawrap2-binqc", "checkm2")
    hooks = prefix / "etc" / "conda" / "activate.d"
    hooks.mkdir(parents=True)
    (hooks / "checkm2_db.sh").write_text("export CHECKM2DB=/somewhere/db\n")
    monkeypatch.setattr("metawrap2.config.env_prefix", lambda env: str(prefix))
    # As in the other fallback tests: the env manager has to resolve for the fallback to be
    # reportable, and it is not installed on CI.
    monkeypatch.setattr(command.shutil, "which", lambda name: "/usr/bin/" + name)
    argv, extra = runner.in_env("metawrap2-binqc", ["checkm2", "predict"])
    assert extra == {}
    # The env manager runs it, rather than the shortcut invoking the binary directly. The env is
    # named by prefix here because a tmp_path env is outside the active root; what this test pins
    # is that the hooks are honoured, not which selector reaches them.
    assert argv[0] == "mamba" and "run" in argv
    assert os.path.join(str(prefix), "bin", "checkm2") != argv[0]


def test_an_env_whose_hook_directory_is_empty_still_takes_the_shortcut(
    runner, tmp_path, monkeypatch
):
    """conda creates the directory for many envs; only scripts in it matter."""
    prefix = _fake_env(tmp_path, "metawrap2-binqc", "checkm2")
    (prefix / "etc" / "conda" / "activate.d").mkdir(parents=True)
    monkeypatch.setattr("metawrap2.config.env_prefix", lambda env: str(prefix))
    argv, extra = runner.in_env("metawrap2-binqc", ["checkm2", "predict"])
    assert argv[0] == str(prefix / "bin" / "checkm2")
    assert extra["CONDA_PREFIX"] == str(prefix)
