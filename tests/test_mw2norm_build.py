"""`build_mw2norm` compiles the vendored read filter offline from the crates beside its source."""

import io
import os
from pathlib import Path

import pytest

from metawrap2.commands import install_env as ie


def test_the_build_runs_in_the_source_directory(monkeypatch):
    """Cargo reads `.cargo/config.toml` from the working directory, not from the manifest.

    The config beside the source replaces crates.io with `vendor/`. Built from anywhere else the
    replacement is not seen, so `--offline` resolves against the crates.io index and fails on a
    machine with no cargo registry cache. A warm cache hides it, which is why this asserts on the
    working directory rather than on the build succeeding.
    """
    seen = {}

    def fake_call(cmd, cwd=None, **kw):
        seen["cmd"] = cmd
        seen["cwd"] = cwd
        return 1  # stop before the install step, which needs a real env

    monkeypatch.setattr(ie.subprocess, "call", fake_call)
    rc = ie.build_mw2norm("metawrap2-norm", io.StringIO())

    assert rc == 1
    assert seen["cwd"] == ie.MW2NORM_SRC
    assert "--manifest-path" not in seen["cmd"], "a manifest path would defeat the cwd lookup"
    assert "--offline" in seen["cmd"]


def test_the_source_directory_carries_its_config_and_vendored_crates():
    """The pieces the offline build needs are in the package, not just in the repository."""
    assert os.path.isfile(os.path.join(ie.MW2NORM_SRC, "Cargo.toml"))
    assert os.path.isfile(os.path.join(ie.MW2NORM_SRC, "Cargo.lock"))

    config = os.path.join(ie.MW2NORM_SRC, ".cargo", "config.toml")
    assert os.path.isfile(config)
    text = Path(config).read_text()
    assert "vendored-sources" in text

    vendor = os.path.join(ie.MW2NORM_SRC, "vendor")
    assert os.path.isdir(os.path.join(vendor, "flate2"))
    # Every vendored crate needs the checksum file cargo verifies it against.
    for crate in os.listdir(vendor):
        assert os.path.isfile(os.path.join(vendor, crate, ".cargo-checksum.json")), (
            "%s has no .cargo-checksum.json" % crate
        )


@pytest.mark.parametrize("name", ["norm", "mw2norm"])
def test_the_compile_step_runs_under_every_name_the_norm_env_answers_to(
    name, tmp_path, monkeypatch
):
    """`install-env` compiles the binary whichever of the env's two names was passed.

    The step used to be gated on the name typed being "norm". `quickstart` passes "mw2norm" (the
    OPTIONAL_ENVS key), so a fresh install built the Rust toolchain, skipped the compile, and then
    failed its own `doctor` step with `mw2norm BROKEN`.
    """
    compiled = []
    monkeypatch.setattr(ie.subprocess, "call", lambda *a, **kw: 0)
    monkeypatch.setattr(ie, "build_mw2norm", lambda env, fh: compiled.append(env) or 0)

    _module, ok, _log = ie._create_one(
        name, "metawrap2-norm", "norm.yaml", force=False, log_dir=str(tmp_path)
    )

    assert ok
    assert compiled == ["metawrap2-norm"], "the vendored binary was not compiled for '%s'" % name


def test_no_other_env_triggers_the_rust_compile(tmp_path, monkeypatch):
    """Only the toolchain env has a binary to build, so nothing else pays for a cargo call."""
    compiled = []
    monkeypatch.setattr(ie.subprocess, "call", lambda *a, **kw: 0)
    monkeypatch.setattr(ie, "build_mw2norm", lambda env, fh: compiled.append(env) or 0)

    ie._create_one("binning", "metawrap2-bins", "bins.yaml", force=False, log_dir=str(tmp_path))

    assert compiled == []


def test_the_lockfile_stays_at_version_3():
    """Cargo writes version 4 from 1.78 on, and an older cargo cannot parse it."""
    lock = Path(ie.MW2NORM_SRC, "Cargo.lock").read_text()
    assert "\nversion = 3\n" in lock


def test_cargo_writes_outside_the_installed_package(monkeypatch):
    """The source sits in the installed package, which a shared or system install cannot write."""
    seen = {}

    def fake_call(cmd, cwd=None, env=None, **kw):
        seen["env"] = env
        return 1

    monkeypatch.setattr(ie.subprocess, "call", fake_call)
    ie.build_mw2norm("metawrap2-norm", io.StringIO())

    build_dir = seen["env"]["CARGO_TARGET_DIR"]
    assert not build_dir.startswith(ie.MW2NORM_SRC)
    assert not os.path.exists(build_dir), "the temporary build directory is removed afterwards"


@pytest.mark.parametrize("present", [(), ("mw2norm",), ("mw2norm", "mw2depth")])
def test_an_existing_norm_env_without_its_binaries_is_compiled_into(
    present, tmp_path, monkeypatch, capsys
):
    """A failed compile left the env behind, and a plain re-run skipped it as already there."""
    prefix = tmp_path / "metawrap2-norm"
    (prefix / "bin").mkdir(parents=True)
    for tool in present:
        (prefix / "bin" / tool).write_text("")
    compiled = []
    monkeypatch.setattr(ie, "ensure_mamba", lambda: True)
    monkeypatch.setattr(ie, "conda_env_exists", lambda env: True)
    monkeypatch.setattr(ie, "env_prefix", lambda env: str(prefix))
    monkeypatch.setattr(ie, "build_mw2norm", lambda env, fh: compiled.append(env) or 0)

    assert ie.main(["norm", "--no-test", "--log-dir", str(tmp_path / "logs")]) == 0

    if len(present) == 2:
        assert compiled == []
        assert "already exists" in capsys.readouterr().out
    else:
        assert compiled == ["metawrap2-norm"]
