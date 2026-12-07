"""`build_mw2norm` compiles the vendored read filter offline from the crates beside its source."""

import io
import os
from pathlib import Path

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


def test_the_lockfile_stays_at_version_3():
    """Cargo writes version 4 from 1.78 on, and an older cargo cannot parse it."""
    lock = Path(ie.MW2NORM_SRC, "Cargo.lock").read_text()
    assert "\nversion = 3\n" in lock
