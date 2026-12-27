"""Tests that the wheel carries the Rust source `install-env norm` compiles.

`metawrap2 install-env norm` builds the vendored `mw2norm` from
``src/metawrap2/mw2norm/``, with ``cwd`` inside the installed package. The directory has no
``__init__.py``, so ``[tool.setuptools.packages.find]`` does not see it and every file has to be
named in ``[tool.setuptools.package-data]``. With none of it declared, `pip install metawrap2`
gave a `cwd` that does not exist and `assembly --filter-reads` could not be installed at all.

The patterns are expanded here with the `glob` module rather than with `pathlib`, because that is
what setuptools uses: `glob` skips names beginning with a dot unless the pattern says otherwise,
and `pathlib` does not. Expanding with `pathlib` reports ``.cargo/config.toml`` and the vendored
crates' ``.cargo-checksum.json`` as covered when the wheel does not have them.
"""

from __future__ import annotations

import glob
import inspect
import os
from pathlib import Path
from typing import List, Set

import pytest

try:  # Python 3.11+
    import tomllib as _toml
except ModuleNotFoundError:  # pragma: no cover
    import tomli as _toml

REPO = Path(__file__).resolve().parent.parent
PACKAGE = REPO / "src" / "metawrap2"
MW2NORM = PACKAGE / "mw2norm"


@pytest.fixture(scope="module")
def packaged_files() -> Set[str]:
    """Every file a wheel would carry, relative to the package root, as setuptools expands it."""
    with open(REPO / "pyproject.toml", "rb") as fh:
        pyproject = _toml.load(fh)
    patterns: List[str] = pyproject["tool"]["setuptools"]["package-data"]["metawrap2"]
    found: Set[str] = set()
    for pattern in patterns:
        for match in glob.glob(os.path.join(glob.escape(str(PACKAGE)), pattern), recursive=True):
            if os.path.isfile(match):
                found.add(os.path.relpath(match, PACKAGE))
    return found


def _source_files() -> Set[str]:
    """Every file under mw2norm/, relative to the package root, excluding the build directory."""
    files = set()
    for root, dirs, names in os.walk(MW2NORM):
        dirs[:] = [d for d in dirs if d != "target"]
        for name in names:
            files.add(os.path.relpath(os.path.join(root, name), PACKAGE))
    return files


def test_every_vendored_rust_file_is_shipped(packaged_files):
    """Nothing under mw2norm/ is left out of the wheel, so a new vendored crate ships too."""
    source = _source_files()
    assert source, "src/metawrap2/mw2norm/ is empty; this test is checking nothing"
    missing = sorted(source - packaged_files)
    assert not missing, (
        "under src/metawrap2/mw2norm/ but not matched by any [tool.setuptools.package-data] "
        "pattern, so absent from the wheel and unavailable to `install-env norm`: %s" % missing
    )


def test_the_cargo_config_is_shipped(packaged_files):
    """`.cargo/config.toml` is what points cargo at vendor/ instead of at crates.io.

    Named on its own because it is the one file whose absence makes `--offline` fail against the
    crates.io index rather than fail to find the source at all, and because its leading dot is
    what the first set of patterns missed.
    """
    assert os.path.join("mw2norm", ".cargo", "config.toml") in packaged_files


def test_every_vendored_crate_ships_its_checksum_file(packaged_files):
    """cargo verifies each vendored crate against its own `.cargo-checksum.json`."""
    crates = sorted(p.name for p in (MW2NORM / "vendor").iterdir() if p.is_dir())
    assert crates, "no vendored crates found; this test is checking nothing"
    for crate in crates:
        expected = os.path.join("mw2norm", "vendor", crate, ".cargo-checksum.json")
        assert expected in packaged_files, "%s would ship without its checksum file" % crate


def test_the_build_directory_is_not_shipped(packaged_files):
    """mw2norm/target/ is cargo's output directory and would add a platform binary to the wheel."""
    shipped = [f for f in packaged_files if f.startswith(os.path.join("mw2norm", "target"))]
    assert not shipped, "mw2norm/target/ is a build directory and must not ship: %s" % shipped


def test_the_crate_building_env_ships_a_python():
    """`install-env` needs a Python inside the env it compiles the crates into.

    `_build_crate` locates the directory to copy the binary into by running
    `mamba run -n <env> python` and reading `os.path.dirname(sys.executable)`. With no Python in
    that env, mamba falls through to the host interpreter and the lookup returns the host's bin
    directory: on a system install that is a directory the user cannot write, and on a user install
    it is a directory where `doctor` will not find the tool. The env file is what guarantees it,
    so the guarantee is pinned here rather than left to whoever edits that file next.
    """
    import re

    from metawrap2.commands import install_env

    env_file = Path(install_env.__file__).resolve().parent.parent / "envs" / "norm.yaml"
    text = env_file.read_text()
    assert re.search(r"^\s*-\s*python\b", text, re.MULTILINE), (
        "%s must list python: the crate build reads sys.executable inside this env to find its "
        "bin directory" % env_file
    )
    # The lookup itself, so a rewrite of _build_crate that drops the dependency makes this test
    # fail loudly rather than leaving a stale requirement pinned.
    source = inspect.getsource(install_env._build_crate) + inspect.getsource(
        install_env._build_crate_in
    )
    assert "sys.executable" in source and "python" in source
