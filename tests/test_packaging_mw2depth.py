"""Tests that the wheel carries the Rust source the depth stage's consumer is compiled from.

Same shape as tests/test_packaging_mw2norm.py and for the same reason: ``src/metawrap2/mw2depth/``
has no ``__init__.py``, so ``[tool.setuptools.packages.find]`` does not see it and every file has
to be named in ``[tool.setuptools.package-data]``. `mw2norm` shipped without its vendored crates
for two releases and `assembly --filter-reads` could not be installed at all; the depth consumer
would fail the same way, except that the stage falls back to pandas, so it would be slow rather
than broken and nobody would be told.

The patterns are expanded with `glob`, not `pathlib`, because that is what setuptools uses: `glob`
skips names beginning with a dot. This crate has no dotted files to miss, since it has no
dependencies and so no ``vendor/`` and no ``.cargo/config.toml``.
"""

from __future__ import annotations

import glob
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
MW2DEPTH = PACKAGE / "mw2depth"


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
    """Every file under mw2depth/, relative to the package root, excluding the build directory."""
    files = set()
    for root, dirs, names in os.walk(MW2DEPTH):
        dirs[:] = [d for d in dirs if d != "target"]
        for name in names:
            files.add(os.path.relpath(os.path.join(root, name), PACKAGE))
    return files


#: What ``[tool.setuptools.package-data]`` needs for this crate, named here so the failure says
#: what to add rather than only what is missing.
NEEDED_PATTERNS = (
    '"mw2depth/Cargo.toml",',
    '"mw2depth/Cargo.lock",',
    '"mw2depth/src/**/*",',
)


def test_every_file_the_consumer_is_built_from_is_shipped(packaged_files):
    source = _source_files()
    assert source, "src/metawrap2/mw2depth/ is empty; this test is checking nothing"
    missing = sorted(source - packaged_files)
    assert not missing, (
        "under src/metawrap2/mw2depth/ but not matched by any [tool.setuptools.package-data] "
        "pattern, so absent from the wheel and unavailable to `install-env`: %s\n"
        "Add to the metawrap2 package-data list in pyproject.toml:\n    %s"
        % (missing, "\n    ".join(NEEDED_PATTERNS))
    )


def test_the_lockfile_ships_beside_the_manifest(packaged_files):
    """``cargo build --offline`` resolves from the lockfile, and a wheel is not a checkout."""
    assert os.path.join("mw2depth", "Cargo.lock") in packaged_files
    assert os.path.join("mw2depth", "Cargo.toml") in packaged_files


def test_the_build_directory_is_not_shipped(packaged_files):
    """mw2depth/target/ is cargo's output and would put a platform binary in the wheel."""
    shipped = [f for f in packaged_files if f.startswith(os.path.join("mw2depth", "target"))]
    assert not shipped, "mw2depth/target/ is a build directory and must not ship: %s" % shipped


def test_the_crate_has_no_dependency_to_vendor():
    """Nothing to fetch is the cheapest way to be offline, and it cannot ship half a vendor tree.

    `mw2norm` needs flate2 and so needs vendored crates, each verified against a
    ``.cargo-checksum.json`` that setuptools' glob once skipped. This crate is std only, so if a
    dependency is added here, the vendoring and the dotted package-data patterns have to come with
    it, and this test is what says so.
    """
    manifest = (MW2DEPTH / "Cargo.toml").read_text()
    body = manifest.split("[dependencies]", 1)
    assert len(body) == 2, "the manifest should declare a [dependencies] table, even if empty"
    declared = []
    for line in body[1].splitlines():
        if line.strip().startswith("["):
            break  # the next table, [profile.release]
        if line.strip() and not line.strip().startswith("#"):
            declared.append(line.strip())
    assert not declared, "a dependency needs vendor/ and the dotted patterns: %s" % declared
    assert not (MW2DEPTH / "vendor").exists()
    # The lockfile is the other half of the same claim: nothing to resolve, nothing to fetch.
    locked = [
        line.split('"')[1]
        for line in (MW2DEPTH / "Cargo.lock").read_text().splitlines()
        if line.startswith("name = ")
    ]
    assert locked == ["mw2depth"], "the lockfile names a dependency to vendor: %s" % locked
