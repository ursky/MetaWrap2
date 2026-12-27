"""Tests that the packaging metadata stays consistent with pyproject.toml.

Runtime requirements are declared in four places: `pyproject.toml`, the conda recipe
(`packaging/conda_pkg/meta.yaml`), the Docker image and the Apptainer definition. Each is read only by its own
tool, so nothing else catches drift. Three had fallen behind: they still required Python 3.8 after
the minimum became 3.10, and the conda recipe listed only biopython after the plotting stack became
a hard requirement.

All four are compared here, and by version bound rather than by package name: a names-only
comparison called the conda recipe consistent while it carried floors and no ceilings, which is
the failure mode the comment on pyproject's dependencies describes.
"""

from __future__ import annotations

import os
import re
from typing import Dict, List

import pytest

try:  # Python 3.11+
    import tomllib as _toml
except ModuleNotFoundError:  # pragma: no cover
    import tomli as _toml

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def read(path: str) -> str:
    with open(os.path.join(REPO, path)) as fh:
        return fh.read()


@pytest.fixture(scope="module")
def pyproject() -> Dict:
    with open(os.path.join(REPO, "pyproject.toml"), "rb") as fh:
        return _toml.load(fh)


def requirement_names(pyproject: Dict) -> List[str]:
    """The distribution names in [project].dependencies, without version specifiers."""
    names = []
    for spec in pyproject["project"]["dependencies"]:
        name = re.split(r"[<>=!~;\[ ]", spec.strip(), maxsplit=1)[0]
        if name:
            names.append(name.lower())
    return names


# --- the version is stated in three places ------------------------------------------------


def test_the_version_is_the_same_in_every_file_that_states_it():
    """CITATION.cff and the conda recipe state the same version as metawrap2.__version__."""
    import re

    from metawrap2 import __version__

    for name, pattern in (
        ("CITATION.cff", r'^version:\s*"([^"]+)"'),
        (os.path.join("packaging", "conda_pkg", "meta.yaml"), r'^\s*version:\s*"([^"]+)"'),
    ):
        with open(os.path.join(REPO, name)) as fh:
            found = re.search(pattern, fh.read(), re.MULTILINE)
        assert found, "%s states no version" % name
        assert found.group(1) == __version__, "%s says %s, not %s" % (
            name,
            found.group(1),
            __version__,
        )


# --- what ships inside the wheel -----------------------------------------------------------


def test_every_env_yaml_sits_inside_the_package():
    """Anything outside src/metawrap2/ is absent from an installed wheel."""
    assert not os.path.isdir(
        os.path.join(REPO, "envs")
    ), "envs/ at the repo root is not shipped in the wheel; it belongs in src/metawrap2/envs/"
    inside = os.path.join(REPO, "src", "metawrap2", "envs")
    assert os.path.isdir(inside)
    assert [f for f in os.listdir(inside) if f.endswith(".yaml")]


def test_the_pre_commit_hooks_run_the_same_formatter_versions_ci_does(pyproject):
    """The pre-commit hook revs for black, isort and ruff match the dev-extra pins used by CI.

    A mismatch (ruff v0.6.9 against 0.16.8, black 24.8.0 against 26.5.1) caused two CI failures on
    code that passed the local hooks.
    """
    import re

    pins = {}
    for spec in pyproject["project"]["optional-dependencies"]["dev"]:
        found = re.match(r"^\s*([A-Za-z0-9_.-]+)==([^;\s]+)", spec)
        if found:
            pins[found.group(1).lower()] = found.group(2)

    with open(os.path.join(REPO, ".pre-commit-config.yaml")) as fh:
        config = fh.read()
    hooks = {
        "black": r"psf/black\s*\n\s*rev:\s*v?(\S+)",
        "isort": r"pycqa/isort\s*\n\s*rev:\s*v?(\S+)",
        "ruff": r"ruff-pre-commit\s*\n\s*rev:\s*v?(\S+)",
    }
    for tool, pattern in hooks.items():
        found = re.search(pattern, config)
        assert found, "no %s hook found in .pre-commit-config.yaml" % tool
        assert tool in pins, "%s is not pinned with == in pyproject's dev extras" % tool
        assert (
            found.group(1) == pins[tool]
        ), "the %s pre-commit hook is %s but CI installs %s; set both to the same version" % (
            tool,
            found.group(1),
            pins[tool],
        )


#: Imports the dependency check skips: the package itself, and tomllib (stdlib from 3.11) with its
#: 3.10 stand-in tomli.
_IMPORT_EXEMPT = ("metawrap2", "tomli", "tomllib")

#: Import name -> distribution name, where they differ.
_DIST_FOR_IMPORT = {
    "Bio": "biopython",
    "yaml": "pyyaml",
    "skbio": "scikit-bio",
    "sklearn": "scikit-learn",
}


def _module_level_imports(path: str) -> set:
    """Top-level names imported when *path* is imported, excluding imports inside functions."""
    import ast
    import sys

    with open(path) as fh:
        tree = ast.parse(fh.read())
    names = set()
    pending = list(tree.body)
    while pending:
        node = pending.pop()
        if isinstance(node, (ast.Try, ast.If)):
            # Guarded imports still run at import time; only the body counts, since the except
            # branch is the fallback.
            pending.extend(node.body)
            continue
        if isinstance(node, ast.Import):
            names.update(alias.name.split(".")[0] for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
            names.add(node.module.split(".")[0])
    return {n for n in names if n not in sys.stdlib_module_names and n not in _IMPORT_EXEMPT}


def test_every_import_that_runs_at_import_time_is_a_declared_dependency(pyproject):
    """Every module-level third-party import is listed in [project].dependencies.

    Guards against a repeat of pyrodigal, imported at the top of genecall.py but not declared, which
    made `import metawrap2.genecall` fail on a clean install. Imports inside functions are treated
    as optional and not checked.
    """
    declared = set(requirement_names(pyproject))
    missing = {}
    for root, _dirs, files in os.walk(os.path.join(REPO, "src", "metawrap2")):
        for name in files:
            if not name.endswith(".py"):
                continue
            path = os.path.join(root, name)
            for module in _module_level_imports(path):
                dist = _DIST_FOR_IMPORT.get(module, module).lower()
                if dist not in declared:
                    missing.setdefault(dist, []).append(os.path.relpath(path, REPO))
    assert not missing, "imported at module level but not in [project].dependencies: %s" % missing


def test_the_conda_recipe_declares_what_pyproject_declares(pyproject):
    """The conda recipe's run requirements match pyproject's dependencies."""
    pip_names = set(requirement_names(pyproject)) - {"tomli"}
    with open(os.path.join(REPO, "packaging", "conda_pkg", "meta.yaml")) as fh:
        run = fh.read().split("  run:", 1)[1].split("\n\n", 1)[0]
    conda_names = {
        re.sub(r"-base$", "", m.group(1).lower())
        for m in re.finditer(r"^\s*-\s*([A-Za-z0-9_.-]+)", run, re.MULTILINE)
    } - {"python", "tomli"}
    assert pip_names == conda_names, "pyproject only: %s; meta.yaml only: %s" % (
        sorted(pip_names - conda_names),
        sorted(conda_names - pip_names),
    )


def _bounds(spec: str) -> Dict[str, str]:
    """``{">=": "1.3", "<": "4"}`` for one requirement string, from either declaration style."""
    return {
        m.group(1): m.group(2) for m in re.finditer(r"(>=|<=|<|>|==)\s*([0-9][0-9a-zA-Z.*]*)", spec)
    }


def _pyproject_bounds(pyproject: Dict) -> Dict[str, Dict[str, str]]:
    """The version bounds pyproject states, keyed by distribution name."""
    found = {}
    for spec in pyproject["project"]["dependencies"]:
        name = re.split(r"[<>=!~;\[ ]", spec.strip(), maxsplit=1)[0].lower()
        found[name] = _bounds(spec)
    return found


def _recipe_run_bounds() -> Dict[str, Dict[str, str]]:
    """The version bounds the conda recipe's `run:` section states, keyed by package name."""
    run = read(os.path.join("packaging", "conda_pkg", "meta.yaml")).split("  run:", 1)[1]
    run = run.split("\n\n", 1)[0]
    found = {}
    for line in run.splitlines():
        entry = re.match(r"^\s*-\s*([A-Za-z0-9_.-]+)\s*(.*?)(?:\s*#.*)?$", line)
        if entry:
            found[re.sub(r"-base$", "", entry.group(1).lower())] = _bounds(entry.group(2))
    return found


def test_the_conda_recipe_carries_the_same_version_bounds_as_pyproject(pyproject):
    """Both ends of every bound agree, not just the package names.

    pyproject argues at length for upper bounds, having been broken by pandas 3 and numpy 2.5.
    The recipe had floors only, so `conda install metawrap2` reproduced exactly that failure
    while a names-only comparison reported the two files as consistent.
    """
    declared = _pyproject_bounds(pyproject)
    recipe = _recipe_run_bounds()
    wrong = {}
    for name, bounds in declared.items():
        if name not in recipe:
            continue  # the names are compared by the test above
        if recipe[name] != bounds:
            wrong[name] = "pyproject %s, meta.yaml %s" % (bounds, recipe[name])
    assert not wrong, (
        "version bounds differ between pyproject.toml and the conda recipe: %s" % wrong
    )


def test_the_conda_recipe_builds_the_version_it_declares():
    """`source.git_rev` names the release tag, so a rebuild cannot pick up a later main.

    Without it conda-build checks out the remote HEAD, and the package labelled with the version
    above holds whatever the default branch had moved on to.
    """
    recipe = read(os.path.join("packaging", "conda_pkg", "meta.yaml"))
    version = re.search(r'^\s*version:\s*"([^"]+)"', recipe, re.MULTILINE)
    assert version, "the recipe states no version"
    rev = re.search(r"^\s*git_rev:\s*(\S+)", recipe, re.MULTILINE)
    assert rev, "the recipe has no source.git_rev, so conda-build would take the remote HEAD"
    assert rev.group(1) == "v%s" % version.group(
        1
    ), "the recipe declares version %s but builds %s" % (version.group(1), rev.group(1))


def test_the_conda_recipe_installs_both_console_commands(pyproject):
    """Both names pyproject declares are entry points of the conda package."""
    recipe = read(os.path.join("packaging", "conda_pkg", "meta.yaml"))
    block = recipe.split("entry_points:", 1)[1].split("\n\n", 1)[0]
    declared = set(pyproject["project"]["scripts"])
    in_recipe = {m.group(1) for m in re.finditer(r"^\s*-\s*(\S+)\s*=", block, re.MULTILINE)}
    assert declared == in_recipe, "pyproject only: %s; recipe only: %s" % (
        sorted(declared - in_recipe),
        sorted(in_recipe - declared),
    )


#: The two container recipes, which declare the same runtime stack a third and fourth time.
CONTAINER_RECIPES = (
    os.path.join("packaging", "containers", "Dockerfile"),
    os.path.join("packaging", "containers", "metawrap2.def"),
)


@pytest.mark.parametrize("recipe", CONTAINER_RECIPES)
def test_every_container_recipe_installs_every_runtime_dependency(recipe, pyproject):
    """The conda line in each container covers all of [project].dependencies.

    pyrodigal and pyhmmer were absent from both, so the later `pip install` fetched them from
    PyPI, which is the one thing the comment above that line says it exists to avoid.
    """
    text = read(recipe)
    missing = [
        name
        for name in requirement_names(pyproject)
        if name != "tomli" and name not in text.replace("matplotlib-base", "matplotlib")
    ]
    assert not missing, "%s does not install: %s" % (recipe, missing)


@pytest.mark.parametrize("recipe", CONTAINER_RECIPES)
def test_every_env_yaml_a_container_recipe_names_exists(recipe):
    """The example env paths resolve. Both named envs/binning.yaml, which never existed.

    The specs live under src/metawrap2/envs/ and are named after the environment rather than the
    module, so the binning tools come from bins.yaml.
    """
    text = read(recipe)
    named = re.findall(r"[\w./-]*envs/[\w.-]+\.yaml", text)
    assert named, "%s names no env yaml, so this test is checking nothing" % recipe
    for path in named:
        inside = path.split("envs/", 1)[1]
        assert os.path.isfile(
            os.path.join(REPO, "src", "metawrap2", "envs", inside)
        ), "%s names %s, which is not an env spec in this tree" % (recipe, path)


@pytest.mark.parametrize("recipe", CONTAINER_RECIPES)
def test_every_container_recipe_states_its_own_path(recipe):
    """The build command in each recipe's header names where the file actually is.

    Both said `containers/...` after the recipes moved under packaging/, so the documented
    build command could not find them.
    """
    text = read(recipe)
    assert os.path.basename(recipe) in text
    stale = [
        line
        for line in text.splitlines()
        if "containers/" in line and "packaging/containers/" not in line
    ]
    assert not stale, "%s refers to the pre-move path: %s" % (recipe, stale)


def test_the_noarch_conda_recipe_uses_no_python_selectors():
    """conda-build evaluates a selector once, on the build interpreter, for a noarch package.

    `tomli  # [py<311]` was therefore dropped from a package built on Python 3.11 or later, and
    that package then failed to import on the 3.10 its `python >=3.10` allows.
    """
    recipe = read(os.path.join("packaging", "conda_pkg", "meta.yaml"))
    assert re.search(r"^\s*noarch:\s*python", recipe, re.MULTILINE)
    selectors = re.findall(r"^\s*-[^#\n]*#\s*\[[^\]]*\]", recipe, re.MULTILINE)
    assert not selectors, "selectors in a noarch recipe: %s" % selectors
    assert re.search(r"^\s*-\s*tomli\b", recipe, re.MULTILINE)
