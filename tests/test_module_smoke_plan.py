"""The module smoke plan (tests/module_smoke.py) covers every module, and the workflow matches it.

The smoke workflow itself needs conda and the real tools, so it runs on release branches, tags and
nightly. These checks run with the unit tests, so a new module that the plan forgets, or a skip
that the workflow file does not explain, is caught on the commit that adds it.
"""

from __future__ import annotations

import importlib.util
import os
import re
import sys

import pytest

from metawrap2 import cli as _cli
from metawrap2 import outputs as _outputs
from metawrap2.config import MODULE_ENVS, OPTIONAL_ENVS, resolve_env_name

#: Modules whose env is not in MODULE_ENVS.
_OTHER_ENVS = {"filter_reads": OPTIONAL_ENVS["mw2norm"]}

HERE = os.path.dirname(os.path.abspath(__file__))
WORKFLOW = os.path.join(os.path.dirname(HERE), ".github", "workflows", "module-smoke.yml")


@pytest.fixture(scope="module")
def smoke():
    spec = importlib.util.spec_from_file_location(
        "_module_smoke", os.path.join(HERE, "module_smoke.py")
    )
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    # Registered before it runs: dataclasses look their module up in sys.modules.
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _cases(smoke):
    return [case for group in smoke.GROUPS for case in group.cases]


def test_every_module_is_run_or_skipped_with_a_reason(smoke):
    run = {case.module for case in _cases(smoke)}
    skipped = set(smoke.SKIPPED)
    assert not run & skipped, "run and skipped: %s" % sorted(run & skipped)
    assert run | skipped == set(_cli.MODULES), "neither run nor skipped: %s" % sorted(
        set(_cli.MODULES) - run - skipped
    )
    assert all(reason.strip() for reason in smoke.SKIPPED.values())


def test_the_workflow_lists_every_skip(smoke):
    with open(WORKFLOW) as fh:
        header = fh.read().split("\non:", 1)[0]
    for module in smoke.SKIPPED:
        assert re.search(r"^#\s+%s\s+needs" % re.escape(module), header, re.MULTILINE), module


def test_case_names_are_unique_and_dependencies_come_first(smoke):
    for group in smoke.GROUPS:
        seen = set()
        for case in group.cases:
            assert case.name not in seen, case.name
            for before in case.after:
                assert before in seen, "%s runs before %s, which it reads" % (case.name, before)
            seen.add(case.name)
    names = [case.name for case in _cases(smoke)]
    assert len(names) == len(set(names))


def test_every_case_writes_to_its_own_output_and_names_a_real_module(smoke):
    for case in _cases(smoke):
        assert case.module in _cli.MODULES
        assert case.module in _outputs.MODULE_OUTPUTS
        assert "{out}" in case.argv, case.name


def test_every_group_installs_the_envs_its_cases_use(smoke):
    for group in smoke.GROUPS:
        have = {resolve_env_name(name) for name in group.envs}
        assert None not in have, (group.name, group.envs)
        envs = dict(MODULE_ENVS, **_OTHER_ENVS)
        wanted = {envs[c.module] for c in group.cases if c.module in envs}
        assert wanted <= have, (group.name, sorted(wanted - have))


def test_the_fixture_inputs_are_built(smoke, tmp_path):
    smoke.prepare(str(tmp_path))
    for name in (
        "reads/tiny_1.fastq",
        "reads/s2_2.fastq",
        "assembly.fa",
        "kos.tsv",
        "long_table.tsv",
        "groups.tsv",
        "alignment.fasta",
    ):
        assert os.path.getsize(tmp_path / name) > 0, name
    assert sorted(os.listdir(tmp_path / "gold_bins")) == [
        "genome_A.fa",
        "genome_B.fa",
        "genome_C.fa",
    ]
    assert len(os.listdir(tmp_path / "gold_bins_b")) == 4


def test_the_workflow_runs_where_ci_runs_its_full_matrix():
    with open(WORKFLOW) as fh:
        text = fh.read()
    triggers = text.split("\non:", 1)[1].split("\njobs:", 1)[0]
    assert '"release/**"' in triggers
    assert '"v*"' in triggers
    assert "schedule:" in triggers
    assert "pull_request" not in triggers
