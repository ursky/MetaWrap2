"""`doctor` probes a tool in every opt-in environment, under the name each is reached by.

The two tool registries are keyed differently: `OPTIONAL_ENV_TOOLS` by the flag or tool name
(``mw2norm``, ``semibin2``, ``amber``) and `OPTIONAL_TOOLS_BY_MODULE` by the env's base name
(``norm``, ``learned``, ``benchmark-amber``). `doctor._tools_for` read only the second, so for a
name that exists only in the first it found nothing to probe and reported the env as OK with
"0/0 tools OK" without running anything.

That matters for `doctor --fix`, which re-checks the names it rebuilt, and those come from the
flag: a rebuild of `metawrap2-norm` that still had no compiled `mw2norm` was reported healthy and
`--fix` returned 0.
"""

from __future__ import annotations

import pytest

from metawrap2.commands import doctor
from metawrap2.config import OPTIONAL_ENV_TOOLS, OPTIONAL_ENVS


@pytest.mark.parametrize("flag", sorted(OPTIONAL_ENVS))
def test_every_opt_in_environment_has_tools_to_probe_under_its_flag(flag):
    """A name a user or `repair()` can pass resolves to at least one tool."""
    env = OPTIONAL_ENVS[flag]
    assert doctor._tools_for(
        flag, env
    ), "%s resolves to no tool, so doctor would report %s as '0/0 tools OK' without probing it" % (
        flag,
        env,
    )


@pytest.mark.parametrize("flag", sorted(OPTIONAL_ENVS))
def test_every_opt_in_environment_has_tools_to_probe_under_its_env_name(flag):
    """The env's own base name is accepted too, which is what `install-env --all` passes."""
    env = OPTIONAL_ENVS[flag]
    base = env.removeprefix("metawrap2-")
    assert doctor._tools_for(base, env), "%s resolves to no tool" % base


def test_the_two_names_of_the_norm_env_probe_the_same_tool():
    """`mw2norm` and `norm` are the same environment and the same binary."""
    assert doctor._tools_for("mw2norm", "metawrap2-norm") == ["mw2norm"]
    assert doctor._tools_for("norm", "metawrap2-norm") == ["mw2norm"]


def test_the_flag_keyed_registry_wins_where_the_two_disagree():
    """`semibin2` is only in the flag-keyed table, and it probes all three learned binners."""
    assert doctor._tools_for("semibin2", "metawrap2-learned") == OPTIONAL_ENV_TOOLS["semibin2"]


def test_a_module_name_still_resolves_to_its_own_tools():
    """Adding the second lookup must not shadow a module of the same name."""
    from metawrap2.config import MODULE_TOOLS

    assert doctor._tools_for("binning", "metawrap2-bins") == MODULE_TOOLS["binning"]


def test_a_shared_env_name_still_resolves_to_the_union_of_its_modules():
    """`bins` is no module's name, so the tools come from every module that uses the env."""
    tools = doctor._tools_for("bins", "metawrap2-bins")
    assert "metabat2" in tools and "samtools" in tools


def test_a_repaired_environment_is_re_checked_against_real_tools(monkeypatch, capsys):
    """`repair()` re-checks what it rebuilt, and the re-check has tools to run.

    With none, `n_missing == n_broken == 0` made the row OK and `--fix` printed "All rebuilt
    environments are healthy" over an env whose binary was still absent.
    """
    probed = []

    def fake_probe(env, tool):
        probed.append((env, tool))
        return doctor.BROKEN, "not found"

    monkeypatch.setattr(doctor, "_probe_tool", fake_probe)
    monkeypatch.setattr(doctor, "conda_env_exists", lambda env: True)
    monkeypatch.setattr(doctor, "env_prefix", lambda env: None)
    # repair() imports install-env's main inside the function, so patch it at the source.
    from metawrap2.commands import install_env

    monkeypatch.setattr(install_env, "main", lambda argv: 0)

    damaged = [
        {
            "module": "mw2norm",
            "env": "metawrap2-norm",
            "status": doctor.BROKEN,
            "conda": True,
            "detail": "",
        }
    ]
    rc = doctor.repair(["assembly"], damaged, threads=1, use_lock=False)

    assert ("metawrap2-norm", "mw2norm") in probed, "the re-check probed no tool"
    assert rc == 1, "an env that is still broken must not be reported healthy"
    assert "still not healthy" in capsys.readouterr().out
