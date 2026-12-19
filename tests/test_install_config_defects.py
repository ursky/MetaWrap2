"""install-env, install-db, quickstart and config parsing: completeness, env selection, paths."""

from __future__ import annotations

import os

import pytest

import metawrap2.config as config_mod
from metawrap2 import command, dbcheck
from metawrap2.commands import config_cmd, doctor, install_db, install_env, quickstart
from metawrap2.config import MODULE_ENVS, check_config, load_settings

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


# --- install-env builds the separate envs a module's default run uses --------------------------


@pytest.fixture
def fake_builds(monkeypatch, tmp_path):
    """No env exists until `_create_one` builds it; doctor sees the same set and probes OK."""
    built = set()

    def create(module, env, yaml, force, log_dir, lock=None):
        built.add(env)
        return module, True, str(tmp_path / "x.log")

    monkeypatch.setattr(install_env, "ensure_mamba", lambda: True)
    monkeypatch.setattr(install_env, "conda_env_exists", lambda env: env in built)
    monkeypatch.setattr(install_env, "_create_one", create)
    monkeypatch.setattr(doctor, "conda_env_exists", lambda env: env in built)
    monkeypatch.setattr(doctor, "_probe_tool", lambda env, tool: (doctor.OK, "ok"))
    monkeypatch.setattr(doctor, "_foreign_prefix_note", lambda env: "")
    return built


def test_installing_assembly_builds_the_norm_env_and_verifies(fake_builds, tmp_path):
    """The End-to-end workflow's `install-env read_qc assembly` passes its own doctor check."""
    argv = ["read_qc", "assembly", "-t", "1", "--from-lock", "--log-dir", str(tmp_path)]
    assert install_env.main(argv) == 0
    assert fake_builds == {"metawrap2-reads", "metawrap2-norm"}


def test_default_run_envs_per_module():
    assert install_env.default_run_envs(["assembly"]) == ["mw2norm"]
    assert install_env.default_run_envs(["bin_refinement"]) == ["checkm2"]
    assert set(install_env.default_run_envs(["binning"])) == {"mw2norm", "learned"}
    assert install_env.default_run_envs(["read_qc", "reads"]) == []


def test_an_env_name_builds_only_that_env(fake_builds, tmp_path):
    assert install_env.main(["reads", "--no-test", "--log-dir", str(tmp_path)]) == 0
    assert fake_builds == {"metawrap2-reads"}


def test_a_default_env_named_alongside_its_module_is_queued_once(fake_builds, tmp_path, capsys):
    assert install_env.main(["assembly", "mw2norm", "--no-test", "--log-dir", str(tmp_path)]) == 0
    out = capsys.readouterr().out
    assert "already covered by this run" not in out
    assert "Also installing" not in out


# --- quickstart installs the default modules' databases ---------------------------------------


@pytest.fixture
def quickstart_db_names(monkeypatch):
    seen = {}
    monkeypatch.setattr(quickstart, "_package_manager", lambda: "mamba")
    monkeypatch.setattr(quickstart, "_run_install_env", lambda *a, **k: 0)
    monkeypatch.setattr(
        quickstart,
        "_run_install_db",
        lambda names, directory, small, jobs, config: seen.__setitem__("db", list(names)) or 0,
    )
    monkeypatch.setattr(quickstart, "_run_doctor", lambda modules, config, databases: 0)
    monkeypatch.setattr("sys.stdin.isatty", lambda: False)
    return seen


@pytest.mark.parametrize("choice", ["small", "full"])
def test_quickstart_without_modules_installs_the_default_databases(quickstart_db_names, choice):
    assert quickstart.main(["--databases", choice]) == 0
    names = quickstart_db_names["db"]
    assert "--all" not in names
    for opt_in in ("gtdbtk", "eggnog", "dbcan"):
        assert opt_in not in names
    assert names == quickstart._databases_for(sorted(MODULE_ENVS))
    assert {"checkm2", "gunc", "host"} <= set(names)


# --- install-db completion markers ------------------------------------------------------------


def _kofam(target):
    os.makedirs(os.path.join(target, "profiles"))
    with open(os.path.join(target, "ko_list.gz"), "w") as fh:
        fh.write("x")
    with open(os.path.join(target, "profiles", "K00001.hmm"), "w") as fh:
        fh.write("x")


def test_an_interrupted_install_is_not_accepted(tmp_path):
    target = str(tmp_path / "KOFAM")
    _kofam(target)
    install_db._mark_started(target)
    assert not install_db._already_installed("kofam", target, False)
    entry = dbcheck.describe(target, "KOFAM_DB")
    assert entry["status"] == dbcheck.INCOMPLETE
    assert "install-db stopped" in entry["missing"][0]


def test_a_database_from_before_the_markers_is_accepted(tmp_path):
    target = str(tmp_path / "KOFAM")
    _kofam(target)
    assert install_db.install_state("kofam", target) == install_db.UNMARKED
    assert install_db._already_installed("kofam", target, False)
    assert dbcheck.describe(target, "KOFAM_DB")["status"] == dbcheck.OK


def test_an_unmarked_database_with_its_archive_left_is_unfinished(tmp_path):
    target = str(tmp_path / "KOFAM")
    _kofam(target)
    with open(os.path.join(target, "profiles.tar.gz"), "w") as fh:
        fh.write("x")
    assert not install_db._already_installed("kofam", target, False)
    entry = dbcheck.describe(target, "KOFAM_DB")
    assert entry["status"] == dbcheck.INCOMPLETE
    assert "profiles.tar.gz" in entry["missing"][0]


def test_the_marker_is_written_only_after_success(tmp_path, monkeypatch):
    target = str(tmp_path / "KOFAM")
    monkeypatch.setitem(install_db.INSTALLERS, "kofam", lambda t, small, jobs: False)
    ok, _ = install_db._install_capturing("kofam", target, False, 1)
    assert not ok
    assert os.path.isfile(os.path.join(target, install_db.INSTALL_STARTED))
    assert not os.path.isfile(os.path.join(target, install_db.INSTALL_COMPLETE))

    def succeed(t, small, jobs):
        _kofam(t)
        return True

    monkeypatch.setitem(install_db.INSTALLERS, "kofam", succeed)
    ok, _ = install_db._install_capturing("kofam", target, False, 1)
    assert ok
    assert os.path.isfile(os.path.join(target, install_db.INSTALL_COMPLETE))
    assert not os.path.isfile(os.path.join(target, install_db.INSTALL_STARTED))
    assert install_db._already_installed("kofam", target, False)


def test_a_failed_kofam_unpack_is_not_reported_as_installed(tmp_path, monkeypatch):
    target = str(tmp_path / "KOFAM")

    def fetch(url, dest, delays=None):
        with open(dest, "w") as fh:
            fh.write("x")
        return True

    def partial_extract(archive, into):
        os.makedirs(os.path.join(into, "profiles"), exist_ok=True)
        with open(os.path.join(into, "profiles", "K00001.hmm"), "w") as fh:
            fh.write("x")
        return False  # a full disk part way through

    monkeypatch.setattr(install_db, "_fetch", fetch)
    monkeypatch.setattr(install_db, "_extract", partial_extract)
    assert install_db._install_kofam(target, False) is False


# --- install-db enters envs the way the runner does -------------------------------------------


def test_install_db_selects_an_env_outside_the_active_root_by_prefix(monkeypatch):
    seen = {}
    prefix = "/elsewhere/envs/metawrap2-viruses"
    monkeypatch.setattr(config_mod, "env_prefix", lambda env: prefix)
    monkeypatch.setattr(config_mod, "active_conda_root", lambda: "/opt/conda")
    monkeypatch.setattr(config_mod, "prefix_in_active_root", lambda p: False)
    monkeypatch.setattr(command.shutil, "which", lambda name: "/usr/bin/" + name)
    monkeypatch.setattr(command.runner, "dry_run", False)
    monkeypatch.setattr(install_db, "_run", lambda cmd, **kw: seen.setdefault("cmd", cmd) and 0)
    install_db._mamba_run("metawrap2-viruses", ["genomad", "--version"])
    cmd = seen["cmd"]
    assert cmd[cmd.index("-p") + 1] == prefix
    assert "-n" not in cmd


# --- database paths ---------------------------------------------------------------------------


def test_relative_and_home_database_paths_are_made_absolute(tmp_path, monkeypatch):
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    conf_dir = tmp_path / "conf"
    conf_dir.mkdir()
    path = conf_dir / "config.toml"
    path.write_text(
        '[databases]\nKEGG_BRITE = "dbs/KEGG"\nKRAKEN2_DB = "~/k2"\nBLASTDB_NAME = "nt"\n'
    )
    monkeypatch.chdir(tmp_path)
    dbs = load_settings(str(path)).databases
    assert dbs["KEGG_BRITE"] == str(conf_dir / "dbs" / "KEGG")
    assert dbs["KRAKEN2_DB"] == str(home / "k2")
    assert dbs["BLASTDB_NAME"] == "nt"


def test_install_db_writes_an_absolute_dir(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(install_db, "dry_run", lambda: True)
    config = tmp_path / "c.toml"
    install_db.main(["--dir", "dbs", "--config", str(config), "kegg"])
    out = capsys.readouterr().out
    assert os.path.join(str(tmp_path), "dbs", "KEGG") in out
    assert "= dbs/KEGG" not in out


# --- [settings] booleans ----------------------------------------------------------------------


@pytest.mark.parametrize(
    "text, expected",
    [("false", False), ('"false"', False), ('"no"', False), ('"true"', True), ("true", True)],
)
def test_boolean_settings_read_true_and_false_words(tmp_path, text, expected):
    path = tmp_path / "c.toml"
    path.write_text("[settings]\nuse_conda_envs = %s\nskip_space_check = %s\n" % (text, text))
    settings = load_settings(str(path))
    assert settings.use_conda_envs is expected
    assert settings.skip_space_check is expected


def test_a_boolean_setting_that_is_not_true_or_false_is_a_problem():
    problems, _ = check_config({"settings": {"skip_space_check": "maybe"}})
    assert any("skip_space_check" in p and "true or false" in p for p in problems)


# --- [modules.<module>] tables are not a feature ----------------------------------------------


def test_a_modules_table_in_the_config_is_reported_as_ignored(tmp_path):
    problems, notes = check_config({"modules": {"binning": {"MIN_CONTIG_LEN": 2000}}})
    assert problems == []
    assert any("[modules.binning]" in n and "ignored" in n for n in notes)
    path = tmp_path / "c.toml"
    path.write_text("[modules.binning]\nMIN_CONTIG_LEN = 2000\n")
    settings = load_settings(str(path))
    assert not hasattr(settings, "overrides")


def test_the_starter_configs_no_longer_offer_module_overrides():
    with open(os.path.join(REPO, "docs", "metawrap2.toml.example")) as fh:
        example = fh.read()
    with open(config_cmd.__file__) as fh:
        template = fh.read()
    for text in (example, template):
        assert "[modules." not in text
        assert "surfaced module constant" not in text
