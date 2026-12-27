"""Tests that the three registries that each know about a database agree with each other.

`install_db.DATABASES`/`PRESENT_WHEN` decide what is installed and where, `dbcheck.DB_CONTENTS`
decides what counts as usable, and `config.check_databases` decides what counts as present. They
had drifted apart, and nothing compared them: `install-db pfam` wrote a path that `dbcheck`
called "not a directory", so `run`'s preflight aborted a study over a database that had just
installed cleanly, while `quickstart` reported the same database as ok.

Also covers what the disk pre-check has to know (an archive held alongside its unpacked data),
and the separation between a `--small` install and the full one.

Nothing here touches the network.
"""

from __future__ import annotations

import fnmatch
import inspect
import os

import pytest

from metawrap2 import dbcheck
from metawrap2.commands import install_db
from metawrap2.config import FILE_DB_KEYS, Settings, check_databases

#: Databases a test can populate from the marker files the registry names. The rest are installed
#: by their own tool and the names inside them are only known after a download.
POPULATABLE = sorted(
    name
    for name, db in install_db.DATABASES.items()
    if db.key and not db.key_glob and name != "blast"
)


def _marker_patterns(name: str, small: bool) -> tuple:
    """The names `install_db._already_installed` looks for inside the install directory."""
    db = install_db.DATABASES[name]
    if name == "blast":
        # BLAST's files are named after the configurable BLASTDB_NAME; the default is nt.
        return ("nt.nin", "nt.nsq")
    if name == "kegg":
        from metawrap2.hierarchy import HIERARCHY_FILE

        return (HIERARCHY_FILE,)
    if name in install_db.PRESENT_WHEN:
        return install_db.PRESENT_WHEN[name]
    key_file = db.small_key_file if (small and db.small_key_file) else db.key_file
    return (key_file,) if key_file else ()


def _write(path: str, is_file: bool = False) -> None:
    """Create *path* as a file, or as a non-empty directory when it has no extension.

    `install-db` configures a file for some databases (GUNC's .dmnd, card.json) and a directory
    for others (geNomad's genomad_db/, Bakta's db/), and the two have to be told apart here for
    the same reason `dbcheck` has to tell them apart. *is_file* is for a file named without an
    extension (an MMseqs2 database's main file, METAEUK_DB).
    """
    if not is_file and (path.endswith("/") or not os.path.splitext(os.path.basename(path))[1]):
        os.makedirs(path.rstrip("/"), exist_ok=True)
        open(os.path.join(path.rstrip("/"), "contents"), "w").close()
        return
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write("x")


def _install_markers(name: str, target: str, small: bool = False) -> None:
    """Make *name* look installed in *target*, to both install-db and dbcheck.

    Both registries' names are written, because the point of the tests below is whether the two
    look at the same *path*, not whether their file lists are identical (which the registry
    comparison further down checks on its own).
    """
    os.makedirs(target, exist_ok=True)
    db = install_db.DATABASES[name]
    for pattern in _marker_patterns(name, small):
        is_file = db.key in FILE_DB_KEYS and pattern == db.key_file
        _write(os.path.join(target, pattern), is_file=is_file)

    spec = dbcheck.DB_CONTENTS.get(db.key or "")
    if not spec:
        return
    value = install_db._planned_value(db, target, small)
    directory = value if os.path.isdir(value) else os.path.dirname(value)
    for pattern in tuple(spec["required"]) + tuple(spec["any_of"])[:1]:
        _write(os.path.join(directory, pattern.replace("*.", "any.")))


# --- the path install-db writes is the path the checks accept -----------------------------


@pytest.mark.parametrize("name", POPULATABLE)
def test_the_path_install_db_records_is_accepted_by_dbcheck(name, tmp_path):
    """Every database install-db configures is then reported OK, not MISSING or INCOMPLETE.

    pfam and card record the key file rather than its directory, and `dbcheck.describe` insisted
    on a directory. `run`'s preflight is a hard gate, so the study stopped with
    "PFAM_DB at .../Pfam-A.hmm is missing" for a correctly installed Pfam.
    """
    target = str(tmp_path / name.upper())
    _install_markers(name, target)
    db = install_db.DATABASES[name]
    assert db.key is not None
    value = install_db._planned_value(db, target, small=False)

    entry = dbcheck.describe(value, db.key)

    assert entry["status"] == dbcheck.OK, "%s -> %s: %s" % (name, value, entry)


@pytest.mark.parametrize("name", POPULATABLE)
def test_the_path_install_db_records_is_accepted_by_the_config_check(name, tmp_path):
    """`config.check_databases` and `dbcheck` reach the same verdict for the same install.

    `quickstart` reports through the first and `doctor` through the second, so a disagreement
    showed the user one verdict per command for one database.
    """
    target = str(tmp_path / name.upper())
    _install_markers(name, target)
    db = install_db.DATABASES[name]
    assert db.key is not None
    value = install_db._planned_value(db, target, small=False)

    found = {
        key: present
        for key, _value, present, _used in check_databases(Settings(databases={db.key: value}))
    }

    assert found[db.key] is True


def test_an_empty_database_directory_is_not_reported_ok():
    """A key with no content spec is INCOMPLETE when its directory is empty, not OK.

    `missing_files` has nothing to report for a key with no spec, so a KOFAM_DB or EGGNOG_DB left
    empty by an interrupted install passed `doctor` and `run`'s preflight and the module then
    failed mid-run with no profiles.
    """
    import tempfile

    empty = tempfile.mkdtemp()
    entry = dbcheck.describe(empty, "SINGLEM_METAPACKAGE")
    assert entry["status"] == dbcheck.INCOMPLETE
    assert "the directory is empty" in " ".join(entry["missing"])


def test_a_path_that_is_neither_a_directory_nor_a_key_file_is_still_missing(tmp_path):
    """Accepting a key file must not accept any file at all."""
    stray = tmp_path / "notes.txt"
    stray.write_text("x")
    entry = dbcheck.describe(str(stray), "PFAM_DB")
    assert entry["status"] == dbcheck.MISSING
    assert entry["problem"] == "not a directory"


@pytest.mark.parametrize("name", sorted(install_db.DATABASES))
def test_install_db_requires_everything_dbcheck_requires(name):
    """install-db does not call a database complete that `dbcheck` would call INCOMPLETE.

    The two lists had drifted: `PRESENT_WHEN["kraken2"]` was hash.k2d alone while
    DB_CONTENTS also requires opts.k2d and taxo.k2d, so an interrupted 90 GB unpack was skipped
    as "already present" and then reported incomplete by `doctor`.
    """
    db = install_db.DATABASES[name]
    spec = dbcheck.DB_CONTENTS.get(db.key or "")
    if not spec or not spec["required"]:
        return
    markers = set(_marker_patterns(name, small=False))
    if db.key_file:
        markers.add(db.key_file)
    missed = [
        required
        for required in spec["required"]
        if required not in markers
        and not any(required in marker or fnmatch.fnmatch(marker, required) for marker in markers)
    ]
    assert not missed, (
        "dbcheck requires %s for %s, and install-db does not check for it, so an incomplete "
        "install is skipped as present" % (missed, db.key)
    )


# --- the disk pre-check knows which archives are held -------------------------------------


#: Calls that delete a local archive after unpacking it, so the download and the unpacked data
#: are on disk together.
_DELETES_ITS_ARCHIVE = ("_untar(", "_gunzip(", "os.remove(", 'gunzip", "-f"')


@pytest.mark.parametrize("name", sorted(install_db.INSTALLERS))
def test_every_installer_that_holds_its_archive_says_so_in_the_registry(name):
    """`archive_removed` is set for every installer that unpacks and then deletes a download.

    `_space_needed` only doubles the figure for databases that set it, so the pre-check asked for
    90 GB for Kraken2 when the install needs 180 GB, printed no warning, and extraction then
    failed part-way with ENOSPC. The flag was set for the four databases that had a unit test and
    for none of the others, although `_untar` deletes the archive for all of them.

    Checked one way round only: a database whose own downloader unpacks and deletes the tarball
    (GTDB-Tk's download-db.sh, SingleM's `singlem data`) sets the flag with no such call here.
    """
    body = inspect.getsource(install_db.INSTALLERS[name])
    if not any(call in body for call in _DELETES_ITS_ARCHIVE):
        return
    assert install_db.DATABASES[name].archive_removed, (
        "%s deletes its archive after unpacking, so the install needs the download and the "
        "unpacked data on disk at once; set archive_removed=True" % name
    )


def test_kraken2_asks_for_its_download_and_its_unpacked_size():
    """The 90 GB tarball and the 90 GB it unpacks to are on disk at the same time."""
    need, note = install_db._space_needed(["kraken2"], small=False)
    assert need == pytest.approx(180.0)
    assert note == "90 GB download + 90 GB unpacked before the archive is removed"


def test_a_capped_install_also_counts_the_archive_it_holds():
    """The 8 GB Kraken2 build is an 8 GB tarball that unpacks to 8 GB."""
    need, _note = install_db._space_needed(["kraken2"], small=True)
    assert need == pytest.approx(16.0)


# --- the host index: what is downloaded is not what is written ----------------------------


def test_the_host_download_is_the_fasta_and_not_the_index():
    """`--list` and the dry run report the fetched FASTA, not the index built from it.

    The entry stated ~20 GB for both columns, so `install-db --for read_qc --dry-run` told the
    user to expect a 20 GB download for a file under 1 GB.
    """
    host = install_db.DATABASES["host"]
    assert install_db._gigabytes(install_db._planned_text(host, False, on_disk=False)) < 2
    assert install_db._gigabytes(install_db._planned_text(host, False, on_disk=True)) > 10


def test_a_capped_host_install_reports_the_megabytes_it_downloads():
    """`--small` fetches one chromosome and then spends an hour building a 9 GB index."""
    host = install_db.DATABASES["host"]
    download = install_db._planned_text(host, small=True, on_disk=False)
    on_disk = install_db._planned_text(host, small=True, on_disk=True)
    assert install_db._gigabytes(download) < 1
    assert install_db._gigabytes(on_disk) > 1


# --- a --small install does not pass for the full one -------------------------------------


#: Databases whose capped build is named exactly like the full one, so only a marker tells them
#: apart.
_CAPPED = ("kraken2", "host", "blast")


@pytest.mark.parametrize("name", _CAPPED)
def test_a_capped_install_does_not_let_the_full_install_be_skipped(name, tmp_path):
    """install-db refuses rather than reporting the capped data as the full database.

    `install-db --all --small` then `install-db kraken2 blast host` printed "already present" and
    exited 0, leaving the config pointing at an 8 GB Kraken2 build, a chr21-only host index and a
    2 GB stand-in for nt, with nothing recording that.
    """
    target = str(tmp_path / name.upper())
    _install_markers(name, target, small=True)
    install_db._mark_small(target)

    assert install_db._capped_build_in_the_way(name, target, small=False)
    ok, output = install_db._install_capturing(name, target, small=False, jobs=1)
    assert not ok
    assert "--small" in " ".join(output)
    assert "rm -rf" in " ".join(output), "the message has to say how to get out of it"


@pytest.mark.parametrize("name", _CAPPED)
def test_a_capped_install_is_still_skipped_by_another_capped_install(name, tmp_path):
    """`--small` twice does not re-download; only the full install is refused."""
    target = str(tmp_path / name.upper())
    _install_markers(name, target, small=True)
    install_db._mark_small(target)
    assert install_db._capped_build_in_the_way(name, target, small=True) == ""


def test_a_full_install_is_not_blocked_when_no_capped_build_was_made(tmp_path):
    """The marker is the only thing that blocks; a plain install directory is untouched."""
    target = str(tmp_path / "KRAKEN2")
    _install_markers("kraken2", target)
    assert install_db._capped_build_in_the_way("kraken2", target, small=False) == ""


def test_a_capped_install_records_that_it_was_capped(tmp_path, monkeypatch):
    """The marker is written by the install path, not only by the test above."""
    target = str(tmp_path / "KRAKEN2")
    monkeypatch.setitem(install_db.INSTALLERS, "kraken2", lambda *a, **kw: True)
    os.makedirs(target)

    ok, _output = install_db._install_capturing("kraken2", target, small=True, jobs=1)

    assert ok
    assert install_db._small_build_present(target)


# --- integrity of what is fetched ---------------------------------------------------------


def test_every_database_url_is_fetched_over_tls():
    """No plaintext HTTP. eggNOG's 12 GB was the one exception and it publishes no checksums,
    so the transport was the only integrity check there was."""
    source = inspect.getsource(install_db)
    assert "http://" not in source, "a database URL is still plaintext HTTP"
    assert install_db.EGGNOG_BASE_URL.startswith("https://")


# --- the config this command writes can be read back --------------------------------------


def test_a_database_path_with_a_quote_in_it_is_written_as_valid_toml(tmp_path):
    """`install-db --dir` accepts any path, and the config it writes has to parse afterwards."""
    try:
        import tomllib as toml
    except ModuleNotFoundError:  # pragma: no cover
        import tomli as toml  # type: ignore[no-redef]

    config = tmp_path / "metawrap2.toml"
    awkward = str(tmp_path / 'a "quoted" dir' / "back\\slash")
    install_db._set_config_keys(str(config), {"KRAKEN2_DB": awkward})

    with open(config, "rb") as fh:
        loaded = toml.load(fh)
    assert loaded["databases"]["KRAKEN2_DB"] == awkward


@pytest.mark.parametrize("header", ["[databases]  # my paths", "[ databases ]", "  [databases]"])
def test_a_databases_header_with_a_comment_or_spaces_is_found(tmp_path, header):
    """An exact-string match appended a second [databases] table, which TOML refuses."""
    try:
        import tomllib as toml
    except ModuleNotFoundError:  # pragma: no cover
        import tomli as toml  # type: ignore[no-redef]

    config = tmp_path / "metawrap2.toml"
    config.write_text('%s\nCHECKM_DB = "/db/checkm"\n\n[settings]\nthreads = 4\n' % header)
    install_db._set_config_keys(str(config), {"KRAKEN2_DB": "/db/k2", "CHECKM_DB": "/db/c2"})

    with open(config, "rb") as fh:
        loaded = toml.load(fh)
    assert loaded["databases"] == {"KRAKEN2_DB": "/db/k2", "CHECKM_DB": "/db/c2"}
    assert loaded["settings"] == {"threads": 4}


def test_a_config_that_is_not_valid_toml_is_a_config_error(tmp_path):
    from metawrap2.config import ConfigError, load_settings

    config = tmp_path / "metawrap2.toml"
    config.write_text("[databases]\nA = 1\n[databases]\nB = 2\n")
    with pytest.raises(ConfigError, match="not valid TOML"):
        load_settings(str(config))


def test_a_bmtagger_index_needs_its_srprism_index_as_well_as_its_bitmask(tmp_path):
    """`srprism mkindex` is the slow step and runs last; a bitmask alone is an unfinished build."""
    (tmp_path / "hg38.bitmask").write_bytes(b"\0")
    assert dbcheck.describe(str(tmp_path), "BMTAGGER_DB")["status"] == dbcheck.INCOMPLETE
    (tmp_path / "hg38.srprism.idx").write_bytes(b"\0")
    assert dbcheck.describe(str(tmp_path), "BMTAGGER_DB")["status"] == dbcheck.OK
