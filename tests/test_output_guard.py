"""A run or stage that exits 0 is recorded as successful only if its declared outputs are usable.

See metawrap2.outputs. A module body that returns normally reaches finish_run with no exception
unwinding; the declared result files are checked there, and a missing, empty or header-only one
turns the run into a failure that names the file. Stage markers are checked the same way.
"""

from __future__ import annotations

import argparse
import json
import os

import pytest

from metawrap2 import amr as _amr
from metawrap2 import checkm as _checkm
from metawrap2 import checkpoint as _checkpoint
from metawrap2 import cli as _cli
from metawrap2 import command as _cmd
from metawrap2 import diffabund as _diffabund
from metawrap2 import funcabund as _fa
from metawrap2 import grouping as _grouping
from metawrap2 import logging as _log
from metawrap2 import nonpareil as _nonpareil
from metawrap2 import outputs
from metawrap2 import pangenome as _pangenome
from metawrap2 import phylogeny as _phylogeny
from metawrap2 import strains as _strains
from metawrap2 import viruses as _viruses
from metawrap2.config import load_settings
from metawrap2.modules import _common
from metawrap2.modules import annotate as _annotate
from metawrap2.modules import catalogue as _catalogue
from metawrap2.modules import dereplicate as _dereplicate
from metawrap2.modules import viruses as _viruses_module


@pytest.fixture
def history(tmp_path, monkeypatch):
    path = tmp_path / "history.jsonl"
    monkeypatch.setenv("METAWRAP2_HISTORY", str(path))
    monkeypatch.delenv(_common.DRIVEN_BY_RUN_ENV, raising=False)
    return path


def _module_run(module, out, body, **params):
    """Run *body(out)* the way a module's main does: start_run, then finish_run in a finally."""
    args = argparse.Namespace(output=str(out), threads=1, config=None, **params)
    rec = _common.start_run(module, args, None, load_settings(None), inputs=[])
    try:
        body(str(out))
    finally:
        _common.finish_run(rec, args.output)
    return 0


def _last_status(history):
    with open(history) as fh:
        return [json.loads(line) for line in fh][-1]["status"]


# --- the failure shapes 2.1.11 fixed one module at a time ----------------------------------


def test_an_empty_bin_taxonomy_table_fails_classify_bins(tmp_path, history):
    """classify_bins wrote an empty bin_taxonomy.tsv and exited 0."""
    out = tmp_path / "out"

    def body(output):
        open(os.path.join(output, "bin_taxonomy.tsv"), "w").close()

    with pytest.raises(SystemExit) as exc:
        _module_run("classify_bins", out, body)
    assert exc.value.code != 0
    assert os.path.join(str(out), "bin_taxonomy.tsv") in _log.last_error
    assert "is empty" in _log.last_error
    marker = (out / _common.INCOMPLETE_MARKER).read_text()
    assert "bin_taxonomy.tsv" in marker
    assert _last_status(history) == "failed"


def test_a_filled_bin_taxonomy_table_completes(tmp_path, history):
    out = tmp_path / "out"

    def body(output):
        with open(os.path.join(output, "bin_taxonomy.tsv"), "w") as fh:
            fh.write("bin.1\tBacteria;Firmicutes\n")

    assert _module_run("classify_bins", out, body) == 0
    assert not (out / _common.INCOMPLETE_MARKER).exists()
    assert _last_status(history) == "completed"


def test_a_header_only_abundance_table_fails_quant_bins(tmp_path, history):
    """A table that requires rows fails on its header alone, naming the file."""
    out = tmp_path / "out"

    def body(output):
        with open(os.path.join(output, "bin_abundance_table.tsv"), "w") as fh:
            fh.write("Genomic bins\tsample_1\n")

    with pytest.raises(SystemExit):
        _module_run("quant_bins", out, body)
    assert "bin_abundance_table.tsv has a header and no rows" in _log.last_error


def test_a_table_under_the_wrong_header_fails(tmp_path, history):
    """The depth quantifier wrote genome length where abundance belonged; a shape check catches
    a table whose columns are not the ones declared."""
    out = tmp_path / "out"

    def body(output):
        with open(os.path.join(output, "bin_abundance_table.tsv"), "w") as fh:
            fh.write("bin\tlength_bp\nbin.1\t250000\n")

    with pytest.raises(SystemExit):
        _module_run("quant_bins", out, body)
    assert "expected header (Genomic bins)" in _log.last_error


def test_a_missing_result_fails(tmp_path, history):
    out = tmp_path / "out"
    with pytest.raises(SystemExit):
        _module_run("assembly", out, lambda output: None)
    assert "final_assembly.fasta was not written" in _log.last_error


def test_a_run_that_already_failed_keeps_its_own_error(tmp_path, history):
    """The check runs only for a run leaving as a success; it does not replace a real error."""
    out = tmp_path / "out"

    def body(output):
        _log.error("the tool crashed")

    with pytest.raises(SystemExit):
        _module_run("assembly", out, body)
    assert _log.last_error == "the tool crashed"


def test_a_dry_run_checks_nothing(tmp_path, history, monkeypatch):
    monkeypatch.setattr(_cmd.runner, "dry_run", True)
    assert _module_run("assembly", tmp_path / "out", lambda output: None) == 0


def test_a_flag_dependent_output_is_checked_only_when_the_flag_is_on(tmp_path, history):
    out = tmp_path / "out"

    def body(output):
        os.makedirs(os.path.join(output, "reassembled_bins"))
        with open(os.path.join(output, "reassembled_bins", "bin.1.fa"), "w") as fh:
            fh.write(">c\nACGT\n")

    # `--skip-checkm` sets run_checkm=False in both modules; there is no skip_checkm attribute.
    assert _module_run("reassemble_bins", out, body, run_checkm=False) == 0
    with pytest.raises(SystemExit):
        _module_run("reassemble_bins", tmp_path / "out2", body, run_checkm=True)
    assert "reassembled_bins.stats.tsv was not written" in _log.last_error


# --- viruses: the geNomad stage, and zero viruses as a valid result ------------------------


def _bins(tmp_path, names):
    folder = tmp_path / "bins"
    folder.mkdir()
    for name in names:
        (folder / (name + ".fa")).write_text(">%s_c1\n%s\n" % (name, "ACGT" * 800))
    return str(folder)


def _virus_summary(outdir, name, rows=()):
    folder = os.path.join(outdir, _viruses_module.GENOMAD_DIR, name, "%s_summary" % name)
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, "%s_virus_summary.tsv" % name), "w") as fh:
        fh.write("\t".join(_viruses.GENOMAD_VIRUS_COLUMNS) + "\n")
        fh.writelines(
            "\t".join(str(row.get(c, "")) for c in _viruses.GENOMAD_VIRUS_COLUMNS) + "\n"
            for row in rows
        )


def _viruses_main(tmp_path, out):
    return _viruses_module.main(
        [
            "-b",
            _bins(tmp_path, ["bin.1", "bin.2"]),
            "-o",
            str(out),
            "--genomad-db",
            str(tmp_path),
            "--skip-checkv",
        ]
    )


def test_genomad_exiting_0_with_no_summary_is_not_recorded_as_done(tmp_path, monkeypatch, history):
    """viruses marked its geNomad stage done when geNomad had written nothing for any input."""
    out = tmp_path / "out"
    monkeypatch.setattr(_viruses_module, "run", lambda *a, **k: 0)
    with pytest.raises(SystemExit):
        _viruses_main(tmp_path, out)
    assert "viruses stage 'genomad'" in _log.last_error
    assert "_virus_summary.tsv was not written" in _log.last_error
    assert not _checkpoint.Checkpoint(str(out), resume=True).finished("genomad")
    assert (out / _common.INCOMPLETE_MARKER).exists()


def test_zero_viruses_is_a_completed_run(tmp_path, monkeypatch, history):
    """geNomad finding nothing writes header-only summaries; the run completes with an empty
    viruses.fasta, which the declaration allows."""
    out = tmp_path / "out"

    def fake_run(*_a, **_k):
        for name in ("bin.1", "bin.2"):
            _virus_summary(str(out), name)
        return 0

    monkeypatch.setattr(_viruses_module, "run", fake_run)
    assert _viruses_main(tmp_path, out) == 0
    assert (out / _viruses_module.VIRAL_FASTA).stat().st_size == 0
    assert not (out / _common.INCOMPLETE_MARKER).exists()
    assert _checkpoint.Checkpoint(str(out), resume=True).finished("genomad")
    assert _last_status(history) == "completed"


def test_viral_sequences_without_their_table_fail(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    (out / "viruses.fasta").write_text(">v1\nACGT\n")
    problems = outputs.module_problems("viruses", str(out))
    assert problems == ["%s was not written" % os.path.join(str(out), "viral_contigs.tsv")]


def test_a_stage_with_no_declared_outputs_is_marked_as_before(tmp_path):
    _checkpoint.begin_run("viruses", {})
    try:
        ckpt = _checkpoint.Checkpoint(str(tmp_path), resume=False)
        ckpt.done("checkv")
        assert ckpt.finished("checkv")
    finally:
        _checkpoint.begin_run(None)


# --- the checker itself --------------------------------------------------------------------


def _write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)


def test_allow_empty_accepts_a_header_only_table_but_not_a_zero_byte_one(tmp_path):
    spec = outputs.Output("t.tsv", outputs.TABLE, header=("a",), allow_empty="reason")
    _write(str(tmp_path / "t.tsv"), "a\tb\n")
    assert outputs.check([spec], str(tmp_path)) == []
    _write(str(tmp_path / "t.tsv"), "")
    assert outputs.check([spec], str(tmp_path)) == ["%s is empty" % (tmp_path / "t.tsv")]


def test_a_headerless_table_needs_one_line(tmp_path):
    spec = outputs.Output("t.tsv", outputs.TABLE, has_header=False)
    _write(str(tmp_path / "t.tsv"), "\n\n")
    assert "only blank lines" in outputs.check([spec], str(tmp_path))[0]
    _write(str(tmp_path / "t.tsv"), "bin.1\tBacteria\n")
    assert outputs.check([spec], str(tmp_path)) == []


def test_a_pattern_must_match_and_every_match_is_checked(tmp_path):
    spec = outputs.Output("depth/*.txt", outputs.TABLE, header=("contigName",))
    assert "was not written" in outputs.check([spec], str(tmp_path))[0]
    _write(str(tmp_path / "depth" / "a.txt"), "contigName\tx\nc1\t1\n")
    _write(str(tmp_path / "depth" / "b.txt"), "contigName\tx\n")
    assert outputs.check([spec], str(tmp_path)) == [
        "%s has a header and no rows" % (tmp_path / "depth" / "b.txt")
    ]


def test_allow_absent_and_empty_directories(tmp_path):
    absent = outputs.Output("p.tsv", outputs.TABLE, allow_absent="reason")
    assert outputs.check([absent], str(tmp_path)) == []
    (tmp_path / "bins").mkdir()
    assert outputs.check([outputs.Output("bins", outputs.DIR)], str(tmp_path)) == [
        "%s is empty" % (tmp_path / "bins")
    ]
    allowed = outputs.Output("bins", outputs.DIR, allow_empty="reason")
    assert outputs.check([allowed], str(tmp_path)) == []


def test_a_gzipped_table_is_read_as_text(tmp_path):
    import gzip

    with gzip.open(str(tmp_path / "t.tsv.gz"), "wt") as fh:
        fh.write("a\tb\n1\t2\n")
    spec = outputs.Output("t.tsv.gz", outputs.TABLE, header=("a", "b"))
    assert outputs.check([spec], str(tmp_path)) == []


# --- the declarations ------------------------------------------------------------------------


def test_every_module_declares_its_outputs():
    assert set(outputs.MODULE_OUTPUTS) == set(_cli.MODULES)
    for module, specs in outputs.MODULE_OUTPUTS.items():
        assert specs, module
        assert any(not s.allow_absent for s in specs) or module == "pangenome", module


def test_every_declared_stage_exists_in_its_module():
    for module, step in outputs.STEP_OUTPUTS:
        path = os.path.join(os.path.dirname(_common.__file__), module + ".py")
        with open(path) as fh:
            assert 'ckpt.done("%s")' % step in fh.read(), (module, step)


@pytest.mark.parametrize(
    "module,path,columns",
    [
        ("viruses", "viral_contigs.tsv", _viruses.VIRAL_COLUMNS),
        ("amr", "amr.tsv", _amr.ARG_COLUMNS),
        ("amr", "virulence.tsv", _amr.ARG_COLUMNS),
        ("bin_refinement", "metawrap_*_bins.stats.tsv", _checkm.STATS_HEADER),
        ("reassemble_bins", "reassembled_bins.stats.tsv", _checkm.STATS_HEADER),
        ("annotate", "genome_summary.tsv", _annotate.SUMMARY_COLUMNS),
        ("dereplicate", "clusters.tsv", _dereplicate.CLUSTER_COLUMNS),
        ("catalogue", "members.tsv", _catalogue.MEMBERS_COLUMNS),
        ("quantify_function", "assignable_fraction.tsv", _fa.ASSIGNABLE_COLUMNS),
        ("diff_abundance", "differential_abundance.tsv", _diffabund.RESULT_COLUMNS),
        ("strains", "populations.tsv", _strains.PROFILE_TABLE_COLUMNS),
        ("nonpareil", "diversity_coverage.tsv", _nonpareil.SUMMARY_COLUMNS),
        ("phylogeny", "trees.tsv", _phylogeny.SUMMARY_COLUMNS),
        ("pangenome", "pangenomes.tsv", _pangenome.SUMMARY_COLUMNS),
    ],
)
def test_declared_headers_match_the_writers(module, path, columns):
    """A declared header is a prefix of the columns the module writes, so the two cannot drift."""
    spec = next(s for s in outputs.MODULE_OUTPUTS[module] if s.path == path)
    assert spec.header, (module, path)
    assert tuple(columns[: len(spec.header)]) == spec.header


def test_the_grouping_tables_match_their_writer():
    spec = next(s for s in outputs.MODULE_OUTPUTS["group_samples"] if s.path == "groups.tsv")
    assert spec.header == ("sample", "group")
    assert _grouping.STATS_COLUMNS[:2] == ("group", "samples")
