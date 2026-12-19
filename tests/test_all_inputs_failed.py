"""A tool that failed on every input fails its step, even where an empty result is allowed.

The output guard (metawrap2.outputs) checks the files a step leaves. It cannot tell a header-only
``amr.tsv`` written because AMRFinderPlus failed on every genome from one written because no
genome carries a resistance gene. Modules therefore count their per-input failures and call
:func:`metawrap2.outputs.require_some_succeeded`.

Also here: the environment selection that every helper entering a conda env shares
(``CommandRunner.env_selector``), for envs made with ``--prefix`` outside the active root.
"""

from __future__ import annotations

import json
import os
import subprocess

import pytest

from metawrap2 import checkpoint as _checkpoint
from metawrap2 import command as _cmd
from metawrap2 import depth as _depth
from metawrap2 import genecall as _genecall
from metawrap2 import logging as _log
from metawrap2 import outputs
from metawrap2 import provenance as _provenance
from metawrap2 import viruses as _viruses
from metawrap2.config import load_settings
from metawrap2.modules import _common
from metawrap2.modules import amr as _amr_module
from metawrap2.modules import pathways as _pathways
from metawrap2.modules import strains as _strains_module
from metawrap2.modules import viruses as _viruses_module


@pytest.fixture
def history(tmp_path, monkeypatch):
    path = tmp_path / "history.jsonl"
    monkeypatch.setenv("METAWRAP2_HISTORY", str(path))
    monkeypatch.delenv(_common.DRIVEN_BY_RUN_ENV, raising=False)
    return path


@pytest.fixture
def warnings(monkeypatch):
    seen = []
    real = _log.warning

    def capture(message):
        seen.append(message)
        real(message)

    monkeypatch.setattr(_log, "warning", capture)
    return seen


def _bins(tmp_path, names):
    folder = tmp_path / "bins"
    folder.mkdir()
    for name in names:
        (folder / (name + ".fa")).write_text(">%s_c1\n%s\n" % (name, "ACGT" * 800))
    return str(folder)


def _tool(kwargs):
    return kwargs.get("tool", "")


# --- the helper ------------------------------------------------------------------------------


def test_every_input_failing_stops_the_step():
    with pytest.raises(SystemExit):
        outputs.require_some_succeeded("AMRFinderPlus", 2, ["bin.1", "bin.2"], unit="genome")
    assert "AMRFinderPlus failed on all 2 genomes" in _log.last_error
    assert "--resume runs it again" in _log.last_error


def test_a_single_attempt_failing_says_so_and_carries_the_cause():
    with pytest.raises(SystemExit):
        outputs.require_some_succeeded("CheckV", 1, ["viruses.fasta"], cause="Check the db.")
    assert _log.last_error.startswith("CheckV failed, so there is no result")
    assert _log.last_error.endswith("Check the db.")


def test_some_inputs_failing_is_a_warning_naming_them(warnings):
    outputs.require_some_succeeded("RGI", 3, ["bin.2"], unit="genome")
    assert warnings == ["RGI failed on 1 of 3 genomes (bin.2); the output has no results for it."]


def test_nothing_failed_or_nothing_attempted_is_silent(warnings):
    outputs.require_some_succeeded("RGI", 3, [])
    outputs.require_some_succeeded("RGI", 0, [])
    assert warnings == []


# --- F3: amr ---------------------------------------------------------------------------------


def _amr_main(tmp_path, out, *extra):
    db = tmp_path / "amrdb"
    db.mkdir(exist_ok=True)
    return _amr_module.main(
        ["-b", os.path.join(str(tmp_path), "bins"), "-o", str(out), "--db", str(db)]
        + ["--skip-hamronize"]
        + list(extra)
    )


def test_amrfinder_failing_on_every_genome_fails_the_run(tmp_path, monkeypatch, history):
    """amr wrote header-only tables, announced success and marked the stage done."""
    _bins(tmp_path, ["bin.1", "bin.2"])
    out = tmp_path / "out"
    # A report from an earlier run, which must not count as this run's result.
    reports = out / _amr_module.REPORTS_DIR
    reports.mkdir(parents=True)
    (reports / "bin.1.tsv").write_text("Contig id\tStart\n")
    monkeypatch.setattr(_amr_module, "run", lambda *a, **k: 1)
    with pytest.raises(SystemExit):
        _amr_main(tmp_path, out)
    assert "AMRFinderPlus failed on all 2 genomes" in _log.last_error
    assert not (reports / "bin.1.tsv").exists()
    assert not _checkpoint.Checkpoint(str(out), resume=True).finished("amrfinder")
    assert (out / _common.INCOMPLETE_MARKER).exists()
    assert not (out / _amr_module.AMR_TABLE).exists()


def test_amrfinder_failing_on_some_genomes_completes_and_names_them(
    tmp_path, monkeypatch, history, warnings
):
    _bins(tmp_path, ["bin.1", "bin.2"])
    out = tmp_path / "out"

    def fake_run(cmd, **_kw):
        if "bin.2" in cmd:
            return 1
        report = cmd.split("-o ")[1].split()[0].strip("'")
        with open(report, "w") as fh:
            fh.write("Contig id\tStart\tStop\n")
        return 0

    monkeypatch.setattr(_amr_module, "run", fake_run)
    monkeypatch.setattr(_amr_module._amr, "parse_amrfinder", lambda *a, **k: [])
    assert _amr_main(tmp_path, out) == 0
    assert any("AMRFinderPlus failed on 1 of 2 genomes (bin.2)" in w for w in warnings)
    assert _checkpoint.Checkpoint(str(out), resume=True).finished("amrfinder")


def _card(tmp_path):
    card = tmp_path / "card"
    card.mkdir()
    (card / "card.json").write_text(json.dumps({"_version": "4.0.0"}))
    return str(card)


@pytest.mark.parametrize("failing", ["rgi load", "rgi main"])
def test_rgi_as_the_only_backend_failing_everywhere_fails_the_run(
    tmp_path, monkeypatch, history, failing
):
    _bins(tmp_path, ["bin.1", "bin.2"])
    out = tmp_path / "out"
    monkeypatch.setattr(_amr_module, "run", lambda *a, **k: 1 if _tool(k) == failing else 0)
    with pytest.raises(SystemExit):
        _amr_main(tmp_path, out, "--skip-amrfinder", "--rgi", "--card-db", _card(tmp_path))
    assert "RGI" in _log.last_error and "rgi" in _log.last_error.lower()
    assert (out / _common.INCOMPLETE_MARKER).exists()


# --- F9: viruses -----------------------------------------------------------------------------


def _genomad_output(out, name):
    folder = os.path.join(out, _viruses_module.GENOMAD_DIR, name, "%s_summary" % name)
    os.makedirs(folder, exist_ok=True)
    row = {"seq_name": name + "_c1", "length": "3200", "virus_score": "0.9"}
    with open(os.path.join(folder, "%s_virus_summary.tsv" % name), "w") as fh:
        fh.write("\t".join(_viruses.GENOMAD_VIRUS_COLUMNS) + "\n")
        fh.write("\t".join(row.get(c, "") for c in _viruses.GENOMAD_VIRUS_COLUMNS) + "\n")
    with open(os.path.join(folder, "%s_virus.fna" % name), "w") as fh:
        fh.write(">%s_c1\n%s\n" % (name, "ACGT" * 800))


def test_checkv_failing_fails_the_run_and_ignores_an_old_summary(tmp_path, monkeypatch, history):
    """CheckV failing was checkpointed as done, and a quality_summary.tsv from an earlier run was
    merged into the new calls."""
    bins = _bins(tmp_path, ["bin.1"])
    out = tmp_path / "out"
    stale = out / _viruses_module.CHECKV_DIR / "quality_summary.tsv"
    stale.parent.mkdir(parents=True)
    stale.write_text("contig_id\tcheckv_quality\nbin.1_c1\tHigh-quality\n")

    def fake_run(*_a, **kw):
        if _tool(kw) == "genomad":
            _genomad_output(str(out), "bin.1")
            return 0
        return 1  # checkv

    monkeypatch.setattr(_viruses_module, "run", fake_run)
    with pytest.raises(SystemExit):
        _viruses_module.main(
            ["-b", bins, "-o", str(out), "--genomad-db", str(tmp_path), "--checkv-db"]
            + [str(tmp_path), "--skip-votus"]
        )
    assert _log.last_error.startswith("CheckV failed")
    assert "--skip-checkv" in _log.last_error
    assert not stale.exists()
    ckpt = _checkpoint.Checkpoint(str(out), resume=True)
    assert ckpt.finished("genomad") and not ckpt.finished("checkv")
    assert (out / _common.INCOMPLETE_MARKER).exists()


# --- F5: strains --backend tracs -------------------------------------------------------------


def _reads(tmp_path, sample):
    path = tmp_path / ("%s.fq" % sample)
    path.write_text("@r\nACGT\n+\nIIII\n")
    return "%s=%s" % (sample, path)


def test_tracs_alone_failing_fails_the_run(tmp_path, monkeypatch, history):
    bins = _bins(tmp_path, ["bin.1"])
    out = tmp_path / "out"
    monkeypatch.setattr(_strains_module, "run", lambda *a, **k: 1)
    with pytest.raises(SystemExit):
        _strains_module.main(
            ["-b", bins, "-o", str(out), "--backend", "tracs", "--reads"]
            + [_reads(tmp_path, "A"), _reads(tmp_path, "B")]
        )
    assert _log.last_error.startswith("TRACS failed")
    assert (out / _common.INCOMPLETE_MARKER).exists()


def test_tracs_failing_beside_instrain_does_not_stop_the_run(tmp_path, monkeypatch):
    """With --backend both, inStrain's result stands; only the TRACS-only run has nothing."""
    monkeypatch.setattr(_strains_module, "run", lambda *a, **k: 1)
    monkeypatch.setattr(_strains_module, "list_bins", lambda folder: ["bin.1.fa"])
    args = _strains_module._parse_args(["-b", str(tmp_path), "-o", str(tmp_path / "o")])
    args.threads = 1
    os.makedirs(args.output)
    assert _strains_module._run_tracs(args, load_settings(None), [], str(tmp_path)) is None


@pytest.mark.parametrize("backend", ["tracs", "both"])
def test_bam_input_is_refused_for_tracs(tmp_path, backend):
    """TRACS was handed the BAM paths as its read files and failed on every sample."""
    bins = _bins(tmp_path, ["bin.1"])
    bam = tmp_path / "A.bam"
    bam.write_bytes(b"BAM")
    with pytest.raises(SystemExit):
        _strains_module.main(
            ["-b", bins, "-o", str(tmp_path / "out"), "--backend", backend, "--bam"]
            + ["A=%s" % bam, "B=%s" % bam]
        )
    assert "cannot take --bam" in _log.last_error


# --- E4: catalogue -> annotate -a catalogue.ffn -> pathways -G -------------------------------


def test_annotating_a_catalogue_gene_adds_a_suffix(tmp_path):
    """The evidence behind the mapping: genes called on catalogue gene X are named X_1, X_2."""
    gene = "ATGAAAGCA" + "GCTGAAGCTCGTAAAGCT" * 40 + "TAA"
    fasta = tmp_path / "catalogue.ffn"
    fasta.write_text(">s1~k141_5_3\n%s\n" % gene)
    called = _genecall.call_genome(str(fasta), name="catalogue", meta=True)
    assert called.genes and all(g.gene_id.startswith("s1~k141_5_3_") for g in called.genes)


def test_recalled_gene_ids_map_back_to_the_catalogue_gene():
    kos = {"s1~k141_5_3_1": ["K00001"], "s1~k141_5_3_2": ["K00002"], "s2~k141_9_1": ["K00003"]}
    features = {"s1~k141_5_3", "s2~k141_9_1"}
    mapped, recalled = _pathways._to_catalogue_ids(kos, features)
    # An id that is a feature as written is kept; it is not shortened to `s2~k141_9`.
    assert mapped == {"s1~k141_5_3": ["K00001", "K00002"], "s2~k141_9_1": ["K00003"]}
    assert recalled == 2


def _pathways_inputs(tmp_path, gene_ids):
    kos = tmp_path / "kos.tsv"
    kos.write_text(
        "genome\tgene_id\tko\tevidence\n"
        + "".join("catalogue\t%s\tK00001\tcurated\n" % gene for gene in gene_ids)
    )
    abundance = tmp_path / "gene_abundance.tsv"
    abundance.write_text(
        "sample\tfeature\tvalue\tunit\n" "S1\ts1~k141_5_3\t4.0\ttpm\n" "S2\ts1~k141_5_3\t2.0\ttpm\n"
    )
    brite = tmp_path / "ko_hierarchy.tsv"
    brite.write_text(
        "ko\tlevel_a\tlevel_a_id\tlevel_b\tpathway\tgene_symbol\tgene_name\n"
        "K00001\tMetabolism\t09100\tCarbohydrate metabolism\tGlycolysis\tadh\talcohol dh\n"
    )
    return [
        "-k",
        str(kos),
        "-G",
        str(abundance),
        "--brite-db",
        str(brite),
        "--skip-krona",
        "-o",
        str(tmp_path / "out"),
    ]


def test_the_documented_catalogue_chain_produces_the_gene_profile(tmp_path, history):
    assert _pathways.main(_pathways_inputs(tmp_path, ["s1~k141_5_3_1"])) == 0
    table = tmp_path / "out" / _pathways.HIERARCHY_DIR / _pathways.GENE_SAMPLE_HIERARCHY
    assert table.is_file()
    assert "S1" in table.read_text() and "S2" in table.read_text()


def test_no_sample_matching_the_ko_table_fails_the_run(tmp_path, history):
    with pytest.raises(SystemExit):
        _pathways.main(_pathways_inputs(tmp_path, ["bin.1~k141_77_1"]))
    assert "failed on all 2 samples" in _log.last_error
    assert (tmp_path / "out" / _common.INCOMPLETE_MARKER).exists()


# --- G4: every helper that enters an env selects it as the runner does ----------------------

FOREIGN = "/data/envs/metawrap2-bins"


@pytest.fixture
def foreign_env(monkeypatch):
    """`metawrap2-bins` made with --prefix outside the active conda root."""
    monkeypatch.setattr("metawrap2.config.env_prefix", lambda env: FOREIGN)
    monkeypatch.setattr("metawrap2.config.active_conda_root", lambda: "/opt/conda")
    monkeypatch.setattr("metawrap2.config.prefix_in_active_root", lambda p: False)
    monkeypatch.setattr(_cmd.shutil, "which", lambda name: "/usr/bin/" + name)
    _cmd._TOOL_PATH_CACHE.clear()
    yield
    _cmd._TOOL_PATH_CACHE.clear()


@pytest.fixture
def argvs(monkeypatch):
    seen = []

    def fake_run(cmd, **_kw):
        seen.append(list(cmd))
        return subprocess.CompletedProcess(cmd, 0, stdout="/data/envs/metawrap2-bins/bin/x\n")

    monkeypatch.setattr(subprocess, "run", fake_run)
    return seen


def _selects_by_prefix(argv):
    assert "-n" not in argv
    assert argv[argv.index("-p") + 1] == FOREIGN


def test_depth_samtools_enters_the_env_by_prefix(foreign_env):
    _selects_by_prefix(_depth._samtools("metawrap2-bins"))


def test_capture_in_env_enters_the_env_by_prefix(foreign_env, argvs):
    """It used `-n`, failed, and returned "" for a BAM header without an error."""
    assert _cmd.capture_in_env("metawrap2-bins", ["samtools", "view", "-H", "a.bam"])
    _selects_by_prefix(argvs[0])


def test_tool_path_in_env_enters_the_env_by_prefix(foreign_env, argvs):
    assert _cmd.tool_path_in_env("metawrap2-bins", "samtools") == FOREIGN + "/bin/x"
    _selects_by_prefix(argvs[0])


def test_the_provenance_package_list_lists_the_env_by_prefix(foreign_env, argvs):
    _provenance.conda_env_packages("metawrap2-bins")
    assert argvs[0][:2] == ["mamba", "list"]
    _selects_by_prefix(argvs[0])


def test_with_no_active_root_a_known_prefix_is_used(monkeypatch):
    """A batch job that never activated conda has no root to compare with, and `-n` resolves
    against whatever root the env manager defaults to."""
    monkeypatch.setattr("metawrap2.config.env_prefix", lambda env: FOREIGN)
    monkeypatch.setattr("metawrap2.config.active_conda_root", lambda: None)
    assert _cmd.runner.env_selector("metawrap2-bins") == ["-p", FOREIGN]
    monkeypatch.setattr("metawrap2.config.env_prefix", lambda env: None)
    assert _cmd.runner.env_selector("metawrap2-bins") == ["-n", "metawrap2-bins"]
