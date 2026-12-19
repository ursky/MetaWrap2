"""The eukaryotes module: Tiara's contig calls to a domain per bin, and EukCC's scores for them.

Tool calls are faked. The fake outputs follow the formats of the pinned releases:

* Tiara 1.0.3 writes ``sequence_id``, ``class_fst_stage`` and ``class_snd_stage``, tab-separated,
  with the full FASTA description as ``sequence_id`` and ``n/a`` as the second stage of anything
  that is not an organelle. Sequences under ``--min_len`` are left out, so a table can be the
  header alone.
* EukCC 2.3.1's ``eukcc folder`` writes ``eukcc.tsv`` and ``bad_quality.tsv`` with the columns
  ``bin completeness contamination ncbi_lng ncbi_lng_names``, ``NA`` where it gave no estimate.
"""

from __future__ import annotations

import csv
import os
import shlex

import pytest

from metawrap2 import eukaryotes as euk
from metawrap2.commands import check as check_cmd
from metawrap2.config import DEFAULT_OPTIONAL_ENVS, MODULE_DB_NEEDS, MODULE_ENVS, OPTIONAL_ENVS
from metawrap2.modules import eukaryotes

TIARA_HEADER = "sequence_id\tclass_fst_stage\tclass_snd_stage\n"
EUKCC_HEADER = "bin\tcompleteness\tcontamination\tncbi_lng\tncbi_lng_names\n"


def _bins(tmp_path, spec):
    """A bin folder from ``{bin: [(contig, length), ...]}``."""
    folder = tmp_path / "bins"
    folder.mkdir()
    for name, contigs in spec.items():
        with open(folder / (name + ".fa"), "w") as out:
            out.writelines(
                ">%s some description\n%s\n" % (contig, "A" * length) for contig, length in contigs
            )
    return str(folder)


def _tiara(path, calls):
    with open(path, "w") as out:
        out.write(TIARA_HEADER)
        for contig, first in calls.items():
            second = "mitochondrion" if first == "organelle" else "n/a"
            out.write("%s some description\t%s\t%s\n" % (contig, first, second))


def _eukcc(outdir, good=(), poor=()):
    os.makedirs(outdir, exist_ok=True)
    for table, rows in ((euk.EUKCC_TABLE, good), (euk.EUKCC_POOR_TABLE, poor)):
        with open(os.path.join(outdir, table), "w") as out:
            out.write(EUKCC_HEADER)
            out.writelines("\t".join(row) + "\n" for row in rows)


def _flag(cmd, flag):
    words = shlex.split(cmd)
    return words[words.index(flag) + 1]


class FakeTools:
    """Stands in for `run`: writes each tool's output where the module reads it."""

    def __init__(self, calls, eukcc_good=(), eukcc_poor=(), eukcc_rc=0, write_eukcc=True):
        self.calls = calls
        self.eukcc_good = eukcc_good
        self.eukcc_poor = eukcc_poor
        self.eukcc_rc = eukcc_rc
        self.write_eukcc = write_eukcc
        self.commands = []

    def __call__(self, cmd, **kwargs):
        self.commands.append((cmd, kwargs))
        words = shlex.split(cmd)
        if words[0] == "tiara":
            _tiara(_flag(cmd, "-o"), self.calls)
        elif words[0] == "eukcc":
            self.staged = sorted(os.listdir(words[-1]))
            if self.write_eukcc:
                _eukcc(_flag(cmd, "--out"), self.eukcc_good, self.eukcc_poor)
            return self.eukcc_rc
        elif words[:2] == ["metaeuk", "easy-predict"]:
            with open(words[4] + ".fas", "w") as out:
                out.write(">p1\nMK\n>p2\nMK\n")
        return 0

    def tools(self):
        return [shlex.split(cmd)[0] for cmd, _ in self.commands]


def _table(out):
    with open(os.path.join(out, eukaryotes.BIN_TABLE)) as fh:
        return {row["bin"]: row for row in csv.DictReader(fh, delimiter="\t")}


def _main(tmp_path, bins, *extra):
    out = str(tmp_path / "out")
    eukaryotes.main(["-b", bins, "-o", out, "--eukcc-db", str(tmp_path), *extra])
    return out


# --- parsing --------------------------------------------------------------------------------


def test_tiara_ids_are_cut_at_the_first_space(tmp_path):
    """Tiara writes the whole description line; contigs are matched on their id."""
    path = str(tmp_path / "tiara.tsv")
    _tiara(path, {"c1": "eukarya", "c2": "organelle", "c3": "bacteria"})
    assert euk.parse_tiara(path) == {"c1": "eukarya", "c2": "organelle", "c3": "bacteria"}


def test_a_table_that_is_not_tiaras_is_refused(tmp_path):
    path = tmp_path / "other.tsv"
    path.write_text("contig\tclass\nc1\teukarya\n")
    with pytest.raises(ValueError):
        euk.parse_tiara(str(path))


def test_eukcc_tables_give_scores_by_bin_stem(tmp_path):
    """Both tables are read; NA rows have no numbers and marker set `none`."""
    _eukcc(
        str(tmp_path),
        good=[
            ("bin.1.fa", "92.5", "1.2", "1-2759-2611352", "root-Eukaryota-Fungi"),
            ("bin.3.fa", "NA", "NA", "NA", "NA"),
        ],
        poor=[("bin.2.fa", "40.0", "3.0", "1-2759", "root-Eukaryota")],
    )
    scores = euk.parse_eukcc(str(tmp_path))
    assert scores["bin.1"] == euk.EukccScore(92.5, 1.2, "good", "root-Eukaryota-Fungi")
    assert scores["bin.2"].marker_set == "poor"
    assert scores["bin.3"] == euk.EukccScore(None, None, "none", "")


def test_no_eukcc_tables_is_no_scores(tmp_path):
    assert euk.parse_eukcc(str(tmp_path / "absent")) == {}


# --- the majority rule ----------------------------------------------------------------------


def test_a_bin_is_eukaryotic_when_most_classified_bp_is_eukaryotic():
    calls = {"e1": "eukarya", "o1": "organelle", "p1": "bacteria", "u1": "unknown"}
    domain = euk.bin_domain(
        "b", [("e1", 5000), ("o1", 1000), ("p1", 3000), ("u1", 1000), ("short", 500)], calls
    )
    # Organelle counts as eukaryotic; the 500 bp contig Tiara skipped is outside the fraction.
    assert domain.length == 10500
    assert domain.classified_bp == 10000
    assert domain.eukaryotic_fraction == pytest.approx(0.6)
    assert domain.domain() == euk.EUKARYOTE
    assert domain.domain(0.7) == euk.MIXED


def test_exactly_half_is_not_a_majority():
    calls = {"e1": "eukarya", "p1": "archaea"}
    domain = euk.bin_domain("b", [("e1", 4000), ("p1", 4000)], calls)
    assert domain.eukaryotic_fraction == pytest.approx(0.5)
    assert domain.domain() == euk.MIXED
    assert domain.domain(0.49) == euk.EUKARYOTE


def test_a_bin_with_no_eukaryotic_contigs_is_prokaryotic():
    calls = {"p1": "bacteria", "p2": "prokarya"}
    domain = euk.bin_domain("b", [("p1", 4000), ("p2", 4000)], calls)
    assert domain.eukaryotic_fraction == 0.0
    assert domain.domain() == euk.PROKARYOTE
    row = euk.bin_row(domain, 0.5, None)
    assert row["eukcc_quality_tier"] == euk.NOT_ASSESSED
    assert row["eukcc_completeness"] == ""


def test_a_bin_tiara_did_not_classify_is_unclassified():
    domain = euk.bin_domain("b", [("short", 2000)], {})
    assert domain.eukaryotic_fraction is None
    assert domain.domain() == euk.UNCLASSIFIED
    assert euk.bin_row(domain, 0.5, None)["eukaryotic_fraction"] == ""


def test_eukcc_scores_get_the_prokaryotic_thresholds():
    domain = euk.bin_domain("b", [("e1", 4000)], {"e1": "eukarya"})

    def tier(completeness, contamination):
        score = euk.EukccScore(completeness, contamination, "good", "")
        return euk.bin_row(domain, 0.5, score)["eukcc_quality_tier"]

    assert tier(95.0, 1.0) == "high_quality_unverified_rrna"
    assert tier(60.0, 4.0) == "medium_quality"
    assert tier(30.0, 4.0) == "low_quality"
    assert tier(95.0, 12.0) == "not_mimag"
    assert tier(None, None) == "unscored"


@pytest.mark.parametrize("value", ["-0.1", "1", "1.5"])
def test_the_threshold_is_a_fraction_below_one(value, tmp_path):
    with pytest.raises(SystemExit):
        eukaryotes._parse_args(["-b", "x", "-o", "y", "--min-eukaryotic-fraction", value])


# --- the module, with the tools faked -------------------------------------------------------


def test_only_eukaryotic_bins_go_to_eukcc_and_the_table_has_every_bin(tmp_path, monkeypatch):
    bins = _bins(
        tmp_path,
        {
            "bin.1": [("e1", 6000), ("e2", 4000), ("p9", 3000)],
            "bin.2": [("p1", 5000), ("p2", 5000)],
        },
    )
    fake = FakeTools(
        {"e1": "eukarya", "e2": "eukarya", "p9": "bacteria", "p1": "bacteria", "p2": "archaea"},
        eukcc_good=[("bin.1.fa", "91.3", "0.8", "1-2759", "root-Eukaryota")],
    )
    monkeypatch.setattr(eukaryotes, "run", fake)

    out = _main(tmp_path, bins)

    assert fake.tools() == ["tiara", "eukcc"]
    assert fake.staged == ["bin.1.fa"]
    assert "--no_merge" in shlex.split(fake.commands[1][0])
    rows = _table(out)
    assert rows["bin.1"]["domain"] == "eukaryote"
    assert rows["bin.1"]["eukaryotic_fraction"] == "0.7692"
    assert rows["bin.1"]["eukcc_completeness"] == "91.30"
    assert rows["bin.1"]["eukcc_quality_tier"] == "high_quality_unverified_rrna"
    assert rows["bin.2"]["domain"] == "prokaryote"
    assert rows["bin.2"]["eukcc_quality_tier"] == "not_assessed"


def test_no_eukaryotic_bin_means_eukcc_is_not_run(tmp_path, monkeypatch):
    bins = _bins(tmp_path, {"bin.1": [("p1", 5000)]})
    fake = FakeTools({"p1": "bacteria"})
    monkeypatch.setattr(eukaryotes, "run", fake)

    out = _main(tmp_path, bins, "--gene-calls", "--metaeuk-db", str(tmp_path))

    assert fake.tools() == ["tiara"]
    assert _table(out)["bin.1"]["domain"] == "prokaryote"


def test_missing_eukcc_output_leaves_eukaryotic_bins_unscored(tmp_path, monkeypatch):
    """EukCC failing is a warning: the table is written, and the tier says nothing was scored."""
    bins = _bins(tmp_path, {"bin.1": [("e1", 6000)]})
    fake = FakeTools({"e1": "eukarya"}, eukcc_rc=1, write_eukcc=False)
    monkeypatch.setattr(eukaryotes, "run", fake)
    warned = []
    monkeypatch.setattr(eukaryotes, "warning", warned.append)

    out = _main(tmp_path, bins)

    row = _table(out)["bin.1"]
    assert row["domain"] == "eukaryote"
    assert row["eukcc_quality_tier"] == "unscored"
    assert row["eukcc_completeness"] == ""
    assert any("EukCC failed" in w for w in warned)


def test_empty_tiara_output_gives_unclassified_bins(tmp_path, monkeypatch):
    """Every contig is under Tiara's 3000 bp minimum, so Tiara writes only its header."""
    bins = _bins(tmp_path, {"bin.1": [("c1", 2000)], "bin.2": [("c2", 1500)]})
    fake = FakeTools({})
    monkeypatch.setattr(eukaryotes, "run", fake)

    out = _main(tmp_path, bins)

    assert fake.tools() == ["tiara"]
    rows = _table(out)
    assert {row["domain"] for row in rows.values()} == {"unclassified"}
    assert {row["eukcc_quality_tier"] for row in rows.values()} == {"not_assessed"}


def test_tiara_failing_stops_the_run(tmp_path, monkeypatch):
    bins = _bins(tmp_path, {"bin.1": [("c1", 5000)]})
    monkeypatch.setattr(eukaryotes, "run", lambda *a, **k: 1)
    with pytest.raises(SystemExit):
        _main(tmp_path, bins)


def test_gene_calls_run_metaeuk_on_the_eukaryotic_bins_only(tmp_path, monkeypatch):
    bins = _bins(tmp_path, {"bin.1": [("e1", 6000)], "bin.2": [("p1", 6000)]})
    fake = FakeTools(
        {"e1": "eukarya", "p1": "bacteria"},
        eukcc_good=[("bin.1.fa", "55", "2", "1-2759", "root-Eukaryota")],
    )
    monkeypatch.setattr(eukaryotes, "run", fake)
    reference = tmp_path / "reference.faa"
    reference.write_text(">r\nMK\n")

    out = _main(tmp_path, bins, "--gene-calls", "--metaeuk-db", str(reference))

    metaeuk = [cmd for cmd, _ in fake.commands if cmd.startswith("metaeuk")]
    assert len(metaeuk) == 1 and "bin.1.fa" in metaeuk[0]
    assert shlex.split(metaeuk[0])[3] == str(reference)
    rows = _table(out)
    assert rows["bin.1"]["metaeuk_proteins"] == "2"
    assert rows["bin.2"]["metaeuk_proteins"] == ""


def test_with_the_assembly_tiara_reads_the_assembly(tmp_path, monkeypatch):
    bins = _bins(tmp_path, {"bin.1": [("e1", 6000)]})
    assembly = tmp_path / "assembly.fasta"
    assembly.write_text(">e1\n%s\n>e2\n%s\n" % ("A" * 6000, "A" * 4000))
    fake = FakeTools({"e1": "eukarya", "e2": "eukarya"}, eukcc_good=[])
    monkeypatch.setattr(eukaryotes, "run", fake)

    _main(tmp_path, bins, "-a", str(assembly))

    assert _flag(fake.commands[0][0], "-i") == str(assembly)


# --- registration ---------------------------------------------------------------------------


def test_the_module_is_opt_in():
    """Not in a module env quickstart builds, nor in an env a default run uses."""
    assert "eukaryotes" not in MODULE_ENVS
    assert not any("eukaryotes" in users for users in DEFAULT_OPTIONAL_ENVS.values())
    assert {"tiara", "eukcc"} <= set(OPTIONAL_ENVS)


def test_check_lists_both_envs_and_the_databases_a_command_needs():
    envs = check_cmd.envs_for_command("eukaryotes", ["-b", "bins", "-o", "out"])
    assert envs == [OPTIONAL_ENVS["tiara"], OPTIONAL_ENVS["eukcc"]]
    keys = {need.key: need for need in MODULE_DB_NEEDS["eukaryotes"]}
    assert keys["METAEUK_DB"].when == "--gene-calls"
    assert not keys["EUKCC_DB"].when
