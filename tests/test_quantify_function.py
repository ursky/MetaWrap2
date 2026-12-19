"""quantify_function: what kind of number the abundance table holds, and the units it writes.

quant_bins' default table (sylph) is a share of sequence, which grows with genome length, so it is
divided by genome length; a coverage table is not. The per-genome-equivalent unit is the mean copy
number per cell of the annotated genomes, which does not depend on depth or on the table's scale.
"""

from __future__ import annotations

import json

import pytest
from _banner import unbanner

from metawrap2.modules import quantify_function

KOS = (
    "genome\tgene_id\tko\tevidence\n"
    "bin.1\tc1_1\tK00001\tcurated\n"
    "bin.1\tc1_2\tK00002\tcurated\n"
    "bin.2\tc2_1\tK00001\tcurated\n"
)
ABUNDANCE = "Genomic bins\ts1\ts2\nbin.1.fa\t4.0\t2.0\nbin.2.fa\t1.0\t3.0\n"


def _inputs(tmp_path, *extra):
    (tmp_path / "kos.tsv").write_text(KOS)
    (tmp_path / "abundance.tsv").write_text(ABUNDANCE)
    return [
        "-o",
        str(tmp_path / "out"),
        "-k",
        str(tmp_path / "kos.tsv"),
        "-a",
        str(tmp_path / "abundance.tsv"),
        *extra,
    ]


def _values(path):
    out = {}
    with open(path) as handle:
        lines = handle.read().splitlines()
    header = lines[0].split("\t")
    for line in lines[1:]:
        row = dict(zip(header, line.split("\t")))
        out[(row["sample"], row["feature"])] = float(row["value"])
    return out


def test_a_table_with_no_record_of_its_quantifier_is_refused_without_a_kind(tmp_path, capsys):
    """quant_bins' default (sylph) and CoverM need opposite handling, so the kind is not guessed."""
    with pytest.raises(SystemExit):
        quantify_function.main(_inputs(tmp_path))
    assert "--abundance-kind" in unbanner(capsys.readouterr().out)


def _community(tmp_path, quantifier, scale=1.0):
    """Two genomes with equal cells, 2 Mb and 6 Mb, as quant_bins writes the table.

    sylph's Sequence_abundance is a share of sequence, 25% and 75%; a depth table gives both the
    same coverage. bin.2 carries K00002 and both carry K00001 once.
    """
    bins = tmp_path / "bins"
    bins.mkdir()
    for name, length in (("bin.1", 2_000_000), ("bin.2", 6_000_000)):
        (bins / (name + ".fa")).write_text(">%s_1\n%s\n" % (name, "A" * length))
    quant = tmp_path / ("QUANT_" + quantifier)
    quant.mkdir()
    values = {"sylph": (25.0, 75.0), "depth": (10.0 * scale, 10.0 * scale)}[quantifier]
    (quant / "bin_abundance_table.tsv").write_text(
        "Genomic bins\ts1\nbin.1.fa\t%s\nbin.2.fa\t%s\n" % values
    )
    (quant / "run_config.json").write_text(
        json.dumps(
            {"module": "quant_bins", "parameters": {"quantifier": quantifier, "bins": str(bins)}}
        )
    )
    (tmp_path / "kos.tsv").write_text(
        "genome\tgene_id\tko\tevidence\n"
        "bin.1\tc1_1\tK00001\tcurated\n"
        "bin.2\tc2_1\tK00001\tcurated\n"
        "bin.2\tc2_2\tK00002\tcurated\n"
    )
    out = tmp_path / ("out_%s_%g" % (quantifier, scale))
    argv = ["-o", str(out), "-k", str(tmp_path / "kos.tsv")]
    return argv + ["-a", str(quant / "bin_abundance_table.tsv")], out


def test_a_sylph_table_is_divided_by_genome_length(tmp_path, capsys):
    """Equal cells: K00001 is in both genomes, K00002 in one, so K00002 is a third of the profile.

    Read as coverage, the 6 Mb genome weighed three times the 2 Mb one and K00002 came out 3/7.
    """
    argv, out = _community(tmp_path, "sylph")
    assert quantify_function.main(argv) == 0
    assert "sequence_fraction" in unbanner(capsys.readouterr().out)
    relative = _values(str(out / "ko_abundance_relative.tsv"))
    assert relative[("s1", "K00002")] == pytest.approx(1 / 3, rel=1e-4)
    per_cell = _values(str(out / "ko_abundance_per_genome_equivalent.tsv"))
    assert per_cell[("s1", "K00001")] == pytest.approx(1.0, rel=1e-4)
    assert per_cell[("s1", "K00002")] == pytest.approx(0.5, rel=1e-4)


def test_copies_per_genome_equivalent_does_not_depend_on_depth(tmp_path):
    """The same community at twice the depth gives the same values.

    Divided by the prokaryotic read fraction, a coverage table gave values proportional to depth,
    and a percentage table values 100 times too large.
    """
    tables = []
    for scale in (1.0, 2.0):
        (tmp_path / str(scale)).mkdir()
        argv, out = _community(tmp_path / str(scale), "depth", scale)
        assert quantify_function.main(argv) == 0
        tables.append(_values(str(out / "ko_abundance_per_genome_equivalent.tsv")))
    assert tables[0] == tables[1]
    assert tables[0][("s1", "K00001")] == pytest.approx(1.0)
    assert tables[0][("s1", "K00002")] == pytest.approx(0.5)


def test_the_microbial_fraction_is_accepted_and_not_used(tmp_path, capsys):
    path = tmp_path / "fraction.tsv"
    path.write_text("sample\tread_fraction\ns1\t40.0\n")
    argv = _inputs(tmp_path, "--abundance-kind", "coverage", "--microbial-fraction", str(path))
    assert quantify_function.main(argv) == 0
    assert "no longer used" in unbanner(capsys.readouterr().out)
    values = _values(str(tmp_path / "out" / "ko_abundance_per_genome_equivalent.tsv"))
    # bin.1 (4.0) has K00001 and K00002, bin.2 (1.0) has K00001: K00001 is in every cell.
    assert values[("s1", "K00001")] == pytest.approx(1.0)
    assert values[("s1", "K00002")] == pytest.approx(0.8)


def test_a_gzipped_bin_keys_the_same_way_as_the_plain_one(tmp_path, capsys):
    """Row labels go through the shared bin_label, so `bin.1.fa.gz` matches the KO table.

    The local four-extension loop did not handle `.fa.gz`, so such a genome kept its extension and
    matched no KO annotation.
    """
    (tmp_path / "kos.tsv").write_text(KOS)
    (tmp_path / "abundance.tsv").write_text(
        "Genomic bins\ts1\nbin.1.fa.gz\t4.0\nbin.2.fasta\t1.0\n"
    )
    assert (
        quantify_function.main(
            [
                "-o",
                str(tmp_path / "out"),
                "-k",
                str(tmp_path / "kos.tsv"),
                "-a",
                str(tmp_path / "abundance.tsv"),
                "--abundance-kind",
                "coverage",
            ]
        )
        == 0
    )
    text = unbanner(capsys.readouterr().out)
    assert "contribute nothing" not in text, "both genomes matched their KO annotation"
