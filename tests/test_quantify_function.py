"""quantify_function's handling of a sample it cannot express in the cross-sample unit.

The per-genome-equivalent file is the only unit comparable across samples, and a sample missing
from `singlem microbial_fraction` simply has no rows in it. That absence used to be silent, so a
reader comparing samples had no way to know one had been dropped.
"""

from __future__ import annotations

import os

from _banner import unbanner

from metawrap2 import funcabund as fa
from metawrap2.modules import quantify_function

KOS = (
    "genome\tgene_id\tko\tevidence\n"
    "bin.1\tc1_1\tK00001\tcurated\n"
    "bin.1\tc1_2\tK00002\tcurated\n"
    "bin.2\tc2_1\tK00001\tcurated\n"
)
ABUNDANCE = "Genomic bins\ts1\ts2\nbin.1.fa\t4.0\t2.0\nbin.2.fa\t1.0\t3.0\n"


def _inputs(tmp_path, fraction_rows):
    (tmp_path / "kos.tsv").write_text(KOS)
    (tmp_path / "abundance.tsv").write_text(ABUNDANCE)
    argv = [
        "-o",
        str(tmp_path / "out"),
        "-k",
        str(tmp_path / "kos.tsv"),
        "-a",
        str(tmp_path / "abundance.tsv"),
    ]
    if fraction_rows is not None:
        path = tmp_path / "fraction.tsv"
        path.write_text(
            "sample\tread_fraction\n" + "".join("%s\t%s\n" % row for row in fraction_rows.items())
        )
        argv += ["--microbial-fraction", str(path)]
    return argv


def test_a_sample_with_no_microbial_fraction_is_named_not_quietly_dropped(tmp_path, capsys):
    """The warning names the sample and the file it is left out of.

    `if not fraction: continue` wrote the per-genome-equivalent table without that sample and said
    nothing, so the one unit the module calls comparable across samples silently covered fewer
    samples than the run had.
    """
    assert quantify_function.main(_inputs(tmp_path, {"s1": "40.0"})) == 0

    text = unbanner(capsys.readouterr().out)
    assert "s2" in text and fa.Unit.PER_GENOME_EQUIVALENT.value in text

    table = os.path.join(str(tmp_path / "out"), "ko_abundance_per_genome_equivalent.tsv")
    with open(table) as handle:
        rows = [line.split("\t")[0] for line in handle.read().splitlines()[1:]]
    assert set(rows) == {"s1"}, "s2 is still absent; the point is that the run says so"


def test_every_sample_measured_warns_about_none(tmp_path, capsys):
    """With a fraction for every sample there is nothing to report."""
    assert quantify_function.main(_inputs(tmp_path, {"s1": "40.0", "s2": "55.0"})) == 0
    assert "no microbial fraction" not in unbanner(capsys.readouterr().out)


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
            ]
        )
        == 0
    )
    text = unbanner(capsys.readouterr().out)
    assert "contribute nothing" not in text, "both genomes matched their KO annotation"
