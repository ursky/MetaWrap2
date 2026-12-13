import io

import pytest

from metawrap2.modules import kraken2
from metawrap2.scripts import kraken2_translate, kraken_to_krona


def test_command_templates_format_cleanly():
    cmd = kraken2.KRAKEN2_PAIRED.format(db="/db", threads=4, out="s.krak2", r1="a", r2="b")
    assert "{" not in cmd and "--paired" in cmd and "--use-names" in cmd

    cmd = kraken2.KRAKEN2_SINGLE.format(db="/db", threads=4, out="s.krak2", seq="asm.fa")
    assert "{" not in cmd and "--paired" not in cmd

    cmd = kraken2.KTIMPORTTEXT.format(out="k.html", krona_files="a.krona b.krona")
    assert "{" not in cmd and "ktImportText -o k.html" in cmd


# ── kraken_to_krona ───────────────────────────────────────────────────────────────────────────


def _krona(tmp_path, text):
    path = tmp_path / "s.kraken2"
    path.write_text(text)
    out = io.StringIO()
    kraken_to_krona.to_krona(str(path), out)
    return {
        line.split("\t", 1)[1]: float(line.split("\t", 1)[0])
        for line in out.getvalue().splitlines()
    }


def test_unclassified_rows_keep_their_weight_as_an_unclassified_wedge(tmp_path):
    """A row with an empty lineage is counted, not dropped.

    kraken2_translate writes `contig<TAB>` for an unclassified read; `line.strip()` removed the
    tab, the row became one field and was skipped, so every taxon's percentage was a share of the
    classified fraction only.
    """
    counts = _krona(tmp_path, "read1\tBacteria;Firmicutes\nread2\t\nread3\t\n")
    assert counts == {"Bacteria\tFirmicutes": 1.0, kraken_to_krona.UNCLASSIFIED: 2.0}


def test_a_non_spades_header_that_contains_length_does_not_raise(tmp_path):
    """A header holding `length` in a non-SPAdes layout weighs 1 instead of crashing float()."""
    counts = _krona(
        tmp_path, "read_length_of_sample_1_x\tBacteria\nNODE_1_length_100_cov_2\tBacteria\n"
    )
    assert counts == {"Bacteria": 201.0}, "1 for the unparseable header, 100*2 for the SPAdes one"


def test_a_megahit_contig_weighs_one_rather_than_guessing_a_coverage(tmp_path):
    """MEGAHIT and Flye headers carry no length or coverage, so each contig counts once."""
    assert kraken_to_krona.spades_weight("k141_123") is None
    assert kraken_to_krona.spades_weight("contig_1") is None
    assert kraken_to_krona.spades_weight("NODE_2_length_1000_cov_5.0") == 5000.0


# ── kraken2_translate ─────────────────────────────────────────────────────────────────────────


def _taxdump(tmp_path, names, nodes):
    directory = tmp_path / "taxdump"
    directory.mkdir()
    (directory / "names.dmp").write_text(
        "".join("%s\t|\t%s\t|\t\t|\tscientific name\t|\n" % (taxid, name) for taxid, name in names)
    )
    (directory / "nodes.dmp").write_text(
        "".join("%s\t|\t%s\t|\trank\t|\n" % (child, parent) for child, parent in nodes)
    )
    return str(directory)


def test_a_taxid_the_taxdump_does_not_name_says_which_file_and_why(tmp_path):
    """An unknown taxid raises TaxonomyMismatch naming the file, the row and the release mismatch.

    A prebuilt Kraken2 index and a separately downloaded TAXDUMP can be from different NCBI
    releases, and a bare `KeyError: '2951724'` from inside a helper named none of that.
    """
    taxdump = _taxdump(tmp_path, [("2", "Bacteria")], [("2", "1")])
    annotations = tmp_path / "s.krak2"
    annotations.write_text("C\tcontig_7\tUnknown species (taxid 999)\t1000\t\n")

    with pytest.raises(kraken2_translate.TaxonomyMismatch) as caught:
        kraken2_translate.translate_kraken2_annotations(
            annotation_file=str(annotations),
            kraken2_db=taxdump,
            output=str(tmp_path / "out.kraken2"),
        )
    message = str(caught.value)
    assert "contig_7" in message and "999" in message and "s.krak2" in message
    assert "different" in message, "the hint names the release mismatch"


def test_a_bare_taxid_keeps_its_last_digit(tmp_path):
    """The taxid is read from `(taxid N)` when present, else taken whole.

    `cut[2].split()[-1][:-1]` dropped the last digit of a bare taxid, which only happened to work
    because every command template passes --use-names.
    """
    assert kraken2_translate.taxid_of("Escherichia coli (taxid 562)") == "562"
    assert kraken2_translate.taxid_of("562") == "562"


def test_a_zero_byte_translated_file_is_not_accepted_as_already_done(tmp_path):
    """An interrupted run leaves an empty .kraken2; it is rewritten, not skipped."""
    taxdump = _taxdump(tmp_path, [("1", "root"), ("2", "Bacteria")], [("2", "1")])
    annotations = tmp_path / "s.krak2"
    annotations.write_text("C\tcontig_1\tBacteria (taxid 2)\t1000\t\n")
    output = tmp_path / "out.kraken2"
    output.write_text("")

    kraken2_translate.translate_kraken2_annotations(
        annotation_file=str(annotations), kraken2_db=taxdump, output=str(output)
    )
    assert output.read_text() == "contig_1\troot;Bacteria\n"
