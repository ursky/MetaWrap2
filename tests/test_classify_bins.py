"""classify_bins: the tool commands, and the per-bin consensus taxonomy helper.

The consensus helper was ported from MetaWrap1 without the package's header and bin-listing
conventions, so the tests below pin them: the taxonomy is looked up by contig id, only FASTA
files count as bins, and the majority rule is the >50% the docstring states.
"""

from metawrap2.modules import classify_bins
from metawrap2.scripts import classify_bins as helper


def test_command_templates_format_cleanly():
    # blastdb is the full -db argument (directory + database name), so databases not named "nt"
    # work.
    b = classify_bins.BLASTN.format(threads=8, blastdb="/db/nt", query="q.fa")
    assert "{" not in b and "-num_threads 8" in b and "-db /db/nt" in b and "-query q.fa" in b
    b = classify_bins.BLASTN.format(threads=1, blastdb="/db/core_nt", query="q.fa")
    assert "-db /db/core_nt" in b
    t = classify_bins.TAXATOR.format(
        taxdump="/tax",
        taxator_t=0.3,
        taxator_e=0.01,
        mapping="m.tax",
        input="in.tab",
        output="out.gff3",
    )
    assert "{" not in t and "TAXATORTK_TAXONOMY_NCBI=/tax" in t and "< in.tab > out.gff3" in t
    # binner and taxknife are taxator-tk tools and also need TAXATORTK_TAXONOMY_NCBI; without it
    # binner aborts ("Specify the folder containing the NCBI taxonomy dump files as
    # TAXATORTK_TAXONOMY_NCBI environment variable").
    bn = classify_bins.BINNER.format(
        taxdump="/tax", predictions="p.gff3", genus_cutoff=0.6, output="b.txt"
    )
    assert "{" not in bn and "genus:0.6" in bn
    assert "TAXATORTK_TAXONOMY_NCBI=/tax" in bn
    tk = classify_bins.TAXKNIFE.format(taxdump="/tax", binned="b.txt", output="c.tab")
    assert "{" not in tk and "grep -v 'Could not'" in tk
    assert "TAXATORTK_TAXONOMY_NCBI=/tax" in tk


# ── consensus taxonomy ────────────────────────────────────────────────────────────────────────


def _taxonomy_table(tmp_path, rows):
    path = tmp_path / "contig_taxonomy.tsv"
    path.write_text("".join("%s\t%s\n" % row for row in rows))
    return str(path)


def test_a_metabat2_header_still_finds_its_contig_in_the_taxonomy_table(tmp_path):
    """The lookup is by contig id, so metaBAT2's depth fields in the header do not break it.

    Keying on the whole header left every contig of such a bin unmatched, and every bin got an
    empty lineage, reported as a successful classification.
    """
    bins = tmp_path / "bins"
    bins.mkdir()
    (bins / "bin.1.fa").write_text(
        ">NODE_2_length_8_cov_2.76 total_depth=41.98 sample_depths=18.3,23.5\nACGTACGT\n"
    )
    table = _taxonomy_table(tmp_path, [("NODE_2_length_8_cov_2.76", "Bacteria;Firmicutes")])

    assert list(helper.consensus_taxonomy(table, str(bins))) == [
        ("bin.1.fa", "Bacteria;Firmicutes")
    ]


def test_only_fasta_files_in_a_bin_folder_are_classified_as_bins(tmp_path):
    """A stats table, the unbinned catch-all and a tool subdirectory are not bins.

    os.listdir gave `unbinned.fa` a meaningless consensus taxonomy, and reading a subdirectory as
    FASTA raised IsADirectoryError after the whole MEGABLAST stage had run.
    """
    bins = tmp_path / "bins"
    bins.mkdir()
    (bins / "bin.1.fa").write_text(">c1\nACGT\n")
    (bins / "unbinned.fa").write_text(">c2\nACGT\n")
    (bins / "metawrap_70_10_bins.stats.tsv").write_text("bin\tcompleteness\n")
    (bins / "work_files").mkdir()
    table = _taxonomy_table(tmp_path, [("c1", "Bacteria"), ("c2", "Bacteria")])

    assert [name for name, _lineage in helper.consensus_taxonomy(table, str(bins))] == ["bin.1.fa"]


def test_a_bare_majority_descends_and_the_rule_is_more_than_half():
    """The majority rule is >50%, as the module docstring says, not >=51%.

    `100 * max // total > 50` floored a 50.5% majority to 50 and stopped there, truncating the
    lineage of a bin that is half one genus.
    """
    tree = {"Bacteroides": [505, {}], "Prevotella": [495, {}]}
    assert helper.traverse(tree, [], 0) == ["Bacteroides"]

    # Exactly half is still not a majority.
    assert helper.traverse({"a": [500, {}], "b": [500, {}]}, [], 0) == []


def test_zero_length_contigs_do_not_divide_by_zero():
    """A tree whose only weights are 0 stops instead of raising ZeroDivisionError."""
    assert helper.traverse({"Bacteria": [0, {}]}, [], 0) == []
