"""Viral contigs: quality tier and interpretation of CheckV completeness.

The fixtures are five contigs of output from geNomad 1.12.0 and CheckV 1.1.1 on a CAMI2 assembly.
Real output is used because both schemas were initially misread: CheckV's confidence is in
parentheses in ``completeness_method``, and CheckV's ``provirus`` column is a literal Yes/No
unrelated to geNomad's ``topology``.

Covered:

* ``HMM-based (lower-bound)`` means "at least this complete", not an estimate. 35 of 161 contigs
  on a real assembly have it, mostly viruses with no close relative.
* The tier is taken from CheckV, which applies MIUViG including terminal-repeat evidence for
  Complete genomes, and is not re-derived from the number.
* A contig CheckV did not score is undetermined, not low quality (16 of the 161).
"""

from __future__ import annotations

import os

import pytest

from metawrap2 import viruses
from metawrap2.utils import TableValueError

FIXTURES = os.path.join(os.path.dirname(__file__), "fixtures", "viruses")
GENOMAD = os.path.join(FIXTURES, "virus_summary.tsv")
CHECKV = os.path.join(FIXTURES, "quality_summary.tsv")


@pytest.fixture(scope="module")
def merged():
    return viruses.merge("assembly", viruses.parse_genomad(GENOMAD), viruses.parse_checkv(CHECKV))


# ── parsing real output ──────────────────────────────────────────────────────────────────────


def test_a_lower_bound_is_not_treated_as_an_estimate(merged):
    """An HMM-based completeness figure is treated as a lower bound."""
    assert len(merged) == 5
    bounded = [c for c in merged if c.completeness_confidence == viruses.LOWER_BOUND]
    assert bounded, "the fixture has to contain one for this to test anything"
    assert all(not c.completeness_is_reliable for c in bounded)
    assert all(c.completeness is not None for c in bounded), "the number is still reported"

    # The tier is CheckV's own determination, not re-derived from the completeness number.
    by_contig = {c.contig: viruses.tier_of(c) for c in merged}
    assert by_contig["k141_62224_length_6665_cov_7.3708"] is viruses.Tier.UNDETERMINED
    assert by_contig["k141_21474_length_8868_cov_5.0000"] is viruses.Tier.LOW_QUALITY
    # A contig CheckV never scored is undetermined, not low quality (16 of 161 on a real assembly).
    unscored = [c for c in merged if c.completeness is None]
    assert unscored
    for contig in unscored:
        assert viruses.tier_of(contig) is viruses.Tier.UNDETERMINED
        assert not contig.completeness_is_reliable


def test_the_provirus_flag_comes_from_checkv_not_from_topology():
    """The provirus flag is CheckV's Yes/No column. geNomad's ``topology`` describes terminal
    repeats; reading it as a provirus marker labelled every linear contig a provirus."""
    genomad = {"c1": {"seq_name": "c1", "length": "5000", "topology": "No terminal repeats"}}
    not_provirus = viruses.merge("g", genomad, {})[0]
    assert not not_provirus.provirus

    checkv = {"c1": {"contig_id": "c1", "provirus": "Yes", "proviral_length": "3000"}}
    is_provirus = viruses.merge("g", genomad, checkv)[0]
    assert is_provirus.provirus
    assert is_provirus.trimmed_length == 3000


# ── vOTU clustering ──────────────────────────────────────────────────────────────────────────


def _edge(ref, query, ani, af):
    from metawrap2.modules.dereplicate import Edge

    return Edge(ref, query, ani, af, af)


def test_the_viral_coverage_threshold_keeps_a_shared_region_from_merging():
    """95% ANI over 50% of the sequence is a shared region, not one population. Genome
    thresholds (95/10) would merge these; viral thresholds (95/85) do not."""
    lengths = {"A": 40000, "B": 38000}
    assert len(viruses.build_votus(["A", "B"], [_edge("A", "B", 97.0, 50.0)], lengths)) == 2
    assert len(viruses.build_votus(["A", "B"], [_edge("A", "B", 97.0, 90.0)], lengths)) == 1


# ── yes/no columns in the tables these tools write ───────────────────────────────────────────


def test_an_unreadable_trusted_cell_stops_the_crispr_parse(tmp_path):
    """cctyper's ``Trusted`` column decides whether an array's spacers become host links.

    Read as untrusted, an unknown verdict would drop the array and its spacers with no message.
    """
    table = tmp_path / "crisprs_all.tab"
    columns = "Contig\tCRISPR\tStart\tEnd\tN_repeats\tTrusted\tSubtype\tSubtype_probability\n"
    table.write_text(columns + "c1\tc1_1\t100\t900\t12\tTrue\tI-C\t0.99\n")
    (array,) = viruses.read_crispr_arrays(str(tmp_path), host="g")
    assert array.trusted and array.subtype == "I-C"

    table.write_text(columns + "c1\tc1_1\t100\t900\t12\tsometimes\tI-C\t0.99\n")
    with pytest.raises(TableValueError):
        viruses.read_crispr_arrays(str(tmp_path), host="g")


def test_an_unreadable_provirus_cell_stops_the_checkv_parse(tmp_path):
    """CheckV writes Yes/No; a cell outside the vocabulary is refused, not read as "not one"."""
    table = tmp_path / "quality_summary.tsv"
    columns = "\t".join(viruses.CHECKV_COLUMNS) + "\n"
    table.write_text(columns + "c1\tYes\t3000\t12\t0\tHigh-quality\t95.0\tAAI-based\t0.0\n")
    assert viruses.parse_checkv(str(table))["c1"]["provirus"] == "yes"

    table.write_text(columns + "c1\tpartial\t3000\t12\t0\tHigh-quality\t95.0\tAAI-based\t0.0\n")
    with pytest.raises(TableValueError):
        viruses.parse_checkv(str(table))


# ── a sequence CheckV did not score ───────────────────────────────────────────────────────────


def test_a_sequence_checkv_did_not_score_has_no_host_gene_fraction():
    """host_gene_fraction is blank, not 0.0000, when CheckV failed or was skipped.

    The field is the chimerism signal, so a 0 on an unmeasured contig reads as "no bacterial
    genes, not chimeric" beside a blank completeness that gives the reader no reason to doubt it.
    """
    unscored = viruses.merge("assembly", viruses.parse_genomad(GENOMAD), {})
    assert unscored
    for contig in unscored:
        assert contig.n_host_genes is None
        assert contig.host_gene_fraction is None
        assert viruses.viral_row(contig)["host_gene_fraction"] == ""
        assert viruses.viral_row(contig)["n_host_genes"] == ""


def test_the_host_gene_fraction_is_over_checkvs_own_gene_count(merged):
    """The host-gene count and its denominator both come from CheckV.

    CheckV counts host genes over its provirus-trimmed sequence while geNomad's `n_genes` is over
    the whole contig, so mixing them overstated the fraction on proviruses.
    """
    scored = [c for c in merged if c.n_host_genes is not None]
    assert scored
    for contig in scored:
        assert contig.checkv_gene_count is not None
        assert contig.host_gene_fraction == contig.n_host_genes / contig.checkv_gene_count


def test_a_summary_missing_a_column_this_parser_reads_is_refused(tmp_path):
    """A renamed geNomad or CheckV column is an error, not an empty value on every row.

    Checking one column and reading the rest with row.get turned a schema change into a table of
    rows with no score, no taxonomy and no host genes.
    """
    summary = tmp_path / "virus_summary.tsv"
    columns = [c for c in viruses.GENOMAD_VIRUS_COLUMNS if c != "virus_score"]
    summary.write_text("\t".join(columns) + "\n")
    with pytest.raises(KeyError) as caught:
        viruses.parse_genomad(str(summary))
    assert "virus_score" in str(caught.value) and "geNomad" in str(caught.value)

    # A plasmid summary has no taxonomy or virus score, so it is checked against its own set.
    plasmid = tmp_path / "plasmid_summary.tsv"
    plasmid.write_text(
        "\t".join(viruses.GENOMAD_PLASMID_COLUMNS) + "\np1\t900\tlinear\t3\t0\t0.9\n"
    )
    assert list(viruses.parse_genomad(str(plasmid), viruses.GENOMAD_PLASMID_COLUMNS)) == ["p1"]

    empty = tmp_path / "empty.tsv"
    empty.write_text("")
    with pytest.raises(KeyError):
        viruses.parse_genomad(str(empty))
