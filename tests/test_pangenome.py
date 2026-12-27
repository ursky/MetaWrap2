"""Tests for pangenome partition counts and the low-persistent-share check.

The fixtures are PPanGGOLiN 2.3.2 output for cluster_0027 of a three-sample CAMI2 cohort (a
cluster whose genomes are not one species), plus three rows of `dereplicate`'s cluster table.
"""

from __future__ import annotations

import os

import pytest

from metawrap2 import pangenome as pan
from metawrap2.utils import TableValueError

FIXTURES = os.path.join(os.path.dirname(__file__), "fixtures", "pangenome")


# ── the partitioning, from the right file ────────────────────────────────────────────────────


def test_families_are_counted_from_the_partition_files():
    """Families are counted from the partition files. `Persistent_families` in the per-genome
    table is per genome, so summing it would count shared families once per genome."""
    summary = pan.parse_partitions(FIXTURES, "cluster_0027", reliable=False)
    assert summary is not None
    assert summary.families[pan.PERSISTENT] == 1509
    assert summary.families[pan.SHELL] == 3406
    assert summary.families[pan.CLOUD] == 2446
    assert summary.total_families == 7361
    # PPanGGOLiN's statistics file starts with two `#` settings lines, which a plain DictReader
    # would take as the header.
    assert summary.genomes == 3
    assert summary.mean_genes == pytest.approx((4347 + 2394 + 2901) / 3)
    genes = pan.read_genome_statistics(os.path.join(FIXTURES, "genomes_statistics.tsv"))
    assert genes["metawrap_50_10_bins__bin_017"] == pytest.approx(2394)


# ── what a low persistent share says about the clustering ────────────────────────────────────


def test_a_low_persistent_share_is_evidence_about_the_cluster():
    """A cluster with a low persistent share is flagged as suspect.

    Across seven clusters, six were 68-96% persistent and this one 21%.
    """
    summary = pan.parse_partitions(FIXTURES, "cluster_0027", reliable=False)
    assert summary is not None
    shares = summary.shares
    assert shares[pan.PERSISTENT] == pytest.approx(20.5, abs=0.5)
    assert pan.suspect_groups([summary]) == [summary]
    assert "Check the grouping, starting with" in pan.SUSPECT_CLUSTER_CAVEAT


# ── the representative column ────────────────────────────────────────────────────────────────


def test_the_representative_column_accepts_a_spelling_and_refuses_a_token(tmp_path):
    """A cluster's representative is the genome its pangenome is built around.

    `dereplicate` writes yes/no; another spelling of the same verdict is read, and a cell that is
    neither stops the read rather than leaving the cluster without a representative.
    """
    clusters = pan.read_clusters(os.path.join(FIXTURES, "clusters.tsv"))
    assert [name for name, representative in clusters["cluster_0001"] if representative] == [
        "metawrap_50_10_bins__bin_010_3"
    ]

    header = "cluster\tgenome\trepresentative\n"
    retyped = tmp_path / "retyped.tsv"
    retyped.write_text(header + "cluster_0001\tbin_001\tTrue\ncluster_0001\tbin_002\tFalse\n")
    assert pan.read_clusters(str(retyped))["cluster_0001"] == [
        ("bin_001", True),
        ("bin_002", False),
    ]

    unreadable = tmp_path / "unreadable.tsv"
    unreadable.write_text(header + "cluster_0001\tbin_001\tmaybe\n")
    with pytest.raises(TableValueError):
        pan.read_clusters(str(unreadable))


def test_a_group_with_no_persistent_partition_is_still_flagged_suspect():
    """A group PPanGGOLiN wrote no persistent.txt for is the worst case, not the cleanest.

    parse_partitions only adds a key for a partition file that exists, and suspect_groups
    defaulted the persistent share to 100%, so such a group was reported as 100% outside the
    persistent partition and got no warning.
    """
    summary = pan.PangenomeSummary(
        group="cluster_0027",
        genomes=3,
        families={pan.SHELL: 4000, pan.CLOUD: 3361},
        mean_genes=3214.0,
        reliable=False,
    )
    assert summary.openness == 100.0
    assert pan.suspect_groups([summary]) == [summary]

    # A group with nothing partitioned at all has no share to judge, so it is not flagged.
    nothing = pan.PangenomeSummary(
        group="empty", genomes=0, families={}, mean_genes=None, reliable=False
    )
    assert nothing.openness is None
    assert pan.suspect_groups([nothing]) == []


def test_genomes_come_from_the_recorded_paths_whatever_the_bins_order(tmp_path):
    """Folders sharing a basename get `_2` labels in -b order. dereplicate records each genome's
    path, and pangenome uses it, so listing the folders the other way round still reads each
    genome from its own file."""
    folders = []
    for sample in ("s1", "s2"):
        folder = tmp_path / sample / "bins"
        folder.mkdir(parents=True)
        (folder / "bin_001.fasta").write_text(">c\nACGT\n")
        folders.append(str(folder))
    s1 = os.path.join(folders[0], "bin_001.fasta")
    s2 = os.path.join(folders[1], "bin_001.fasta")
    table = tmp_path / "clusters.tsv"
    table.write_text(
        "cluster\tgenome\tsource\trepresentative\tpath\n"
        "cluster_0001\tbins__bin_001\tbins\tyes\t%s\n"
        "cluster_0001\tbins__bin_001_2\tbins\tno\t%s\n" % (s1, s2)
    )

    # -b in the other order: the labels alone would swap the two genomes.
    labelled = pan.genome_paths(list(reversed(folders)))
    assert labelled == {"bins__bin_001": s2, "bins__bin_001_2": s1}
    paths, moved = pan.resolve_genome_paths(labelled, pan.recorded_paths(str(table)))
    assert paths == {"bins__bin_001": s1, "bins__bin_001_2": s2}
    assert moved == ["bins__bin_001", "bins__bin_001_2"]

    # A recorded genome whose folder was not given is left out, not replaced by another file.
    paths, _moved = pan.resolve_genome_paths(
        pan.genome_paths([folders[1]]), pan.recorded_paths(str(table))
    )
    assert paths == {"bins__bin_001_2": s2}


def test_a_cluster_table_without_paths_falls_back_to_the_labels(tmp_path):
    labelled = {"bins__bin_001": "/x/bin_001.fasta"}
    table = tmp_path / "clusters.tsv"
    table.write_text("cluster\tgenome\trepresentative\ncluster_0001\tbins__bin_001\tyes\n")
    assert pan.resolve_genome_paths(labelled, pan.recorded_paths(str(table))) == (labelled, [])
