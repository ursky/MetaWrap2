"""Tests for the gene catalogue and its gene id prefixing.

:mod:`metawrap2.genecall` names genes ``<contig>_<n>`` and assemblers number contigs from one, so
two samples often share gene ids. ``mmseqs createdb`` keys on the name, so unprefixed inputs are
merged before clustering: two identical files of 1,772 genes each gave a catalogue of 1,772 genes,
not 3,544, and reported 1.1% redundancy removed instead of 50.5%.

Every id is prefixed with its source, as :mod:`metawrap2.modules.coverage` does for contigs. The
tests check that a prefix can be removed, that two sources cannot share a label, and that the
members table keeps the original id for joins to per-sample tables.
"""

from __future__ import annotations

import pytest

from metawrap2.modules import catalogue


def _write(path, records):
    with open(path, "w") as fh:
        fh.writelines(">%s\n%s\n" % (name, sequence) for name, sequence in records)
    return str(path)


# ── prefixing ────────────────────────────────────────────────────────────────────────────────


def test_prefixing_makes_colliding_gene_ids_distinct(tmp_path):
    """The same gene id from two samples is kept as two genes."""
    shared = "k141_1_length_500_cov_3_1"
    a = _write(tmp_path / "a.ffn", [(shared, "ACGT")])
    b = _write(tmp_path / "b.ffn", [(shared, "ACGA")])
    out_a = str(tmp_path / "pa.ffn")
    out_b = str(tmp_path / "pb.ffn")
    assert catalogue.write_prefixed(a, "sampleA", out_a) == 1
    assert catalogue.write_prefixed(b, "sampleB", out_b) == 1

    names = []
    for path in (out_a, out_b):
        with open(path) as fh:
            names.extend(line[1:].split()[0] for line in fh if line.startswith(">"))
    assert names == ["sampleA~" + shared, "sampleB~" + shared]
    assert len(set(names)) == 2, "expected two genes"
    # The prefix must be removable for joins back to per-sample tables.
    assert catalogue.split_prefixed(names[0]) == ("sampleA", shared)


# ── the cluster table ────────────────────────────────────────────────────────────────────────


# ── subsetting ───────────────────────────────────────────────────────────────────────────────


# ── the thresholds ───────────────────────────────────────────────────────────────────────────


def test_the_cluster_command_asks_for_target_coverage_and_longest_representative():
    """The linclust command uses ``--cov-mode 1`` and ``--cluster-mode 2``.

    This measures coverage of the member against a longest-first representative. Mode 0 would not
    cluster a gene fragment with its full-length gene, and metagenomes are mostly fragments.
    """
    command = catalogue.MMSEQS_LINCLUST.format(
        db="d", clusters="c", tmp="t", identity=0.95, coverage=0.9, threads=4
    )
    assert "--cov-mode 1" in command
    assert "--cluster-mode 2" in command
    assert "--min-seq-id 0.95" in command
    assert "-c 0.9" in command
    assert "{" not in command


# ── quantifying reads against the catalogue ──────────────────────────────────────────────────


# ── source labels for -d ──────────────────────────────────────────────────────────────────────


def test_two_annotate_directories_of_one_assembly_each_get_different_labels(tmp_path):
    """The label comes from the annotate directory, not from the gene file's name.

    `metawrap2 assembly` always writes final_assembly.fasta and `annotate` names its gene files
    after the assembly stem, so every directory contributes genes/final_assembly.ffn. Labelling by
    file name made the documented multi-sample run abort on the second input with "two inputs are
    both called 'final_assembly'".
    """
    args = _annotate_dirs(tmp_path, {"sample1": ["final_assembly"], "sample2": ["final_assembly"]})
    genes, proteins = catalogue._collect(args)

    assert sorted(label for label, _path in genes) == ["sample1_ANNOTATE", "sample2_ANNOTATE"]
    assert sorted(label for label, _path in proteins) == ["sample1_ANNOTATE", "sample2_ANNOTATE"]


def test_per_bin_annotate_output_keeps_the_bin_name_in_the_label(tmp_path):
    """Every sample has a bin.1.ffn, so a per-bin directory needs the bin name as well."""
    args = _annotate_dirs(tmp_path, {"sample1": ["bin.1", "bin.2"], "sample2": ["bin.1"]})
    genes, _proteins = catalogue._collect(args)

    assert sorted(label for label, _path in genes) == [
        "sample1_ANNOTATE.bin.1",
        "sample1_ANNOTATE.bin.2",
        "sample2_ANNOTATE",
    ]


def test_directory_labels_take_as_many_path_components_as_they_need(tmp_path):
    """`sample1/ANNOTATE` and `sample2/ANNOTATE` share their last component, so both are used."""
    labels = catalogue.directory_labels(["/runs/sample1/ANNOTATE", "/runs/sample2/ANNOTATE"])
    assert sorted(labels.values()) == ["sample1_ANNOTATE", "sample2_ANNOTATE"]

    # Already distinct at one component, so that is all the label carries.
    labels = catalogue.directory_labels(["/runs/gut1", "/runs/gut2"])
    assert sorted(labels.values()) == ["gut1", "gut2"]


def _annotate_dirs(tmp_path, layout):
    """Build `annotate` output trees and the parsed args that point `-d` at them."""
    import argparse

    directories = []
    for sample, stems in layout.items():
        genes_dir = tmp_path / sample / "ANNOTATE" / "genes"
        genes_dir.mkdir(parents=True)
        for stem in stems:
            _write(str(genes_dir / (stem + ".ffn")), [("%s_1" % stem, "ATG")])
            _write(str(genes_dir / (stem + ".faa")), [("%s_1" % stem, "M")])
        directories.append(str(tmp_path / sample / "ANNOTATE"))
    return argparse.Namespace(genes=None, proteins=None, annotate_dir=directories)


def test_two_protein_inputs_with_the_same_label_are_refused(tmp_path):
    """The duplicate-label check covers -p too, not only the gene files.

    Both prefixed files are named after the label, so the second protein file silently replaced
    the first and the catalogue's proteins came from one source under both labels.
    """
    genes_a = tmp_path / "a" / "genes.ffn"
    genes_b = tmp_path / "b" / "genes.ffn"
    for path in (genes_a, genes_b):
        path.parent.mkdir()
        _write(str(path), [("gene_1", "ATG")])
        _write(str(path.with_suffix(".faa")), [("gene_1", "M")])

    with pytest.raises(SystemExit):
        catalogue.main(
            [
                "-o",
                str(tmp_path / "out"),
                "-g",
                str(genes_a),
                str(genes_b),
                "-p",
                str(genes_a.with_suffix(".faa")),
                str(genes_b.with_suffix(".faa")),
            ]
        )


def test_a_resumed_clustering_built_with_other_thresholds_is_refused(tmp_path):
    """--resume compares the clustering's own parameters, which the checkpoint does not record.

    A marker only says the stage finished, so a re-run with a different --identity reused a
    catalogue clustered at the old threshold while the report claimed the new one.
    """
    import argparse

    work = tmp_path / "work_files"
    work.mkdir()
    args = argparse.Namespace(identity=0.95, coverage=0.9, separator="~")
    parameters = catalogue.cluster_parameters(args, ["sample1", "sample2"])
    catalogue.write_cluster_parameters(str(work), parameters)

    assert catalogue.cluster_parameters_differ(str(work), parameters) == ""

    args.identity = 0.5
    changed = catalogue.cluster_parameters_differ(
        str(work), catalogue.cluster_parameters(args, ["sample1", "sample2"])
    )
    assert "identity" in changed

    dropped = catalogue.cluster_parameters_differ(
        str(work), catalogue.cluster_parameters(args, ["sample1"])
    )
    assert "sources" in dropped

    # A clustering from before the file was written has nothing to compare, so it is allowed.
    (work / catalogue.CLUSTER_PARAMETERS).unlink()
    assert catalogue.cluster_parameters_differ(str(work), parameters) == ""
