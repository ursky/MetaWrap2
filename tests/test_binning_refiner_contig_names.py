"""The vendored Binning_refiner, run on contig names and bin sets that used to defeat it.

It composes a "<folder>__<bin>__<contig>" id to carry the three names through one fasta, so a
contig whose own name contains "__" used to be read back wrong, and the "every input set agrees"
test used to count bin memberships instead of bin sets. Neither failure says anything: the
refined bin is written with contigs missing, or with contigs only one binner claimed.
"""

from __future__ import annotations

import os
import runpy
import sys
import time

import pytest

#: Long enough that a two-contig refined bin clears the -ms floor used below.
CONTIG = "ACGT" * 50


def _bin_set(root, name, bins):
    directory = root / name
    directory.mkdir()
    for bin_name, contigs in bins.items():
        with open(directory / ("%s.fa" % bin_name), "w") as fh:
            fh.writelines(">%s\n%s\n" % (contig, CONTIG) for contig in contigs)
    return name


def _refine(tmp_path, monkeypatch, folders, min_size=100):
    """Run the refiner in process over *folders*, returning ``{refined bin: [contig, ...]}``."""
    argv = ["binning_refiner"]
    for folder in folders:
        argv += ["-i", folder]
    argv += ["-o", "refined", "-ms", str(min_size)]
    monkeypatch.setattr(time, "sleep", lambda _seconds: None)
    monkeypatch.setattr(sys, "argv", argv)
    monkeypatch.chdir(tmp_path)
    runpy.run_module("metawrap2.vendor.binning_refiner", run_name="__main__")
    produced = tmp_path / "refined" / "Refined"
    bins = {}
    for name in sorted(os.listdir(produced)):
        with open(produced / name) as fh:
            bins[name] = [line[1:].strip() for line in fh if line.startswith(">")]
    return bins


def test_a_contig_name_containing_the_separator_survives_refinement(tmp_path, monkeypatch):
    names = ["NZ_CP012345.1__plasmid", "ctg__1", "ctg__2", "NODE_1"]
    folders = [
        _bin_set(tmp_path, "binsA", {"bin_001": names}),
        _bin_set(tmp_path, "binsB", {"bin_001": names}),
    ]
    bins = _refine(tmp_path, monkeypatch, folders)
    assert list(bins) == ["Refined_1.fasta"]
    assert sorted(bins["Refined_1.fasta"]) == sorted(names)


def test_two_bins_of_one_set_do_not_stand_in_for_the_other_set(tmp_path, monkeypatch):
    """binsA splits its contigs over two bins; only the contigs binsB also claims survive.

    c1 is in two binsA bins and in no binsB bin, which used to count as two sets agreeing.
    """
    folders = [
        _bin_set(tmp_path, "binsA", {"bin_001": ["c1", "c3"], "bin_002": ["c1", "c2", "c3", "c4"]}),
        _bin_set(tmp_path, "binsB", {"bin_001": ["c3", "c4"]}),
    ]
    bins = _refine(tmp_path, monkeypatch, folders)
    kept = sorted(contig for contigs in bins.values() for contig in contigs)
    assert kept == ["c3", "c4"], "c1 and c2 are in no binsB bin"
    # c3 is in two binsA bins, so the first in name order speaks for binsA and the contig is
    # written once.
    assert all(len(set(contigs)) == len(contigs) for contigs in bins.values())


@pytest.mark.parametrize("ambiguous", [True, False])
def test_each_refined_bin_row_has_one_source_per_bin_set(tmp_path, monkeypatch, ambiguous):
    """The sources column holds exactly one bin per set, which is what the export loop splits on."""
    first = {"bin_001": ["c1", "c2"]}
    if ambiguous:
        first = {"bin_001": ["c1"], "bin_002": ["c1", "c2"]}
    folders = [
        _bin_set(tmp_path, "binsA", first),
        _bin_set(tmp_path, "binsB", {"bin_001": ["c1", "c2"]}),
    ]
    bins = _refine(tmp_path, monkeypatch, folders)
    sources = tmp_path / "refined" / "Refined_bins_sources_and_length.txt"
    with open(sources) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    assert rows and all(len(row) == 2 + len(folders) for row in rows)
    assert sorted(contig for contigs in bins.values() for contig in contigs) == ["c1", "c2"]
