"""metawrap2.intersect_bins, on the cases that defeated upstream Binning_refiner and on its output.

Binning_refiner composed a "<folder>__<bin>__<contig>" id to carry the three names through one fasta, so a
contig whose own name contains "__" used to be read back wrong, and the "every input set agrees"
test used to count bin memberships instead of bin sets. Neither failure says anything: the
refined bin is written with contigs missing, or with contigs only one binner claimed.
"""

from __future__ import annotations

import os

import pytest

from metawrap2 import intersect_bins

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
    argv = []
    for folder in folders:
        argv += ["-i", folder]
    argv += ["-o", "refined", "-ms", str(min_size)]
    monkeypatch.chdir(tmp_path)
    intersect_bins.main(argv)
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


# --- the output matches the vendored Binning_refiner of 2.1.12 --------------------------------

#: SHA-256 of every file Binning_refiner 2.1.12 wrote for the case below, run with LC_ALL=C.
#: The names sort differently by locale ("b-2", "b.3", "b_1"; "c-4", "c_3"), and the sequences
#: are wrapped at 70 in the input and 60 in the output.
_VENDORED_2_1_12_OUTPUT = {
    "GoogleVis_Sankey_0.0Mbp.csv": "81fcbb582d5901bebbf40cc5dbef1443f73f3b1c553152b32b5062f4789afc2c",
    "Refined/Refined_1.fasta": "445eaf87aeae3ecc5e0dc7be57e6803f49715b87799984afcfe52340b35e71cb",
    "Refined/Refined_2.fasta": "50f49c84cd33547c0e07701db3b8672690c2697da710bf2fe8dd01391d502a58",
    "Refined/Refined_3.fasta": "70701b9e0a43386560c546365a84192fdae922e91722285eac11f85a8e2ef52e",
    "Refined/Refined_4.fasta": "ebc04133bd170e100a6d68bc7f5bde6c854fb9d159ea176960be979e87bd98cb",
    "Refined/Refined_5.fasta": "0a9a3609be4c8694d46b713d2d8a8986eefb0abb64093c01bd2f38f6090a8a46",
    "Refined_bins_contigs.txt": "2fe9441b48f531ba81be7f61ea424967463bb4908c536614adc1a74913f78bc5",
    "Refined_bins_sources_and_length.txt": (
        "3196ab658d3d716d4b8f3bec3624644ec7603180465f06b71b704ab5f1716a23"
    ),
}


def _seq(i, n):
    return ("ACGTTGCA" * ((n // 8) + 1))[i % 7 : i % 7 + n]


def test_output_is_byte_identical_to_the_vendored_refiner(tmp_path, monkeypatch):
    import hashlib

    sets = {
        "binsA": {"bin.1": ["c1", "c2", "c_3", "c-4"], "bin.2": ["c5", "c6", "NODE_7", "ctg__8"],
                  "bin.10": ["c9", "c10"]},
        "binsB": {"b_1": ["c1", "c2", "c_3", "c-4", "c5"], "b-2": ["c6", "NODE_7", "ctg__8", "c9"],
                  "b.3": ["c10"]},
        "binsC": {"x": ["c1", "c2", "c_3", "c-4", "c5", "c6"], "y": ["NODE_7", "ctg__8", "c9", "c10"]},
    }  # fmt: skip
    order = ["c1", "c2", "c_3", "c-4", "c5", "c6", "NODE_7", "ctg__8", "c9", "c10"]
    lengths = {c: 130 + 17 * i for i, c in enumerate(order)}
    for folder, bins in sets.items():
        (tmp_path / folder).mkdir()
        for name, contigs in bins.items():
            with open(tmp_path / folder / (name + ".fa"), "w") as fh:
                for i, contig in enumerate(contigs):
                    seq = _seq(i, lengths[contig])
                    fh.write(">%s some description\n" % contig)
                    fh.writelines(seq[j : j + 70] + "\n" for j in range(0, len(seq), 70))
    monkeypatch.chdir(tmp_path)
    intersect_bins.main(["-1", "binsA", "-2", "binsB", "-3", "binsC", "-o", "out", "-ms", "200"])
    written = {}
    for root, _dirs, files in os.walk(tmp_path / "out"):
        for name in files:
            path = os.path.join(root, name)
            with open(path, "rb") as fh:
                written[os.path.relpath(path, tmp_path / "out")] = hashlib.sha256(
                    fh.read()
                ).hexdigest()
    assert written == _VENDORED_2_1_12_OUTPUT


def test_fewer_than_two_sets_or_an_empty_set_fails(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _bin_set(tmp_path, "binsA", {"bin_001": ["a"]})
    (tmp_path / "binsB").mkdir()
    with pytest.raises(SystemExit) as one:
        intersect_bins.main(["-i", "binsA", "-o", "out"])
    assert one.value.code
    with pytest.raises(SystemExit) as empty:
        intersect_bins.main(["-i", "binsA", "-i", "binsB", "-o", "out"])
    assert "No input bins found in the binsB folder" in str(empty.value.code)
