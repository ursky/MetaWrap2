import os

import pytest

from metawrap2.io import reads


def _write_fastq(path, name):
    with open(path, "w") as fh:
        fh.write(f"@{name}\nACGT\n+\nIIII\n")


def test_paired_ok(tmp_path):
    r1 = tmp_path / "s_1.fastq"
    r2 = tmp_path / "s_2.fastq"
    _write_fastq(r1, "read1/1")
    _write_fastq(r2, "read1/2")
    rs = reads.classify([str(r1), str(r2)])
    assert rs.layout == "paired"
    assert rs.r1 == str(r1) and rs.r2 == str(r2)

    assert reads.classify([str(r1)], interleaved=True).layout == "interleaved"


def test_two_read_sets_with_the_same_sample_name_are_refused(tmp_path):
    """bcl2fastq's default chunking makes two files one sample name, and one set was dropped.

    Every module names a sample's BAM after the sample and treats an existing BAM as a finished
    artefact, so the second chunk was never aligned and the log read like a --resume skip. The
    cohort entry point already refused a repeat; the check belongs where the names are derived.
    """
    paths = []
    for chunk in ("001", "002"):
        for mate in ("R1", "R2"):
            path = tmp_path / ("s_%s_%s.fastq" % (mate, chunk))
            _write_fastq(path, "read/%s" % mate)
            paths.append(str(path))
    assert reads.sample_name(paths[0]) == reads.sample_name(paths[2]) == "s"
    with pytest.raises(ValueError) as excinfo:
        reads.collect_pairs(paths)
    message = str(excinfo.value)
    assert "both called 's'" in message
    # Both colliding paths are named, so the user can see which two files to rename.
    assert "s_R1_001.fastq" in message and "s_R1_002.fastq" in message


def test_two_single_end_files_with_the_same_sample_name_are_refused(tmp_path):
    first = tmp_path / "a" / "s_1.fastq"
    second = tmp_path / "b" / "s_1.fastq"
    for path in (first, second):
        path.parent.mkdir()
        _write_fastq(path, "read")
    with pytest.raises(ValueError, match="both called 's'"):
        reads.collect_singles([str(first), str(second)])


def test_distinct_sample_names_are_still_accepted(tmp_path):
    for name in ("x_1.fastq", "x_2.fastq", "y_1.fastq", "y_2.fastq"):
        _write_fastq(tmp_path / name, "read")
    pairs = reads.collect_pairs([str(tmp_path / n) for n in sorted(os.listdir(tmp_path))])
    assert [name for name, _r1, _r2 in pairs] == ["x", "y"]
