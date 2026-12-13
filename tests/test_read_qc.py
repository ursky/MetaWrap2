import gzip
import os
import shlex

from metawrap2.modules import read_qc


def _write_read(path):
    with open(path, "w") as fh:
        fh.write("@r\nACGT\n+\nIIII\n")


def _fake_trimmer(tmp_path, monkeypatch, calls):
    """Fake trimmer: record the command and write its expected outputs."""

    def fake_run(cmd, env=None, tool=None, **kwargs):
        calls.append(cmd)
        parts = shlex.split(cmd)
        if tool == "fastp":
            for flag in ("-o", "-O"):
                if flag in parts:
                    _write_read(parts[parts.index(flag) + 1])
        else:
            outdir = parts[parts.index("-o") + 1]
            for i, path in enumerate(parts[-2:]):
                stem = read_qc._trim_stem(path)
                _write_read(os.path.join(outdir, "%s_val_%d.fq" % (stem, i + 1)))

    monkeypatch.setattr(read_qc, "run", fake_run)
    monkeypatch.setattr(read_qc, "env_for", lambda module, settings: None)


def test_fastp_writes_straight_to_the_final_names(tmp_path, monkeypatch):
    """fastp writes to the given output paths, so no rename is attempted."""
    from metawrap2 import limits

    monkeypatch.setattr(limits, "machine_cores", lambda: 64)  # -t 32 must not be clamped first
    calls = []
    _fake_trimmer(tmp_path, monkeypatch, calls)
    r1 = tmp_path / "s_1.fastq"
    r2 = tmp_path / "s_2.fastq"
    r1.write_text("@r\nACGT\n+\nIIII\n")
    r2.write_text("@r\nTGCA\n+\nIIII\n")
    out = tmp_path / "qc"

    rc = read_qc.main(
        [
            "-1",
            str(r1),
            "-2",
            str(r2),
            "-o",
            str(out),
            "-t",
            "32",
            "--trimmer",
            "fastp",
            "--skip-bmtagger",
            "--skip-pre-qc-report",
            "--skip-post-qc-report",
        ]
    )
    assert rc == 0
    (cmd,) = calls
    assert cmd.startswith("fastp ")
    # Capped at fastp's useful thread ceiling instead of all 32 threads.
    assert "-w %d" % read_qc.FASTP_MAX_THREADS in cmd
    assert str(out / "trimmed_1.fastq") in cmd
    assert (out / "final_pure_reads_1.fastq").is_file()
    assert (out / "final_pure_reads_2.fastq").is_file()


def test_trim_galore_output_is_renamed_from_its_own_convention(tmp_path, monkeypatch):
    """The non-default branch still works: _val_1.fq is moved onto trimmed_1.fastq.

    Asked for explicitly, since fastp holds the default slot now.
    """
    from metawrap2 import limits

    monkeypatch.setattr(limits, "machine_cores", lambda: 64)  # -t 32 must not be clamped first
    calls = []
    _fake_trimmer(tmp_path, monkeypatch, calls)
    r1 = tmp_path / "s_1.fastq"
    r2 = tmp_path / "s_2.fastq"
    r1.write_text("@r\nACGT\n+\nIIII\n")
    r2.write_text("@r\nTGCA\n+\nIIII\n")
    out = tmp_path / "qc"

    rc = read_qc.main(
        [
            "-1",
            str(r1),
            "-2",
            str(r2),
            "-o",
            str(out),
            "-t",
            "32",
            "--skip-bmtagger",
            "--skip-pre-qc-report",
            "--skip-post-qc-report",
            "--trimmer",
            "trim-galore",
        ]
    )
    assert rc == 0
    (cmd,) = calls
    assert cmd.startswith("trim_galore ")
    # Capped at 4, where the underlying cutadapt stops scaling.
    assert "-j %d" % read_qc.TRIM_GALORE_MAX_THREADS in cmd
    assert (out / "final_pure_reads_1.fastq").is_file()


def test_a_bzip2_input_is_unpacked_before_the_trimmer_sees_it(tmp_path):
    """The module advertises .bz2 and check_fastq accepts it, but no trimmer reads bzip2.

    Only .gz used to be unpacked, so a .bz2 pair reached fastp untouched and failed inside it.
    """
    import bz2

    src = tmp_path / "s_1.fastq.bz2"
    with bz2.open(src, "wt") as fh:
        fh.write("@r\nACGT\n+\nIIII\n")
    out = tmp_path / "qc"
    out.mkdir()
    plain = read_qc._decompress(str(src), str(out))
    assert plain == str(out / "s_1.fastq")
    with open(plain) as fh:
        assert fh.read() == "@r\nACGT\n+\nIIII\n"


def test_an_uncompressed_input_is_left_where_it_is(tmp_path):
    src = tmp_path / "s_1.fastq"
    _write_read(src)
    assert read_qc._decompress(str(src), str(tmp_path / "qc")) == str(src)


def test_the_trim_galore_stem_drops_the_whole_compression_suffix(tmp_path):
    """Trim Galore names its output from the stem, and a left-over .fastq would not match."""
    assert read_qc._trim_stem("x_1.fastq.bz2") == "x_1"
    assert read_qc._trim_stem("x_1.fq.bz2") == "x_1"
    assert read_qc._trim_stem("x_1.fastq.gz") == "x_1"
    assert read_qc._trim_stem("x_1.fastq") == "x_1"


def test_the_sample_name_is_the_one_every_other_module_uses(tmp_path):
    """_R1/_R2 is advertised in this module's own help, and gave "s_R1.fastq" as the sample.

    The name reaches the bmtagger list, the .clean.fastq intermediates and the de-interleaved
    mates, so a private helper here meant downstream tooling and the user's own scripts saw
    "s_R1.fastq" where every other module sees "s".
    """
    from metawrap2.io import reads as _reads

    assert _reads.sample_name("s_R1.fastq.gz") == "s"
    assert _reads.sample_name("s_R1_001.fastq.gz") == "s"
    assert _reads.sample_name("s.fastq.gz") == "s"
    assert _reads.sample_name("s_1.fastq.gz") == "s"
    assert not hasattr(read_qc, "_sample_name"), "the private helper is gone"


def test_an_interleaved_gz_input_names_its_mates_after_the_sample(tmp_path, monkeypatch):
    from metawrap2 import limits

    monkeypatch.setattr(limits, "machine_cores", lambda: 64)
    calls = []
    _fake_trimmer(tmp_path, monkeypatch, calls)
    src = tmp_path / "s.fastq.gz"
    with gzip.open(src, "wt") as fh:
        fh.write("@r/1\nACGT\n+\nIIII\n@r/2\nTGCA\n+\nIIII\n")
    out = tmp_path / "qc"
    rc = read_qc.main(
        [
            "-1",
            str(src),
            "-o",
            str(out),
            "--interleaved",
            "--trimmer",
            "fastp",
            "--skip-bmtagger",
            "--skip-pre-qc-report",
            "--skip-post-qc-report",
        ]
    )
    assert rc == 0
    # The mates are intermediates and are deleted, so the run log is where their names survive.
    # "s", not "s.fastq": the compression suffix is not part of the sample name.
    log = (out / "metawrap2.log").read_text()
    assert "s_deinterleaved_1.fastq" in log
    assert "s.fastq_deinterleaved" not in log
