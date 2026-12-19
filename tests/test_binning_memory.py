"""Tests for the binning step's memory estimate and the preflight that acts on it.

The step's peak is set by SemiBin2 below five samples, where it builds a dense contigs x contigs
depth matrix per sample (up to three at once), and otherwise by the observed figures in
binning.py's MEMORY ESTIMATE block. The sort buffer is capped (modules/_common).
"""

import gzip
import os

import pytest
from _banner import unbanner

from metawrap2 import limits
from metawrap2.modules import binning

GIB = 1024**3
DEEP = {"samples": 1, "semibin2_contigs": 311_234, "assembly_bp": 1_235_496_870}
SERIES = {"samples": 3, "semibin2_contigs": 92_227, "assembly_bp": 523_821_259}
COHORT = {"samples": 10, "semibin2_contigs": 80_957, "assembly_bp": 434_097_783}
DEFAULT = ("metabat2", "semibin2")
DEEP_PRESET = ("metabat2", "semibin2", "comebin")


def test_semibin2_holds_up_to_three_dense_matrices_below_five_samples():
    n = 10_000
    one = n * n * 4
    assert binning.semibin2_dense_bytes(n, 1) == one
    assert binning.semibin2_dense_bytes(n, 2) == 2 * one
    assert binning.semibin2_dense_bytes(n, 3) == 3 * one
    assert binning.semibin2_dense_bytes(n, 4) == 3 * one
    # From five BAMs SemiBin2 uses abundance features and builds no dense matrix.
    assert binning.semibin2_dense_bytes(n, 5) == 0
    assert binning.semibin2_dense_bytes(0, 1) == 0


@pytest.mark.parametrize(
    "inputs, binners, measured_gib",
    [
        (DEEP, DEFAULT, 365.6),
        (DEEP, DEEP_PRESET, 369.0),
        (SERIES, DEFAULT, 97.3),
        (SERIES, DEEP_PRESET, 102.0),
        (COHORT, DEFAULT, 26.4),
    ],
)
def test_the_estimate_covers_the_measured_peaks_it_was_fitted_to(inputs, binners, measured_gib):
    memory = binning.estimate_binning_memory(binners=binners, **inputs)
    assert memory.conservative_bytes >= measured_gib * GIB
    # Conservative, not wildly so: within 10% of the measurement.
    assert memory.conservative_bytes <= measured_gib * GIB * 1.1
    # The firm part never exceeds what was measured.
    assert memory.firm_bytes <= measured_gib * GIB


def test_semibin2_matrices_do_not_depend_on_read_depth():
    shallow = binning.estimate_binning_memory(binners=DEFAULT, **SERIES, largest_sample_reads=10**6)
    deep = binning.estimate_binning_memory(binners=DEFAULT, **SERIES, largest_sample_reads=10**9)
    assert shallow.firm["SemiBin2 depth matrices"] == deep.firm["SemiBin2 depth matrices"]


def test_the_sort_holds_the_smaller_of_its_buffer_and_the_sample():
    buffer = 8 * 2048 * 1024**2
    kwargs = {"binners": ("metabat2",), "samples": 1, "semibin2_contigs": 0, "assembly_bp": 10**8}
    small = binning.estimate_binning_memory(
        aligner="minimap2",
        sort_buffer_bytes=buffer,
        largest_sample_reads=10**6,
        read_record_bytes=330,
        **kwargs,
    )
    assert small.firm["alignment sort"] == 10**6 * (330 + binning.SORT_RECORD_EXTRA_BYTES)
    large = binning.estimate_binning_memory(
        aligner="minimap2",
        sort_buffer_bytes=buffer,
        largest_sample_reads=10**9,
        read_record_bytes=330,
        **kwargs,
    )
    assert large.firm["alignment sort"] == int(buffer * binning.SORT_RSS_FACTOR)
    # Nothing aligned (--depth or --bams): no alignment stage.
    none = binning.estimate_binning_memory(aligner=None, sort_buffer_bytes=buffer, **kwargs)
    assert "alignment sort" not in none.firm


def test_observed_figures_shrink_for_a_small_assembly_to_a_floor():
    tiny = binning.estimate_binning_memory(
        binners=DEEP_PRESET, samples=6, semibin2_contigs=100, assembly_bp=10**6
    )
    assert tiny.conservative["SemiBin2"] == int(binning.OBSERVED_FLOOR_GIB * GIB)
    assert tiny.conservative["COMEBin"] == int(binning.OBSERVED_FLOOR_GIB * GIB)


# ── limits.memory_preflight ──────────────────────────────────────────────────────────────────


def test_a_firm_estimate_over_the_budget_is_refused_unless_overridden():
    report = limits.memory_preflight("binning", 100 * GIB, 110 * GIB, 64 * GIB, 128 * GIB)
    assert not report.ok and "Not starting binning" in report.message
    forced = limits.memory_preflight(
        "binning", 100 * GIB, 110 * GIB, 64 * GIB, 128 * GIB, override=True, override_flag="--x"
    )
    assert forced.ok and forced.warn and "--x was given" in forced.message


def test_the_machine_is_the_limit_when_it_is_smaller_than_the_budget():
    report = limits.memory_preflight("binning", 40 * GIB, 40 * GIB, 64 * GIB, 32 * GIB)
    assert not report.ok and "this machine's memory" in report.message


def test_only_the_observed_part_over_the_budget_warns():
    report = limits.memory_preflight("binning", 10 * GIB, 30 * GIB, 16 * GIB, 64 * GIB)
    assert report.ok and report.warn and "may fit" in report.message


def test_memory_held_by_others_warns_and_a_fit_is_informational():
    busy = limits.memory_preflight("binning", 1 * GIB, 8 * GIB, 16 * GIB, 64 * GIB, 4 * GIB)
    assert busy.ok and busy.warn and "free on this machine" in busy.message
    fits = limits.memory_preflight("binning", 1 * GIB, 8 * GIB, 16 * GIB, 64 * GIB, 32 * GIB)
    assert fits.ok and not fits.warn


# ── read counts ──────────────────────────────────────────────────────────────────────────────


_BASES = bytes.maketrans(bytes(range(256)), b"ACGT" * 64)
_QUALS = bytes.maketrans(bytes(range(256)), b"FFF:,#" * 42 + b"FFFF")


def _fastq(path, reads, opener=open, **kw):
    # Random bases and qualities, so gzip compresses about as much as it does real reads.
    with opener(path, "wb", **kw) as fh:
        for i in range(reads):
            seq = os.urandom(150).translate(_BASES)
            qual = os.urandom(150).translate(_QUALS)
            fh.write(b"@read.%d\n%s\n+\n%s\n" % (i, seq, qual))


def test_a_small_read_file_is_counted_exactly(tmp_path):
    path = str(tmp_path / "r_1.fastq")
    _fastq(path, 1000)
    reads, record = limits.estimate_fastq_reads(path)
    assert reads == 1000
    assert 300 < record < 330


def test_a_large_gzipped_file_is_estimated_from_a_sample(tmp_path):
    path = str(tmp_path / "r_1.fastq.gz")
    _fastq(path, 20_000, opener=gzip.open, compresslevel=1)
    reads, _record = limits.estimate_fastq_reads(path, sample_bytes=1024 * 1024)
    assert 0.95 * 20_000 <= reads <= 1.05 * 20_000


def test_a_multi_member_gzip_file_is_followed_past_its_first_member(tmp_path):
    # bgzip writes many concatenated members; stopping at the first would undercount.
    path = str(tmp_path / "r_1.fastq.gz")
    for _ in range(3):
        part = str(tmp_path / "part.fastq")
        _fastq(part, 100)
        with open(part, "rb") as src, open(path, "ab") as out:
            out.write(gzip.compress(src.read()))
    assert limits.estimate_fastq_reads(path)[0] == 300


def test_an_unreadable_read_file_counts_as_none(tmp_path):
    assert limits.estimate_fastq_reads(str(tmp_path / "missing.fastq")) == (0, 0.0)


# ── check_memory in the module ───────────────────────────────────────────────────────────────


def _assembly(path, short=12_000, long=5_000, labels=("",)):
    with open(path, "w") as fh:
        for label in labels:
            prefix = label + "~" if label else ""
            fh.writelines(">%sshort_%d\n%s\n" % (prefix, i, "A" * 1000) for i in range(short))
            fh.writelines(
                ">%slong_%d\n%s\n%s\n" % (prefix, i, "C" * 1000, "G" * 1000) for i in range(long)
            )


def _args(tmp_path, *extra, bams=1):
    asm = str(tmp_path / "asm.fa")
    if not os.path.exists(asm):
        _assembly(asm)
    bam_dir = tmp_path / "bams"
    bam_dir.mkdir(exist_ok=True)
    for i in range(bams):
        (bam_dir / ("s%d.bam" % i)).write_text("")
    args = binning._parse_args(
        ["-a", asm, "-o", str(tmp_path / "out"), "--semibin2", "--bams", str(bam_dir)] + list(extra)
    )
    args.threads, args.memory = 4, 1
    supplied = sorted(str(p) for p in bam_dir.iterdir())
    return args, supplied


@pytest.fixture
def machine(monkeypatch):
    monkeypatch.setattr(limits, "machine_memory_bytes", lambda: 64 * GIB)
    monkeypatch.setattr(limits, "available_memory_bytes", lambda: None)


def test_semibin2_that_cannot_fit_is_refused_with_a_way_out(tmp_path, machine, capsys):
    # 17,000 contigs of >= 1 kb in one sample: one 1.08 GiB matrix against a 1 GB budget.
    args, supplied = _args(tmp_path)
    with pytest.raises(SystemExit):
        binning.check_memory(args, supplied)
    out = unbanner(capsys.readouterr().out + capsys.readouterr().err)
    assert "Not starting binning" in out
    assert "SemiBin2 bins 17000 contig(s) over 1 sample(s)" in out
    assert "-l 1500 leaves 5000 contig(s), which fits" in out
    assert "--skip-memory-check" in out


def test_the_override_flag_turns_the_refusal_into_a_warning(tmp_path, machine, capsys):
    args, supplied = _args(tmp_path, "--skip-memory-check")
    report = binning.check_memory(args, supplied)
    assert report is not None and report.ok and report.warn
    assert "Starting anyway because --skip-memory-check" in unbanner(capsys.readouterr().out)


def test_five_samples_build_no_dense_matrix_and_are_not_refused(tmp_path, machine):
    args, supplied = _args(tmp_path, bams=5)
    report = binning.check_memory(args, supplied)
    assert report is not None and report.ok


def test_a_higher_min_length_is_what_the_estimate_counts(tmp_path, machine):
    args, supplied = _args(tmp_path, "-l", "1500")
    report = binning.check_memory(args, supplied)
    assert report is not None and report.ok


def test_binsplit_counts_the_largest_sample_not_the_catalogue(tmp_path, machine):
    asm = str(tmp_path / "asm.fa")
    # Two samples of 9,000 contigs: 18,000 in the catalogue, which would not fit as one matrix,
    # and 9,000 per sample, which does (multi_easy_bin bins each sample separately).
    _assembly(asm, short=6_000, long=3_000, labels=("a", "b"))
    args, supplied = _args(tmp_path, "--binsplit", "~", bams=2)
    report = binning.check_memory(args, supplied)
    assert report is not None and report.ok


def test_a_dry_run_reports_and_never_refuses(tmp_path, machine, monkeypatch):
    monkeypatch.setattr(binning, "dry_run", lambda: True)
    args, supplied = _args(tmp_path)
    report = binning.check_memory(args, supplied)
    assert report is not None and report.ok and report.warn
