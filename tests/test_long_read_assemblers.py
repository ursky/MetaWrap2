"""metaMDBG and myloasm beside metaFlye, and the complete circular bin tier.

The assembler outputs below are synthetic but keep each tool's real layout, taken from metaFlye
2.9.7, metaMDBG 1.4 and myloasm 0.7.1 run on simulated reads from two circular genomes:

* metaFlye: ``assembly.fasta`` with bare headers, circularity in ``assembly_info.txt``;
* metaMDBG: ``contigs.fasta.gz`` with ``length=``, ``coverage=`` and ``circular=`` fields, and a
  GFA built afterwards by ``metaMDBG gfa`` from ``tmp/pass_k<k>/``;
* myloasm: ``assembly_primary.fa`` with the call packed into the first word, and
  ``final_contig_graph.gfa``.

Tested: the flag each assembler gets per platform, the platforms refused, the renaming into
``final_assembly.fasta``, the circularity table, the kept graphs, and the tier rule.
"""

from __future__ import annotations

import gzip
import os
import shlex
from typing import List, Optional, Tuple

import pytest

from metawrap2 import circular as C
from metawrap2 import longreads as lr
from metawrap2 import magtable as M
from metawrap2.commands import check
from metawrap2.config import (
    OPTIONAL_ENV_OWNERS,
    OPTIONAL_ENV_TOOLS,
    OPTIONAL_ENVS,
    resolve_env_name,
)
from metawrap2.modules import assembly

SEQ_A = "ACGT" * 750  # 3,000 bp
SEQ_B = "AACCGGTT" * 250  # 2,000 bp
SEQ_SHORT = "ACGT" * 100  # 400 bp, under the 1 kb filter

FLYE_FASTA = ">contig_1\n%s\n>contig_2\n%s\n>contig_3\n%s\n" % (SEQ_B, SEQ_A, SEQ_SHORT)
FLYE_INFO = (
    "#seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\talt_group\tgraph_path\n"
    "contig_2\t3000\t42\tY\tN\t1\t*\t2\n"
    "contig_1\t2000\t26\tN\tN\t1\t*\t1\n"
    "contig_3\t400\t3\tN\tN\t1\t*\t3\n"
)
METAMDBG_FASTA = (
    ">ctg0 length=3000 coverage=41.87 circular=yes\n%s\n"
    ">ctg1 length=2000 coverage=25.85 circular=no\n%s\n"
    ">ctg2 length=400 coverage=2.00 circular=no\n%s\n" % (SEQ_A, SEQ_B, SEQ_SHORT)
)
MYLOASM_FASTA = (
    ">u253ctg_len-3000_circular-yes_depth-33-33-33_duplicated-no mult=1.00\n%s\n"
    ">u644ctg_len-2000_circular-possibly_depth-4-4-4_duplicated-no mult=1.00\n%s\n"
    ">u7ctg_len-400_circular-no_depth-2-2-2_duplicated-no mult=1.00\n%s\n"
    % (SEQ_A, SEQ_B, SEQ_SHORT)
)
GFA = "H\tVN:Z:1.0\nS\tu253ctg\t*\tLN:i:3000\n"


# ── platform flags ───────────────────────────────────────────────────────────────────────────


@pytest.mark.parametrize(
    "assembler, read_type, flag",
    [
        ("metaflye", "ont", "--nano-raw"),
        ("metaflye", "ont-hq", "--nano-hq"),
        ("metaflye", "pacbio", "--pacbio-raw"),
        ("metaflye", "pacbio-hifi", "--pacbio-hifi"),
        ("metamdbg", "ont-hq", "--in-ont"),
        ("metamdbg", "pacbio-hifi", "--in-hifi"),
        ("myloasm", "ont-hq", "--nano-r10"),
        ("myloasm", "pacbio-hifi", "--hifi"),
    ],
)
def test_each_platform_gets_the_assemblers_own_flag(assembler, read_type, flag):
    assert lr.assembler_flag(assembler, read_type) == flag


@pytest.mark.parametrize("assembler", ["metamdbg", "myloasm"])
@pytest.mark.parametrize("read_type", ["ont", "pacbio"])
def test_r9_nanopore_and_pacbio_clr_are_refused_by_metamdbg_and_myloasm(assembler, read_type):
    """Both tools document HiFi and R10.4+ nanopore only; neither has a mode for the others."""
    with pytest.raises(lr.UnsupportedPlatform) as raised:
        lr.assembler_flag(assembler, read_type)
    message = str(raised.value)
    assert "--read-type %s" % read_type in message
    assert "ont-hq and pacbio-hifi" in message
    assert "--long-read-assembler metaflye" in message


def test_command_lines_for_each_assembler():
    reads = ["a.fq.gz", "b.fq.gz"]
    cmd = assembly.long_read_command("metamdbg", "pacbio-hifi", reads, "out/metamdbg", 8)
    assert shlex.split(cmd) == [
        "metaMDBG",
        "asm",
        "--in-hifi",
        "a.fq.gz",
        "b.fq.gz",
        "--out-dir",
        "out/metamdbg",
        "--threads",
        "8",
    ]
    cmd = assembly.long_read_command("myloasm", "ont-hq", reads, "out/myloasm", 8)
    assert shlex.split(cmd) == [
        "myloasm",
        "a.fq.gz",
        "b.fq.gz",
        "--nano-r10",
        "-o",
        "out/myloasm",
        "-t",
        "8",
    ]
    cmd = assembly.long_read_command("metaflye", "ont-hq", reads[:1], "out/flye", 8)
    assert cmd == assembly.FLYE.format(flag="--nano-hq", reads="a.fq.gz", out="out/flye", threads=8)


def test_metaflye_stays_the_default():
    assert lr.DEFAULT_ASSEMBLER == "metaflye"
    args = assembly._parse_args(["-L", "l.fq", "-o", "out"])
    assert args.long_read_assembler is None  # resolved to metaflye in main()


# ── refusals before any assembler runs ───────────────────────────────────────────────────────


@pytest.fixture
def long_reads(tmp_path):
    path = tmp_path / "reads.fastq"
    path.write_text(
        "".join("@r%d\n%s\n+\n%s\n" % (i, "A" * 12_000, "I" * 12_000) for i in range(3))
    )
    return str(path)


def _stub_assemblers(monkeypatch) -> List[str]:
    called: List[str] = []
    for name in ("_run_flye", "_run_long_reads", "_run_megahit", "_run_metaspades"):
        monkeypatch.setattr(assembly, name, lambda *a, _name=name, **k: called.append(_name))
    return called


def test_an_unsupported_platform_is_refused_before_any_assembler_runs(
    tmp_path, long_reads, monkeypatch, capsys
):
    called = _stub_assemblers(monkeypatch)
    argv = ["-L", long_reads, "--read-type", "ont", "--long-read-assembler", "metamdbg"]
    with pytest.raises(SystemExit):
        assembly.main(argv + ["-o", str(tmp_path / "out")])
    assert called == []
    captured = capsys.readouterr()
    assert "metaMDBG does not support --read-type ont" in captured.out + captured.err


def test_a_long_read_assembler_without_long_reads_is_refused(tmp_path, monkeypatch, capsys):
    called = _stub_assemblers(monkeypatch)
    r1, r2 = tmp_path / "s_1.fq", tmp_path / "s_2.fq"
    for path in (r1, r2):
        path.write_text("@a\nACGT\n+\nIIII\n")
    with pytest.raises(SystemExit):
        assembly.main(
            ["-1", str(r1), "-2", str(r2), "--long-read-assembler", "myloasm", "-o", str(tmp_path)]
        )
    assert called == []
    captured = capsys.readouterr()
    assert "applies to long reads (-L) only" in captured.out + captured.err


# ── a whole run per assembler, with each tool faked ──────────────────────────────────────────


def _fake_tools(
    monkeypatch, tmp_path
) -> Tuple[List[Tuple[str, Optional[str], Optional[str]]], list]:
    """Fake the three assemblers, ``metaMDBG gfa`` and QUAST, writing each one's real layout."""
    calls: List[Tuple[str, Optional[str], Optional[str]]] = []
    envs_asked: list = []

    def fake_run(cmd, env=None, tool=None, stdout_path=None, **kwargs):
        calls.append((cmd, tool, env))
        parts = shlex.split(cmd)
        if tool == "flye":
            out = parts[parts.index("--out-dir") + 1]
            os.makedirs(os.path.join(out, "40-polishing"), exist_ok=True)
            with open(os.path.join(out, "assembly.fasta"), "w") as fh:
                fh.write(FLYE_FASTA)
            with open(os.path.join(out, "assembly_info.txt"), "w") as fh:
                fh.write(FLYE_INFO)
            with open(os.path.join(out, "assembly_graph.gfa"), "w") as fh:
                fh.write(GFA)
        elif tool == "metaMDBG":
            out = parts[parts.index("--out-dir") + 1]
            for k in (11, 21, 111):
                os.makedirs(os.path.join(out, "tmp", "pass_k%d" % k), exist_ok=True)
                with open(os.path.join(out, "tmp", "pass_k%d" % k, "assembly_graph.gfa"), "w"):
                    pass
            # A k pass with no graph, as metaMDBG leaves for the k values it does not keep.
            os.makedirs(os.path.join(out, "tmp", "pass_k112"), exist_ok=True)
            with gzip.open(os.path.join(out, "contigs.fasta.gz"), "wt") as fh:
                fh.write(METAMDBG_FASTA)
        elif tool == "metaMDBG gfa":
            out = parts[parts.index("--assembly-dir") + 1]
            k = parts[parts.index("--k") + 1]
            for name in ("assemblyGraph_k%s.gfa", "assemblyGraph_k%s.noseq.gfa"):
                with open(os.path.join(out, name % k), "w") as fh:
                    fh.write("H\tVN:Z:1.0\nS\tutg0\tACGT\n")
        elif tool == "myloasm":
            out = parts[parts.index("-o") + 1]
            os.makedirs(os.path.join(out, "0-cleaning_and_unitigs"), exist_ok=True)
            with open(os.path.join(out, "assembly_primary.fa"), "w") as fh:
                fh.write(MYLOASM_FASTA)
            with open(os.path.join(out, "final_contig_graph.gfa"), "w") as fh:
                fh.write(GFA)
        elif tool == "quast":
            out = parts[parts.index("-o") + 1]
            os.makedirs(out, exist_ok=True)
            with open(os.path.join(out, "report.html"), "w") as fh:
                fh.write("<html></html>\n")
        return 0

    def fake_optional_env(key, settings, needed_by):
        envs_asked.append((key, needed_by))
        return OPTIONAL_ENVS[key]

    monkeypatch.setattr(assembly, "run", fake_run)
    monkeypatch.setattr(assembly, "env_for", lambda module, settings: "metawrap2-reads")
    monkeypatch.setattr(assembly, "optional_env_for", fake_optional_env)
    monkeypatch.setenv("METAWRAP2_HISTORY", str(tmp_path / "history.jsonl"))
    return calls, envs_asked


def _assemble(tmp_path, monkeypatch, long_reads, assembler, read_type, *extra):
    out = str(tmp_path / "asm")
    calls, envs_asked = _fake_tools(monkeypatch, tmp_path)
    argv = ["-L", long_reads, "--read-type", read_type, "-o", out, "-t", "4"]
    if assembler:
        argv += ["--long-read-assembler", assembler]
    assert assembly.main(argv + list(extra)) == 0
    return out, calls, envs_asked


def _headers(path: str) -> List[str]:
    with open(path) as fh:
        return [line[1:].rstrip("\n") for line in fh if line.startswith(">")]


@pytest.mark.parametrize(
    "assembler, read_type, tool, names, circular",
    [
        (None, "ont-hq", "flye", ["contig_2", "contig_1"], {"contig_2": True, "contig_1": False}),
        (
            "metamdbg",
            "pacbio-hifi",
            "metaMDBG",
            ["ctg0", "ctg1"],
            {"ctg0": True, "ctg1": False},
        ),
        (
            "myloasm",
            "ont-hq",
            "myloasm",
            ["u253ctg", "u644ctg"],
            {"u253ctg": True, "u644ctg": False},
        ),
    ],
)
def test_each_assemblers_output_is_renamed_filtered_and_its_circularity_recorded(
    tmp_path, monkeypatch, long_reads, assembler, read_type, tool, names, circular
):
    out, calls, _envs = _assemble(tmp_path, monkeypatch, long_reads, assembler, read_type)
    # The contig identifier only, longest first, the 400 bp contig filtered out.
    assert _headers(os.path.join(out, "final_assembly.fasta")) == names
    assert C.read_table(os.path.join(out, C.TABLE_NAME)) == circular
    assert [t for _cmd, t, _env in calls if t == tool]


def test_myloasm_possibly_circular_is_recorded_but_not_counted(tmp_path, monkeypatch, long_reads):
    out, _calls, _envs = _assemble(tmp_path, monkeypatch, long_reads, "myloasm", "pacbio-hifi")
    with open(os.path.join(out, C.TABLE_NAME)) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh]
    assert rows[0] == list(C.TABLE_COLUMNS)
    assert rows[1:] == [
        ["u253ctg", "3000", "yes", "yes", "myloasm"],
        ["u644ctg", "2000", "no", "possibly", "myloasm"],
    ]


def test_metamdbg_and_myloasm_run_in_the_opt_in_env_and_quast_in_the_modules(
    tmp_path, monkeypatch, long_reads
):
    _out, calls, envs_asked = _assemble(tmp_path, monkeypatch, long_reads, "myloasm", "ont-hq")
    assert envs_asked == [("myloasm", "--long-read-assembler myloasm")]
    env_of = {tool: env for _cmd, tool, env in calls}
    assert env_of["myloasm"] == "metawrap2-longasm"
    assert env_of["quast"] == "metawrap2-reads"


def test_the_read_report_records_the_assembler_and_its_flag(tmp_path, monkeypatch, long_reads):
    out, _calls, _envs = _assemble(tmp_path, monkeypatch, long_reads, "metamdbg", "ont-hq")
    with open(os.path.join(out, "long_read_report.tsv")) as fh:
        header, row = (line.rstrip("\n").split("\t") for line in fh)
    record = dict(zip(header, row))
    assert (record["assembler"], record["assembler_flag"]) == ("metamdbg", "--in-ont")


def test_keep_graph_keeps_myloasms_graph_as_flyes_is_kept(tmp_path, monkeypatch, long_reads):
    out, _calls, _envs = _assemble(
        tmp_path, monkeypatch, long_reads, "myloasm", "ont-hq", "--keep-graph"
    )
    kept = os.path.join(out, assembly.KEPT_GRAPHS["myloasm"])
    source = os.path.join(out, "myloasm", assembly.MYLOASM_GRAPH)
    assert os.stat(kept).st_ino == os.stat(source).st_ino  # hard-linked, no second copy


def test_keep_graph_builds_metamdbgs_graph_at_its_largest_kept_k(tmp_path, monkeypatch, long_reads):
    out, calls, _envs = _assemble(
        tmp_path, monkeypatch, long_reads, "metamdbg", "pacbio-hifi", "--keep-graph"
    )
    gfa = [(cmd, env) for cmd, tool, env in calls if tool == "metaMDBG gfa"]
    assert len(gfa) == 1
    assert "--k 111" in gfa[0][0]  # pass_k112 has no graph, so 111 is the largest usable k
    assert gfa[0][1] == "metawrap2-longasm"
    kept = os.path.join(out, assembly.KEPT_GRAPHS["metamdbg"])
    built = os.path.join(out, "metamdbg", "assemblyGraph_k111.gfa")
    assert os.stat(kept).st_ino == os.stat(built).st_ino  # the sequence GFA, not .noseq.gfa


def test_a_resume_with_another_assembler_formats_and_reports_its_assembly(
    tmp_path, monkeypatch, long_reads
):
    """The format and QUAST stages record the assembler, so they run again for a new one."""
    from metawrap2.command import runner

    out, _calls, _envs = _assemble(tmp_path, monkeypatch, long_reads, "myloasm", "ont-hq")
    monkeypatch.setattr(runner, "resume", True)
    _out, calls, _envs = _assemble(tmp_path, monkeypatch, long_reads, "metamdbg", "ont-hq")
    assert _headers(os.path.join(out, "final_assembly.fasta")) == ["ctg0", "ctg1"]
    assert sorted(C.read_table(os.path.join(out, C.TABLE_NAME))) == ["ctg0", "ctg1"]
    assert [tool for _cmd, tool, _env in calls if tool in ("myloasm", "metaMDBG", "quast")] == [
        "metaMDBG",
        "quast",
    ]


def test_metamdbg_graph_file_names_from_both_releases(tmp_path):
    (tmp_path / "assemblyGraph_k21.noseq.gfa").write_text("")
    (tmp_path / "assemblyGraph_k211.gfa").write_text("")
    assert assembly.metamdbg_graph_file(str(tmp_path), 21) is None
    (tmp_path / "assemblyGraph_k21_4013bps.gfa").write_text("")
    assert assembly.metamdbg_graph_file(str(tmp_path), 21) == str(
        tmp_path / "assemblyGraph_k21_4013bps.gfa"
    )


def test_cleanup_removes_metamdbg_and_myloasm_working_directories(tmp_path):
    out = str(tmp_path / "asm")
    for path in (
        os.path.join(out, "myloasm", "0-cleaning_and_unitigs"),
        os.path.join(out, "myloasm", "binary_temp"),
        os.path.join(out, "metamdbg", "tmp"),
    ):
        os.makedirs(path)
    targets = assembly.cleanup_targets(
        out,
        os.path.join(out, "megahit"),
        os.path.join(out, "metaspades"),
        os.path.join(out, "flye"),
    )
    assert os.path.join(out, "myloasm", "0-cleaning_and_unitigs") in targets
    assert os.path.join(out, "myloasm", "binary_temp") in targets
    assert os.path.join(out, "metamdbg", "tmp") in targets
    assert os.path.join(out, "myloasm", "assembly_primary.fa") not in targets


def test_a_short_read_assembly_writes_no_circularity_table(tmp_path, monkeypatch):
    def fake_run(cmd, env=None, tool=None, **kwargs):
        parts = shlex.split(cmd)
        out = parts[parts.index("-o") + 1]
        os.makedirs(out, exist_ok=True)
        if tool == "megahit":
            with open(os.path.join(out, "final.contigs.fa"), "w") as fh:
                fh.write(">k59_0 flag=1 multi=5.0000 len=3000\n%s\n" % SEQ_A)
        elif tool == "quast":
            with open(os.path.join(out, "report.html"), "w") as fh:
                fh.write("<html></html>\n")
        return 0

    monkeypatch.setattr(assembly, "run", fake_run)
    monkeypatch.setattr(assembly, "env_for", lambda module, settings: None)
    monkeypatch.setenv("METAWRAP2_HISTORY", str(tmp_path / "history.jsonl"))
    r1, r2 = tmp_path / "s_1.fq", tmp_path / "s_2.fq"
    for path in (r1, r2):
        path.write_text("@a\nACGT\n+\nIIII\n")
    out = tmp_path / "asm"
    assert assembly.main(["-1", str(r1), "-2", str(r2), "-o", str(out), "-t", "2", "-m", "8"]) == 0
    assert not (out / C.TABLE_NAME).exists()
    assert C.table_beside(str(out / "final_assembly.fasta")) is None


# ── circularity in each tool's own format ────────────────────────────────────────────────────


def test_flye_circularity_comes_from_the_circ_column(tmp_path):
    info = tmp_path / "assembly_info.txt"
    info.write_text(FLYE_INFO)
    calls = lr.flye_circularity(str(info))
    assert calls == {"contig_2": "Y", "contig_1": "N", "contig_3": "N"}
    assert lr.is_circular("metaflye", calls["contig_2"])
    assert not lr.is_circular("metaflye", calls["contig_1"])
    assert lr.flye_circularity(str(tmp_path / "absent.txt")) == {}


def test_metamdbg_circularity_and_name_come_from_the_header():
    header = "ctg112 length=7013 coverage=6 circular=yes"
    assert lr.contig_name("metamdbg", header) == "ctg112"
    assert lr.header_circularity("metamdbg", header) == "yes"
    assert lr.is_circular("metamdbg", "yes")
    assert not lr.is_circular("metamdbg", lr.header_circularity("metamdbg", "ctg1 length=5"))


@pytest.mark.parametrize("call, circular", [("yes", True), ("no", False), ("possibly", False)])
def test_myloasm_circularity_and_name_come_from_the_first_word(call, circular):
    header = "u2658272ctg_len-2275750_circular-%s_depth-10-9-9_duplicated-no mult=1.00" % call
    assert lr.contig_name("myloasm", header) == "u2658272ctg"
    assert lr.header_circularity("myloasm", header) == call
    assert lr.is_circular("myloasm", lr.header_circularity("myloasm", header)) is circular


# ── the complete circular tier ───────────────────────────────────────────────────────────────


@pytest.mark.parametrize(
    "single_circular, completeness, contamination, gunc, expected",
    [
        (True, 95.0, 1.0, None, "yes"),  # GUNC skipped
        (True, 95.0, 1.0, "yes", "yes"),
        (True, 90.0, 5.0, "yes", "yes"),  # the near-complete thresholds are inclusive
        (True, 95.0, 1.0, "no", "no"),  # chimeric
        (True, 95.0, 1.0, "pending", ""),  # not yet scored, so not a pass
        (True, 89.9, 1.0, "yes", "no"),
        (True, 95.0, 5.1, "yes", "no"),
        (True, None, 1.0, "yes", ""),
        (False, 99.0, 0.0, "yes", "no"),  # several contigs, or one that is not circular
    ],
)
def test_the_tier_rule(single_circular, completeness, contamination, gunc, expected):
    assert C.complete_circular(single_circular, completeness, contamination, gunc) == expected


def test_single_circular_needs_exactly_one_contig_called_circular():
    calls = {"c1": True, "c2": False, "c3": True}
    assert C.single_circular(["c1"], calls)
    assert not C.single_circular(["c1", "c3"], calls)
    assert not C.single_circular(["c2"], calls)
    assert not C.single_circular(["not_in_the_table"], calls)
    assert not C.single_circular([], calls)


STATS = (
    "bin\tcompleteness\tcontamination\tGC\tlineage\tN50\tsize\tgunc_css\tgunc_pass\n"
    "bin.1\t98.5\t0.4\t0.41\troot\t3000\t3000\t0.0\tyes\n"  # one circular contig, NC
    "bin.2\t97.0\t1.0\t0.45\troot\t3000\t5000\t0.0\tyes\n"  # two contigs, one circular
    "bin.3\t96.0\t0.5\t0.50\troot\t2000\t2000\t0.0\tyes\n"  # one contig, not circular
    "bin.4\t75.0\t2.0\t0.40\troot\t3000\t3000\t0.0\tyes\n"  # one circular contig, HQ only
    "bin.5\t99.0\t0.1\t0.40\troot\t3000\t3000\t0.9\tno\n"  # one circular contig, chimeric
)


def _bins(tmp_path) -> Tuple[str, str]:
    bins = tmp_path / "metawrap_70_10_bins"
    bins.mkdir()
    members = {
        "bin.1": ["c1"],
        "bin.2": ["c2", "c3"],
        "bin.3": ["c4"],
        "bin.4": ["c5"],
        "bin.5": ["c6"],
    }
    for name, contigs in members.items():
        (bins / (name + ".fa")).write_text("".join(">%s\nACGT\n" % c for c in contigs))
    stats = tmp_path / "metawrap_70_10_bins.stats.tsv"
    stats.write_text(STATS)
    return str(bins), str(stats)


CIRCULAR = {"c1": True, "c2": True, "c3": False, "c4": False, "c5": True, "c6": True}


def test_only_a_single_circular_near_complete_gunc_clean_bin_is_complete_circular(tmp_path):
    bins, stats = _bins(tmp_path)
    assert C.annotate_stats(stats, bins, CIRCULAR) == 1
    with open(stats) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh]
    assert rows[0][-2:] == list(C.STATS_COLUMNS)
    cells = {row[0]: row[-2:] for row in rows[1:]}
    assert cells == {
        "bin.1": ["yes", "yes"],
        "bin.2": ["no", "no"],
        "bin.3": ["no", "no"],
        "bin.4": ["yes", "no"],
        "bin.5": ["yes", "no"],
    }
    # A re-run overwrites the columns rather than adding them again.
    assert C.annotate_stats(stats, bins, CIRCULAR) == 1
    with open(stats) as fh:
        assert fh.readline().rstrip("\n").split("\t").count("complete_circular") == 1


def test_the_mag_table_reports_the_tier_beside_quality_tier_and_counts_tiers_as_before(tmp_path):
    bins, stats = _bins(tmp_path)
    before = M.build(M.Inputs(bin_sets=(M.BinSet(sample="s", stats=stats),)))
    C.annotate_stats(stats, bins, CIRCULAR)
    after = M.build(M.Inputs(bin_sets=(M.BinSet(sample="s", stats=stats),)))

    assert M.COMPLETE_CIRCULAR_COLUMN not in before.columns
    assert M.complete_circular_count(before) is None
    at = after.columns.index("quality_tier")
    assert after.columns[at + 1] == M.COMPLETE_CIRCULAR_COLUMN
    assert M.complete_circular_count(after) == 1
    rows = {row[0]: dict(zip(after.columns, row)) for row in after.rows}
    assert rows["bin.1"]["quality_tier"] == "near_complete"  # still counted as near-complete
    assert rows["bin.1"][M.COMPLETE_CIRCULAR_COLUMN] == "yes"
    assert M.tier_counts(after) == M.tier_counts(before)


def test_the_table_is_found_beside_the_assembly(tmp_path):
    assembly_path = tmp_path / "final_assembly.fasta"
    assembly_path.write_text(">c1\nACGT\n")
    assert C.table_beside(str(assembly_path)) is None
    C.write_table(str(tmp_path / C.TABLE_NAME), [C.ContigCall("c1", 4, True, "Y", "metaflye")])
    assert C.table_beside(str(assembly_path)) == str(tmp_path / C.TABLE_NAME)
    assert C.table_beside(None) is None


# ── the opt-in env ───────────────────────────────────────────────────────────────────────────


def test_both_assemblers_resolve_to_one_opt_in_env_owned_by_assembly():
    for key in ("metamdbg", "myloasm"):
        assert OPTIONAL_ENVS[key] == "metawrap2-longasm"
        assert OPTIONAL_ENV_OWNERS[key] == "assembly"
        assert OPTIONAL_ENV_TOOLS[key] == ["metaMDBG", "myloasm"]
        assert lr.ASSEMBLERS[key].env_key == key
    assert resolve_env_name("longasm") == "metawrap2-longasm"
    assert lr.ASSEMBLERS["metaflye"].env_key is None  # metaFlye stays in the reads env


def test_check_names_the_env_a_long_read_assembler_needs():
    assert "metawrap2-longasm" in check.envs_for_command(
        "assembly", ["-L", "r.fq", "--long-read-assembler", "metamdbg"]
    )
    assert "metawrap2-longasm" in check.envs_for_command(
        "assembly", ["-L", "r.fq", "--long-read-assembler=myloasm"]
    )
    assert "metawrap2-longasm" not in check.envs_for_command("assembly", ["-L", "r.fq"])


def test_the_env_yaml_pins_both_tools():
    import yaml

    path = os.path.join(os.path.dirname(assembly.__file__), "..", "envs", "longasm.yaml")
    with open(path) as fh:
        spec = yaml.safe_load(fh)
    assert spec["name"] == "metawrap2-longasm"
    assert spec["dependencies"] == ["metamdbg >=1.4,<1.5", "myloasm >=0.7.1,<0.8"]
