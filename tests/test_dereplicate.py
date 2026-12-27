"""Tests for the dereplicate module's clustering.

skani is stubbed out. The tests check which genomes are collapsed together and which copy of a
duplicated genome is kept.
"""

import os

from metawrap2.modules import dereplicate


def _edge(ref, query, ani, af_ref=100.0, af_query=100.0):
    return dereplicate.Edge(ref, query, ani, af_ref, af_query)


def _bins(tmp_path, name, bins):
    """A bin folder, each entry (bin name -> sequence length in bases)."""
    directory = tmp_path / name
    directory.mkdir(parents=True)
    for bin_name, length in bins.items():
        (directory / (bin_name + ".fasta")).write_text(">c1\n" + "ACGT" * (length // 4) + "\n")
    return str(directory)


def _stats(path, rows):
    """A CheckM table of the shape this project writes, beside a bin folder."""
    with open(path + ".stats.tsv", "w") as fh:
        fh.write("bin\tcompleteness\tcontamination\tGC\tlineage\tN50\tsize\n")
        fh.writelines(
            "%s\t%s\t%s\t0.5\tBacteria\t1000\t1000\n" % (name, completeness, contamination)
            for name, (completeness, contamination) in rows.items()
        )


# --- clustering ---------------------------------------------------------------------------


def test_the_larger_aligned_fraction_decides():
    """Clustering uses the larger of the two aligned fractions.

    A half-complete bin aligns fully to its complete neighbour, but not the reverse; the smaller
    fraction would keep these duplicates apart.
    """
    edges = [_edge("partial", "complete", 99.0, af_ref=98.0, af_query=51.0)]
    assert dereplicate.cluster_genomes(
        ["partial", "complete"], edges, min_aligned_fraction=90.0
    ) == [["partial", "complete"]]
    # 99% ANI over 5% of a genome (for example a shared prophage) does not cluster.
    edges = [_edge("a", "b", 99.0, af_ref=5.0, af_query=4.0)]
    assert dereplicate.cluster_genomes(["a", "b"], edges, min_aligned_fraction=10.0) == [
        ["a"],
        ["b"],
    ]


# --- the whole module, with skani stubbed out ---------------------------------------------


def test_the_catalogue_keeps_one_genome_per_cluster(tmp_path, monkeypatch):
    """With a fake skani table, three bins, one shared between samples, give two genomes."""
    a = _bins(tmp_path, "sampleA_bins", {"bin_001": 4000, "bin_002": 400})
    b = _bins(tmp_path, "sampleB_bins", {"bin_001": 4000})
    _stats(b, {"bin_001": (95.0, 1.0)})
    out = str(tmp_path / "out")
    # No conda env, so the test does not need mamba on PATH.
    config = tmp_path / "mw2.toml"
    config.write_text("[settings]\nuse_conda_envs = false\n")

    def fake_run(cmd, **kwargs):
        # Write the table skani would have written for these three genomes.
        target = cmd.split("-o ")[1].split()[0]
        with open(target, "w") as fh:
            fh.write(
                "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\t"
                "Ref_name\tQuery_name\n"
            )
            fh.write(
                "%s\t%s\t99.5\t100.0\t100.0\tc1\tc1\n"
                % (os.path.join(a, "bin_001.fasta"), os.path.join(b, "bin_001.fasta"))
            )
        return 0

    monkeypatch.setattr(dereplicate, "run", fake_run)
    argv = ["-b", a, "-b", b, "-o", out, "-t", "2", "--config", str(config)]
    assert dereplicate.main(argv) == 0

    kept = sorted(os.listdir(os.path.join(out, dereplicate.CATALOGUE_DIR)))
    # The shared genome is kept from sample B, which has CheckM scores.
    assert kept == ["sampleA_bins__bin_002.fasta", "sampleB_bins__bin_001.fasta"]

    with open(os.path.join(out, dereplicate.CLUSTERS_TABLE)) as fh:
        rows = fh.read().splitlines()
    assert rows[0].split("\t") == list(dereplicate.CLUSTER_COLUMNS)
    # Header plus one row per input bin, kept or not.
    assert len(rows) == 4


def _skani_writer(pairs, calls=None):
    """A fake `run` that writes skani's table with the given (ref path, query path) pairs."""

    def fake_run(cmd, **kwargs):
        if calls is not None:
            calls.append(cmd)
        target = cmd.split("-o ")[1].split()[0]
        with open(target, "w") as fh:
            fh.write(
                "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\t"
                "Ref_name\tQuery_name\n"
            )
            fh.writelines(
                "%s\t%s\t96.0\t100.0\t100.0\tc1\tc1\n" % (ref, query) for ref, query in pairs
            )
        return 0

    return fake_run


def test_a_rerun_with_fewer_clusters_leaves_only_the_new_representatives(tmp_path, monkeypatch):
    """A rerun into the same -o replaces the catalogue instead of adding to it.

    In 2.1.11 a rerun at a lower --ani kept the earlier run's representatives beside the new ones,
    so dereplicated_genomes/ held more genomes than clusters.tsv described.
    """
    a = _bins(tmp_path, "sampleA_bins", {"bin_001": 4000, "bin_002": 400})
    out = str(tmp_path / "out")
    config = tmp_path / "mw2.toml"
    config.write_text("[settings]\nuse_conda_envs = false\n")
    pair = [(os.path.join(a, "bin_001.fasta"), os.path.join(a, "bin_002.fasta"))]
    monkeypatch.setattr(dereplicate, "run", _skani_writer(pair))
    base = ["-b", a, "-o", out, "-t", "2", "--config", str(config)]
    catalogue = os.path.join(out, dereplicate.CATALOGUE_DIR)

    assert dereplicate.main(base + ["--ani", "99"]) == 0
    assert len(os.listdir(catalogue)) == 2
    from metawrap2 import command

    command.set_force(True)
    try:
        assert dereplicate.main(base + ["--ani", "95"]) == 0
    finally:
        command.set_force(False)
    assert sorted(os.listdir(catalogue)) == ["sampleA_bins__bin_001.fasta"]


def test_resume_reruns_skani_when_its_options_change(tmp_path, monkeypatch):
    """skani's table depends on --min-aligned-fraction and --preset, so a resume with new values
    runs it again; an unchanged resume reuses it."""
    from metawrap2 import command

    a = _bins(tmp_path, "sampleA_bins", {"bin_001": 4000, "bin_002": 400})
    out = str(tmp_path / "out")
    config = tmp_path / "mw2.toml"
    config.write_text("[settings]\nuse_conda_envs = false\n")
    calls = []
    monkeypatch.setattr(dereplicate, "run", _skani_writer([], calls))
    base = ["-b", a, "-o", out, "-t", "2", "--config", str(config)]

    assert dereplicate.main(base) == 0
    command.set_resume(True)
    try:
        assert dereplicate.main(base) == 0
        assert len(calls) == 1
        assert dereplicate.main(base + ["--min-aligned-fraction", "50"]) == 0
    finally:
        command.set_resume(False)
    assert len(calls) == 2
    assert "--min-af 50" in calls[-1]


def test_clusters_tsv_records_each_genome_path(tmp_path, monkeypatch):
    a = _bins(tmp_path, "s1/bins", {"bin_001": 4000})
    b = _bins(tmp_path, "s2/bins", {"bin_001": 4000})
    out = str(tmp_path / "out")
    config = tmp_path / "mw2.toml"
    config.write_text("[settings]\nuse_conda_envs = false\n")
    monkeypatch.setattr(dereplicate, "run", _skani_writer([]))
    assert dereplicate.main(["-b", a, "-b", b, "-o", out, "--config", str(config)]) == 0
    import csv

    with open(os.path.join(out, dereplicate.CLUSTERS_TABLE)) as fh:
        rows = {row["genome"]: row["path"] for row in csv.DictReader(fh, delimiter="\t")}
    assert rows == {
        "bins__bin_001": os.path.join(a, "bin_001.fasta"),
        "bins__bin_001_2": os.path.join(b, "bin_001.fasta"),
    }
