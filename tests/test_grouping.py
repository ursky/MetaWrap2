"""Tests for the co-assembly grouping algorithm.

Every matrix here is small enough to score by hand. The objective is the union of assemblable
k-mers: a hash counts once if any group's pooled abundance reaches ``t_pool``. The two-block
matrix used throughout has one answer that recovers everything and one that recovers nothing, at
the same group count and the same group sizes, so a search either finds the structure or it does
not.
"""

from __future__ import annotations

import gzip
import json
import zipfile

import numpy as np
import pytest

from metawrap2 import grouping, utils

TH = grouping.Thresholds(t_low=5.0, t_pool=10.0)

#: Two organisms, each half-covered in two samples. Pooling {0,1} and {2,3} assembles both rows;
#: pooling {0,2} and {1,3} assembles neither, because 6 + 0 is under t_pool.
BLOCKS = np.array([[6, 6, 0, 0], [0, 0, 6, 6]], dtype=np.int32)


def _matrix(counts, samples=None, scaled=1000):
    names = samples or ["s%d" % i for i in range(counts.shape[1])]
    return grouping.SketchMatrix(
        counts=counts,
        hashes=np.arange(counts.shape[0], dtype=np.uint64),
        samples=list(names),
        ksize=21,
        scaled=scaled,
        kmers_per_sample=counts.sum(axis=0).astype(np.int64) * scaled,
    )


def _sketch_zip(path, samples, ksize=21, scaled=1000, abundances=True):
    """A signature zip shaped like `sourmash scripts manysketch` writes one."""
    with zipfile.ZipFile(str(path), "w") as archive:
        for name, hashes in samples.items():
            minhash = {
                "num": 0,
                "ksize": ksize,
                "seed": 42,
                "max_hash": 2**64 // scaled,
                "mins": [int(h) for h in hashes],
                "molecule": "DNA",
            }
            if abundances:
                minhash["abundances"] = [int(a) for a in hashes.values()]
            document = [{"class": "sourmash_signature", "name": name, "signatures": [minhash]}]
            archive.writestr(
                "signatures/%s.sig.gz" % name, gzip.compress(json.dumps(document).encode())
            )
        archive.writestr("SOURMASH-MANIFEST.csv", "# ignored by the reader\n")
    return str(path)


# --- the objective ------------------------------------------------------------------------


def test_the_union_counts_a_hash_once_however_many_groups_pool_it():
    """Two groups that both assemble the same organism count it once."""
    both = np.array([[6, 6, 6, 6]], dtype=np.int32)
    assert grouping.union_assemblable(both, [[0, 1], [2, 3]], TH) == 1.0
    # Summed, the same partition claims it twice: that is the redundancy the objective rejects.
    assert grouping.summed_assemblable(both, [[0, 1], [2, 3]], TH) == 2.0
    scored = grouping.evaluate(both, [[0, 1], [2, 3]], TH)
    assert scored.redundancy == 2.0


def test_complementary_groups_beat_groups_that_split_every_organism():
    """On the two-block matrix one partition assembles both rows and the other neither."""
    assert grouping.union_assemblable(BLOCKS, [[0, 1], [2, 3]], TH) == 2.0
    assert grouping.union_assemblable(BLOCKS, [[0, 2], [1, 3]], TH) == 0.0
    # Redundancy is 1.0 when no two groups recover the same content.
    assert grouping.evaluate(BLOCKS, [[0, 1], [2, 3]], TH).redundancy == 1.0


def test_a_groups_distinct_hashes_are_its_memory_proxy():
    """The budget counts hashes anyone in the group holds, at any depth."""
    assert grouping.group_hashes(BLOCKS, [0, 1]) == 1.0
    assert grouping.group_hashes(BLOCKS, [0, 2]) == 2.0
    assert grouping.group_hashes(BLOCKS, []) == 0.0
    assert grouping.evaluate(BLOCKS, [[0, 1, 2], [3]], TH).peak_hashes == 2.0


# --- the search ---------------------------------------------------------------------------


@pytest.mark.parametrize("search", ["hill_climb", "anneal", "search_best"])
def test_every_search_finds_the_two_blocks_from_the_worst_seed(search):
    """From the partition that assembles nothing, each search reaches the one that assembles both.

    The move that gets there is a swap: both groups keep two samples, so a search that only moved
    single samples between equal groups could not.
    """
    seed = [[0, 2], [1, 3]]
    if search == "hill_climb":
        result = grouping.hill_climb(BLOCKS, seed, TH)
    elif search == "anneal":
        result = grouping.anneal(BLOCKS, seed, TH, iterations=2000)
    else:
        result = grouping.search_best(BLOCKS, seed, TH, iterations=2000)
    assert result.union == 2.0
    assert grouping.canonical(result.groups) == [[0, 1], [2, 3]]


def test_the_best_of_the_two_searches_is_the_one_returned():
    """search_best never scores below either search on its own, and names the one it kept.

    Annealing is not a free upgrade: on the designed 20-sample cohort it recovered 135 of 180
    planted genomes from a random seed where hill climbing from the same seed recovered 175.
    """
    seed = [[0, 2], [1, 3]]
    climbed = grouping.hill_climb(BLOCKS, seed, TH)
    annealed = grouping.anneal(BLOCKS, seed, TH, iterations=2000)
    best = grouping.search_best(BLOCKS, seed, TH, iterations=2000)
    assert best.union >= max(climbed.union, annealed.union)
    assert best.search in ("hill_climb", "anneal")


def test_a_search_never_empties_a_group():
    """The group count is the seed's, so a partition stays comparable with its control at that k."""
    result = grouping.hill_climb(BLOCKS, [[0, 1, 2], [3]], TH)
    assert len(result.groups) == 2
    assert all(result.groups)


def test_the_budget_is_honoured_by_every_move():
    """No move or swap may take a group over the ceiling."""
    counts = np.array([[10, 0, 0, 0], [0, 10, 0, 0], [0, 0, 10, 0], [0, 0, 0, 10]], dtype=np.int32)
    result = grouping.hill_climb(counts, [[0, 1], [2, 3]], TH, budget_hashes=2)
    assert result.peak_hashes <= 2
    annealed = grouping.anneal(counts, [[0, 1], [2, 3]], TH, budget_hashes=2, iterations=500)
    assert annealed.peak_hashes <= 2


def test_a_group_cap_keeps_the_partition_balanced():
    """--groups sets a per-group sample cap, so moves cannot grow one group without bound."""
    counts = np.array([[6, 6, 6, 6], [0, 0, 6, 6]], dtype=np.int32)
    result = grouping.hill_climb(counts, [[0, 1], [2, 3]], TH, max_group_samples=2)
    assert sorted(len(g) for g in result.groups) == [2, 2]


# --- the seed repair ----------------------------------------------------------------------


def test_an_over_budget_seed_is_repaired_before_the_search_runs():
    """A seed already over the ceiling is brought under it, or the result breaks its own budget.

    Measured failure this guards: at a 970 M k-mer budget, a Jaccard seed with groups of 7 and 43
    samples annealed to a reported peak of 1,020 M, because the proposals checked candidates and
    never the starting point.
    """
    counts = np.array([[10, 0, 0, 0], [0, 10, 0, 0], [0, 0, 10, 0], [0, 0, 0, 10]], dtype=np.int32)
    seed = [[0, 1, 2], [3]]
    assert grouping.evaluate(counts, seed, TH).peak_hashes == 3
    repaired = grouping.repair_over_budget(counts, seed, 2)
    assert grouping.evaluate(counts, repaired, TH).peak_hashes <= 2
    assert sorted(i for g in repaired for i in g) == [0, 1, 2, 3]
    # And the search, which repairs its seed, honours the budget it was given.
    result = grouping.search_best(counts, seed, TH, budget_hashes=2, iterations=500)
    assert result.peak_hashes <= 2


def test_a_repair_with_nowhere_to_move_leaves_the_partition_alone():
    """One group over budget cannot be repaired by moving samples; the caller is told, not lied to."""
    counts = np.array([[10, 10]], dtype=np.int32)
    assert grouping.repair_over_budget(counts, [[0, 1]], 0.5) == [[0, 1]]


# --- top-down division --------------------------------------------------------------------


def test_division_stops_as_soon_as_every_group_fits_the_budget():
    """`budget` starts from the whole cohort and splits only what breaches the ceiling."""
    counts = np.array([[10, 10, 0, 0], [0, 0, 10, 10], [0, 0, 0, 0]], dtype=np.int32)
    distance = np.array(
        [[0, 0.1, 1, 1], [0.1, 0, 1, 1], [1, 1, 0, 0.1], [1, 1, 0.1, 0]], dtype=float
    )
    # The whole cohort holds two distinct hashes; a ceiling of one forces exactly one split.
    assert grouping.divide(counts, TH, 1, distance=distance) == [[0, 1], [2, 3]]
    # A ceiling the whole cohort already meets leaves it as one group: the quality ceiling.
    assert grouping.divide(counts, TH, 2, distance=distance) == [[0, 1, 2, 3]]


# --- linkage and distances ----------------------------------------------------------------


def test_ward_cuts_the_distance_matrix_at_the_requested_k():
    distance = np.array(
        [[0, 0.1, 0.9, 0.9], [0.1, 0, 0.9, 0.9], [0.9, 0.9, 0, 0.1], [0.9, 0.9, 0.1, 0]],
        dtype=float,
    )
    assert grouping.ward_partition(distance, 2) == [[0, 1], [2, 3]]
    assert grouping.ward_partition(distance, 1) == [[0, 1, 2, 3]]
    # k at or above the sample count is every sample on its own, with no linkage call.
    assert grouping.ward_partition(distance, 4) == [[0], [1], [2], [3]]


def test_a_cut_at_k_returns_k_groups_whatever_the_merge_heights_are():
    """The cut takes the top k branches, so it never returns fewer groups than asked for.

    `fcluster(criterion="maxclust")` returns at most k: on this three-leaf average-linkage tree
    (heights 0.1 and 0.5) SciPy 1.11 gives one cluster and 1.18 two. One group is a partition
    `divide` cannot refine, so the group count comes from the tree.
    """
    distance = np.array([[0, 0.1, 0.5], [0.1, 0, 0.5], [0.5, 0.5, 0]], dtype=float)
    assert grouping.ward_partition(distance, 2, method="average") == [[0, 1], [2]]
    assert grouping.ward_partition(distance, 2) == [[0, 1], [2]]


def test_a_similarity_the_pairwise_table_was_not_read_for_is_named(tmp_path):
    """`read_pairwise` keeps four fields; any other one gave a bare KeyError on the first row."""
    pairs = {("A", "B"): {"average_containment": 0.5}, ("B", "A"): {"average_containment": 0.5}}
    with pytest.raises(ValueError, match="max_containment_ani"):
        grouping.distance_matrix(pairs, ["A", "B"], field_name="max_containment_ani")


def test_the_annealer_reports_the_changes_it_accepted_and_the_ones_it_proposed():
    """`moves` is the accepted-move counter hill_climb keeps, so anneal must not put its budget there."""
    result = grouping.anneal(BLOCKS, [[0, 2], [1, 3]], TH, iterations=200, rng_seed=1)
    assert result.proposals == 200
    assert result.moves + result.swaps <= 200
    assert result.moves >= 0 and result.swaps >= 0


def test_two_groups_of_equal_load_are_split_in_group_order():
    """Technical replicates give equal loads, and quicksort broke the tie by NumPy's internals."""
    # Four samples, each holding its own pair of hashes, so every group of two carries two hashes.
    counts = np.zeros((8, 4), dtype=np.int32)
    for sample in range(4):
        counts[2 * sample : 2 * sample + 2, sample] = 20
    first = grouping.divide(counts, TH, budget_hashes=2)
    for _ in range(5):
        assert grouping.divide(counts, TH, budget_hashes=2) == first


def test_a_pair_the_comparison_omitted_counts_as_sharing_nothing(tmp_path):
    """branchwater's pairwise omits pairs below its threshold; a missing row is distance 1.0."""
    path = tmp_path / "pairwise.csv"
    path.write_text(
        "query_name,match_name,containment,max_containment,jaccard,average_containment\n"
        "a,b,0.5,0.6,0.3,0.55\n"
    )
    pairs = grouping.read_pairwise(str(path))
    distance = grouping.distance_matrix(pairs, ["a", "b", "c"])
    assert distance[0][1] == pytest.approx(0.45)
    assert distance[1][0] == pytest.approx(0.45)  # pairwise writes each pair once
    assert distance[0][2] == 1.0 and distance[2][2] == 0.0


# --- labels and tables --------------------------------------------------------------------


def test_groups_of_one_keep_their_sample_names():
    """A cohort the grouper left unpooled keeps the per-sample directory names it has today."""
    labels = grouping.group_labels([[0], [1], [2]], ["A", "B", "C"])
    assert labels == [("A", "A"), ("B", "B"), ("C", "C")]


def test_pooled_groups_are_numbered_in_input_order():
    labels = grouping.group_labels([[2, 3], [0, 1]], ["A", "B", "C", "D"])
    assert labels == [("A", "G00"), ("B", "G00"), ("C", "G01"), ("D", "G01")]


def test_the_group_table_round_trips(tmp_path):
    path = tmp_path / "groups.tsv"
    grouping.write_groups(str(path), [[0, 1], [2]], ["A", "B", "C"])
    assert path.read_text() == "sample\tgroup\nA\tG00\nB\tG00\nC\tG01\n"
    labels = grouping.read_groups(str(path))
    assert grouping.groups_from_labels(labels, ["A", "B", "C"]) == [[0, 1], [2]]


def test_a_group_table_without_a_header_is_refused(tmp_path):
    """Without the header the first sample would be read as a column name and silently lost."""
    path = tmp_path / "groups.tsv"
    path.write_text("A\tG00\nB\tG00\n")
    with pytest.raises(ValueError, match="sample<TAB>group"):
        grouping.read_groups(str(path))


def test_a_partition_the_user_supplied_keeps_its_own_group_names():
    """`--grouper none` writes back the names the partition came with, so the step is idempotent."""
    given = {"S1": "healthy", "S2": "healthy", "S3": "disease", "S4": "disease"}
    samples = ["S1", "S2", "S3", "S4"]
    groups = grouping.groups_from_labels(given, samples)
    assert grouping.group_names(groups, samples, given) == ["healthy", "disease"]
    assert grouping.group_labels(groups, samples, given) == [
        ("S1", "healthy"),
        ("S2", "healthy"),
        ("S3", "disease"),
        ("S4", "disease"),
    ]


def test_a_search_that_moved_samples_off_its_seed_drops_the_seeds_names():
    """The seed's names no longer describe the partition, so the numbered names are used."""
    given = {"S1": "healthy", "S2": "healthy", "S3": "disease", "S4": "disease"}
    samples = ["S1", "S2", "S3", "S4"]
    moved = grouping.group_names([[0, 2], [1, 3]], samples, given)
    assert moved == ["G00", "G01"]


def test_two_groups_that_would_share_a_supplied_name_fall_back_to_the_numbers():
    """One directory cannot hold two co-assemblies, so a colliding label is not carried over."""
    given = dict.fromkeys(["A", "B", "C", "D"], "site1")
    names = grouping.group_names([[0, 1], [2, 3]], ["A", "B", "C", "D"], given)
    assert names == ["G00", "G01"]


def test_a_group_name_that_cannot_be_a_directory_is_refused(tmp_path):
    """Group names become assembly directory names, so they are checked on the way in."""
    path = tmp_path / "groups.tsv"
    path.write_text("sample\tgroup\nA\tsite/1\n")
    with pytest.raises(ValueError, match="cannot be a directory name"):
        grouping.read_groups(str(path))


def test_a_sample_named_twice_in_a_group_table_is_refused(tmp_path):
    """The table folds to one entry per name, so a repeat would drop a read set unannounced."""
    path = tmp_path / "groups.tsv"
    path.write_text("sample\tgroup\nA\tG00\nB\tG00\nA\tG01\n")
    with pytest.raises(ValueError, match="more than once"):
        grouping.read_groups(str(path))


def test_two_samples_of_one_name_get_a_row_and_a_stats_label_each():
    """A label looked up by sample name reported two groups as one and lost the other.

    `collect_pairs` names a sample after its file, so two cohorts sharing accession basenames
    reach here as one name twice. Both tables are keyed on the group's position instead.
    """
    counts = np.array([[6, 6, 0], [0, 0, 6]], dtype=np.int32)
    matrix = _matrix(counts, samples=["A", "B", "A"])
    rows = grouping.stats_rows(matrix, [[0, 1], [2]], TH)
    assert [row["group"] for row in rows] == ["G00", "G01"]
    assert [row["members"] for row in rows] == ["A;B", "A"]
    assert grouping.group_labels([[0, 1], [2]], ["A", "B", "A"]) == [
        ("A", "G00"),
        ("B", "G00"),
        ("A", "G01"),
    ]


def test_the_rescued_column_is_the_only_reader_of_t_low():
    """What pooling bought a group: no member at t_low, the pool at t_pool.

    The objective counts what a group pools to t_pool whoever could already assemble it, so this
    is reported and not optimised. Summing it over groups is the dead end in the module header.
    """
    counts = np.array([[4, 4, 4], [20, 0, 0]], dtype=np.int32)
    # Row 0: nobody reaches t_low 5 alone, the three together reach 12, so it is rescued.
    # Row 1: sample 0 already holds it at 20, so pooling buys nothing for it.
    assert grouping.rescued_hashes(counts, [0, 1, 2], TH) == 1.0
    assert grouping.rescued_hashes(counts, [0], TH) == 0.0
    assert grouping.rescued_hashes(counts, [], TH) == 0.0
    # t_low is what changes the answer, and it changes nothing else.
    lower = grouping.Thresholds(t_low=3.0, t_pool=10.0)
    assert grouping.rescued_hashes(counts, [0, 1, 2], lower) == 0.0
    assert grouping.union_assemblable(counts, [[0, 1, 2]], lower) == grouping.union_assemblable(
        counts, [[0, 1, 2]], TH
    )
    rows = grouping.stats_rows(_matrix(counts), [[0, 1, 2]], TH)
    assert rows[0]["rescued_kmers"] == 1000
    assert grouping.stats_rows(_matrix(counts), [[0, 1, 2]], lower)[0]["rescued_kmers"] == 0


def test_a_matrix_over_the_memory_grant_is_refused_before_it_is_allocated(tmp_path):
    """The dense matrix is this step's own footprint, so the memory grant caps the cohort.

    Refused with the size it would need, rather than allocated and left to the kernel.
    """
    path = _sketch_zip(tmp_path / "sketches.zip", {"s1": {10: 5, 20: 5}, "s2": {30: 5}})
    with pytest.raises(grouping.SketchError, match="memory grant"):
        grouping.load_sketches(path, ksize=21, min_abund=2, max_bytes=4)
    # Room for 3 hashes x 2 samples x 4 bytes, and the matrix is built.
    matrix = grouping.load_sketches(path, ksize=21, min_abund=2, max_bytes=24)
    assert matrix.counts.shape == (3, 2)


def test_the_per_group_table_reports_what_each_group_adds_to_the_union():
    """A group whose content another group also pools contributes nothing to the union."""
    counts = np.array([[6, 6, 6, 6], [0, 0, 6, 6]], dtype=np.int32)
    rows = grouping.stats_rows(_matrix(counts), [[0, 1], [2, 3]], TH)
    assert [row["group"] for row in rows] == ["G00", "G01"]
    assert [row["samples"] for row in rows] == [2, 2]
    # Both groups assemble row 0; only the second also assembles row 1, so dropping the first
    # loses nothing and dropping the second loses one hash (1000 k-mers at scaled 1000).
    assert rows[0]["union_contribution_kmers"] == 0
    assert rows[1]["union_contribution_kmers"] == 1000
    assert rows[0]["distinct_kmers"] == 1000 and rows[1]["distinct_kmers"] == 2000
    assert rows[0]["members"] == "s0;s1"


def test_the_stats_table_is_written_with_its_declared_columns(tmp_path):
    counts = np.array([[6, 6]], dtype=np.int32)
    rows = grouping.stats_rows(_matrix(counts), [[0, 1]], TH)
    path = tmp_path / "grouping_stats.tsv"
    grouping.write_stats(str(path), rows)
    lines = path.read_text().splitlines()
    assert lines[0].split("\t") == list(grouping.STATS_COLUMNS)
    assert len(lines) == 2


def test_the_ceiling_column_is_written_in_the_shared_yes_no_vocabulary():
    """`fits_ceiling` is yes/no as MetaWrap2 writes them, and blank with no ceiling to answer."""
    counts = np.array([[6, 6, 6, 0], [0, 0, 6, 0]], dtype=np.int32)
    rows = grouping.stats_rows(_matrix(counts), [[0, 1], [2, 3]], TH, budget_hashes=1)
    # The first group holds one hash and the second two, so only the second breaches a ceiling
    # of one.
    assert [row["fits_ceiling"] for row in rows] == [utils.FLAG_YES, utils.FLAG_NO]
    read_back = [
        utils.parse_flag(
            row["fits_ceiling"], path="t", column="fits_ceiling", row=str(row["group"])
        )
        for row in rows
    ]
    assert read_back == [True, False]
    # Without a ceiling the cell states nothing, as for a measurement that was not made.
    unbounded = grouping.stats_rows(_matrix(counts), [[0, 1], [2, 3]], TH, budget_hashes=None)
    assert [row["fits_ceiling"] for row in unbounded] == ["", ""]
    assert utils.parse_flag("", path="t", column="fits_ceiling", row="G00") is None


# --- reading sketches ---------------------------------------------------------------------


def test_sketches_load_into_a_hash_by_sample_matrix(tmp_path):
    path = _sketch_zip(
        tmp_path / "sketches.zip",
        {"s1": {10: 7, 20: 3}, "s2": {20: 9, 30: 4}},
    )
    matrix = grouping.load_sketches(path, ksize=21, min_abund=2)
    assert matrix.samples == ["s1", "s2"]
    assert matrix.scaled == 1000 and matrix.ksize == 21
    assert list(matrix.hashes) == [10, 20, 30]
    assert matrix.counts.tolist() == [[7, 0], [3, 9], [0, 4]]
    # The k-mer totals are the sketch's own abundances, scaled back up.
    assert list(matrix.kmers_per_sample) == [10000, 13000]


def test_hashes_seen_once_are_dropped_per_sample_not_per_cohort(tmp_path):
    """A hash kept because one sample saw it twice keeps zero for the sample that saw it once.

    Error k-mers dominate the abundance-1 bin on real reads, so counting them would make
    sequencing error look like rescuable organisms.
    """
    path = _sketch_zip(tmp_path / "sketches.zip", {"s1": {10: 1}, "s2": {10: 5, 20: 1}})
    matrix = grouping.load_sketches(path, ksize=21, min_abund=2)
    assert list(matrix.hashes) == [10]
    assert matrix.counts.tolist() == [[0, 5]]


def test_an_abundance_free_sketch_is_refused_with_what_to_do(tmp_path):
    path = _sketch_zip(tmp_path / "sketches.zip", {"s1": {10: 1}}, abundances=False)
    with pytest.raises(grouping.SketchError, match="abund"):
        grouping.load_sketches(path, ksize=21, min_abund=2)


def test_asking_for_a_k_that_was_not_sketched_names_the_ones_that_were(tmp_path):
    path = _sketch_zip(tmp_path / "sketches.zip", {"s1": {10: 5}}, ksize=21)
    with pytest.raises(grouping.SketchError, match="k=21"):
        grouping.load_sketches(path, ksize=31, min_abund=2)


def test_division_keeps_splitting_past_a_sample_that_is_over_budget_on_its_own():
    """One huge sample must not stop the split of a group that can still be split.

    The heaviest group is the single sample 0, which cannot be split; the group {1, 2, 3} is also
    over the ceiling and can be. Stopping at the heaviest would leave it whole.
    """
    counts = np.zeros((7, 4), dtype=np.int32)
    counts[0:4, 0] = 10  # sample 0 alone holds four hashes
    counts[4, 1] = 10
    counts[5, 2] = 10
    counts[6, 3] = 10
    distance = np.array(
        [
            [0.0, 0.9, 0.9, 0.9],
            [0.9, 0.0, 0.1, 0.5],
            [0.9, 0.1, 0.0, 0.5],
            [0.9, 0.5, 0.5, 0.0],
        ]
    )
    groups = grouping.divide(counts, TH, 2, distance=distance)
    assert [0] in groups
    assert all(grouping.group_hashes(counts, g) <= 2 for g in groups if g != [0])
    assert sorted(i for g in groups for i in g) == [0, 1, 2, 3]


def test_a_pairwise_table_without_average_containment_has_it_derived(tmp_path):
    """branchwater before 0.9.14 writes no average_containment; it was zero-filled to distance 1."""
    # a holds 100 hashes, b 400, 50 shared: containments 0.5 and 0.125, union 450
    path = tmp_path / "pairwise.csv"
    path.write_text(
        "query_name,query_md5,match_name,match_md5,containment,max_containment,jaccard,"
        "intersect_hashes,ksize,scaled,moltype\n"
        "a,x,b,y,0.5,0.5,%r,50,31,1000,DNA\n" % (50 / 450)
    )
    pairs = grouping.read_pairwise(str(path))
    assert pairs[("a", "b")]["average_containment"] == pytest.approx(0.3125)
    distance = grouping.distance_matrix(pairs, ["a", "b"])
    assert distance[0][1] == pytest.approx(1 - 0.3125)


def test_a_similarity_the_table_does_not_have_is_named_not_zero_filled(tmp_path):
    path = tmp_path / "pairwise.csv"
    path.write_text("query_name,match_name,containment\na,b,0.5\n")
    pairs = grouping.read_pairwise(str(path))
    assert pairs[("a", "b")] == {"containment": 0.5}
    with pytest.raises(ValueError, match="average_containment"):
        grouping.distance_matrix(pairs, ["a", "b"])
