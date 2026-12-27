"""Tests for bin_refinement's two built-in consolidators and their algorithms in metawrap2.consolidation.

``refiner`` is the default: no completeness gate, ranking on CheckM2 completeness minus a weighted
CheckM2 contamination term, admission on novel sequence. ``strict-refiner`` is the method gated on
-c/-x, the default up to 2.1.6, and is what --contamination-weight and --near-threshold-margin
belong to; a test of those asks for it by name through `GATED`.

Also covers how --consolidator, its older spellings, --coverage-consolidator, --mw1-refinement and
the options only MetaWrap1's method uses select the method.

The algorithm tests use small synthetic bins and made-up scores with a known right answer. The
module tests run bin_refinement with CheckM replaced by a stand-in that scores a bin against the
genome it mostly comes from, so a union that joins two halves of a genome scores as complete.
"""

from __future__ import annotations

import itertools
import json
import os
import random
import re
import subprocess
import sys
from pathlib import Path

import pytest
from _banner import unbanner

from metawrap2 import checkm as checkm_mod
from metawrap2 import command, consolidation, scorecache
from metawrap2.constants import BIN_EXTENSION, CONTAMINATION_WEIGHT, STATS_SUFFIX
from metawrap2.io.seqio import contig_id, iter_fasta
from metawrap2.modules import _common, bin_refinement

#: Every contig is 100 kb, so a two-contig candidate clears the 200 kb floor and nothing reaches the
#: 20 Mb ceiling. The length window only matters in the test about it.
LEN = 100_000


def lengths_for(bins):
    return {c: LEN for contigs in bins.values() for c in contigs}


def as_bins(spec):
    return {name: frozenset(contigs) for name, contigs in spec.items()}


def pool_of(bins, operations=consolidation.OPERATIONS, lengths=None, **kwargs):
    return consolidation.build_candidates(bins, lengths or lengths_for(bins), operations, **kwargs)


def scored(pool, score_fn):
    """``{signature: (completeness, contamination)}`` from a function of kind and parents."""
    return {key: score_fn(c.kind, c.parents) for key, c in pool.items()}


def total(selection):
    return sum(s.score for s in selection.chosen)


def contig_sets(pool, kind=None):
    return {c.contigs for c in pool.values() if kind is None or c.kind == kind}


#: A chain: a overlaps b, b overlaps c, and a and c share nothing.
CHAIN = as_bins(
    {"a/bin1": {"c1", "c2", "c3"}, "b/bin1": {"c3", "c4", "c5"}, "c/bin1": {"c5", "c6", "c7"}}
)


def chain_scores(kind, parents):
    """The ends score 80 each, the middle 70 and any derived candidate 85 (weight 5, no
    contamination)."""
    if kind == consolidation.ORIGINAL:
        return (70.0, 0.0) if parents[0] == "b/bin1" else (80.0, 0.0)
    return (85.0, 0.0)


# --- candidate generation -----------------------------------------------------------------


def test_a_union_of_two_halves_of_a_genome_is_a_candidate():
    bins = as_bins({"a/bin1": {"c1", "c2", "c3"}, "b/bin1": {"c3", "c4", "c5"}})
    assert frozenset({"c1", "c2", "c3", "c4", "c5"}) in contig_sets(pool_of(bins), "union")


def test_an_intersection_only_pool_has_no_candidate_larger_than_an_input_bin():
    bins = as_bins({"a/bin1": {"c1", "c2", "c3", "c4"}, "b/bin1": {"c3", "c4", "c5", "c6"}})
    pool = pool_of(bins, ("intersection",))
    assert all(any(c <= b for b in bins.values()) for c in contig_sets(pool))
    assert contig_sets(pool, "intersection") == {frozenset({"c3", "c4"})}


def test_differences_are_candidates():
    bins = as_bins({"a/bin1": {"c1", "c2", "c3", "c4"}, "b/bin1": {"c3", "c4"}})
    pool = pool_of(bins, ("difference",))
    assert contig_sets(pool, "difference") == {frozenset({"c1", "c2"})}
    (diff,) = [c for c in pool.values() if c.kind == "difference"]
    # The bin the others are subtracted from comes first, then the clique.
    assert diff.parents == ("a/bin1", "a/bin1", "b/bin1")


def test_only_cliques_are_combined_so_a_chain_gives_no_union_of_its_ends():
    pool = pool_of(CHAIN, ("union",))
    unions = sorted(c.parents for c in pool.values() if c.kind == "union")
    assert unions == [("a/bin1", "b/bin1"), ("b/bin1", "c/bin1")]
    assert frozenset({"c1", "c2", "c3", "c5", "c6", "c7"}) not in contig_sets(pool)


def test_a_three_way_clique_is_combined():
    bins = as_bins(
        {"a/1": {"c1", "c2", "c3", "c6"}, "b/1": {"c2", "c3", "c7"}, "c/1": {"c1", "c3", "c8"}}
    )
    pool = pool_of(bins, ("union",))
    assert ("a/1", "b/1", "c/1") in [c.parents for c in pool.values()]


def test_cliques_match_filtering_every_combination():
    rng = random.Random(3)
    names = ["n%02d" % i for i in range(14)]
    adjacency = {n: set() for n in names}
    for a, b in itertools.combinations(names, 2):
        if rng.random() < 0.4:
            adjacency[a].add(b)
            adjacency[b].add(a)
    for size in (2, 3, 4):
        expected = [
            combo
            for combo in itertools.combinations(names, size)
            if all(y in adjacency[x] for x, y in itertools.combinations(combo, 2))
        ]
        assert list(consolidation.cliques(names, adjacency, size)) == expected


def test_the_length_window_drops_derived_candidates_and_keeps_input_bins():
    bins = as_bins({"a/bin1": {"c1", "c2"}, "b/bin1": {"c2", "c3"}})
    lengths = {"c1": 50_000, "c2": 50_000, "c3": 50_000}
    pool = pool_of(bins, lengths=lengths)
    assert sorted(c.kind for c in pool.values()) == [consolidation.ORIGINAL, consolidation.ORIGINAL]

    huge = {"c1": 8_000_000, "c2": 8_000_000, "c3": 8_000_000}
    pool = pool_of(bins, ("union",), lengths=huge)
    assert "union" not in {c.kind for c in pool.values()}, "24 Mb is above the 20 Mb ceiling"
    assert consolidation.MIN_LENGTH == checkm_mod.MIN_PLAUSIBLE_BIN_BP == 200_000
    assert consolidation.MAX_LENGTH == checkm_mod.MAX_PLAUSIBLE_BIN_BP == 20_000_000


def test_bins_sharing_under_a_tenth_of_the_smaller_bin_are_not_combined():
    bins = as_bins(
        {
            "a/bin1": {"c%d" % i for i in range(20)},
            "b/bin1": {"c0"} | {"d%d" % i for i in range(20)},
        }
    )
    lengths = lengths_for(bins)
    assert consolidation.MIN_OVERLAP_FRACTION == 0.10
    assert consolidation.overlap_graph(bins, lengths) == {}
    assert consolidation.overlap_graph(bins, lengths, min_overlap=0.0)


def test_bins_more_than_four_times_apart_in_length_are_not_combined():
    bins = as_bins({"a/big": {"c%d" % i for i in range(100)}, "b/small": {"c0", "c1", "c2"}})
    lengths = lengths_for(bins)
    assert consolidation.MAX_LENGTH_RATIO == 4.0
    assert consolidation.overlap_graph(bins, lengths) == {}
    assert consolidation.overlap_graph(bins, lengths, max_length_ratio=0)


def test_identical_contig_sets_are_kept_once_under_the_first_kind():
    """Two binners' identical bins are one candidate; a derived set equal to an input bin stays
    an input bin, so it gets the input-bin tiebreak and is not checked by the lookahead."""
    bins = as_bins(
        {
            "a/bin1": {"c1", "c2", "c3"},
            "b/bin1": {"c1", "c2", "c3"},
            "b/bin2": {"c1", "c2", "c3", "c4", "c5"},
        }
    )
    pool = pool_of(bins)
    assert len({c.contigs for c in pool.values()}) == len(pool)
    first = [c for c in pool.values() if c.contigs == frozenset({"c1", "c2", "c3"})]
    assert [(c.kind, c.parents) for c in first] == [(consolidation.ORIGINAL, ("a/bin1",))]
    # b/bin2 minus a/bin1 is {c4, c5}; the union with b/bin2 is b/bin2 itself.
    assert frozenset({"c4", "c5"}) in contig_sets(pool, "difference")
    assert "union" not in {c.kind for c in pool.values()}


def test_an_unknown_operation_is_refused():
    with pytest.raises(ValueError, match="unknown operation"):
        pool_of(CHAIN, ("merge",))


# --- selection ----------------------------------------------------------------------------


def test_selected_bins_share_no_contig():
    bins = as_bins(
        {"a/bin1": {"c1", "c2", "c3"}, "b/bin1": {"c2", "c3", "c4"}, "c/bin1": {"c7", "c8"}}
    )
    pool = pool_of(bins)
    result = consolidation.select(pool, {k: (95.0, 1.0) for k in pool}, 50, 10)
    seen = set()
    for picked in result.chosen:
        assert not picked.candidate.contigs & seen
        seen |= picked.candidate.contigs
    assert result.blocked > 0


def test_a_union_scoring_below_its_parent_is_not_selected():
    bins = as_bins({"a/bin1": {"c1", "c2"}, "b/bin1": {"c2", "c3"}})
    pool = pool_of(bins, ("union",))

    def score_fn(kind, parents):
        if kind == consolidation.ORIGINAL:
            return (90.0, 1.0) if parents[0] == "a/bin1" else (60.0, 1.0)
        return (95.0, 4.0)  # 75, below a/bin1's 85

    result = consolidation.select(pool, scored(pool, score_fn), 50, 10)
    assert [s.candidate.parents for s in result.chosen] == [("a/bin1",)]


def test_a_union_scoring_above_both_parents_is_selected():
    bins = as_bins({"a/bin1": {"c1", "c2"}, "b/bin1": {"c2", "c3"}})
    pool = pool_of(bins, ("union",))

    def score_fn(kind, _parents):
        return (50.0, 1.0) if kind == consolidation.ORIGINAL else (99.0, 1.0)

    result = consolidation.select(pool, scored(pool, score_fn), 40, 10)
    assert [s.candidate.kind for s in result.chosen] == ["union"]


def test_without_lookahead_one_union_displaces_two_disjoint_bins():
    """On the chain, the union of a and b holds the contig c needs, so it blocks a and c: 85
    against the 160 the input bins alone reach."""
    inter = pool_of(CHAIN, ("intersection",))
    union = pool_of(CHAIN, ("union",))
    base = consolidation.select(inter, scored(inter, chain_scores), 50, 10, lookahead=False)
    greedy = consolidation.select(union, scored(union, chain_scores), 50, 10, lookahead=False)
    assert sorted(s.candidate.parents for s in base.chosen) == [("a/bin1",), ("c/bin1",)]
    assert total(base) == 160
    assert [s.candidate.kind for s in greedy.chosen] == ["union"]
    assert total(greedy) == 85


def test_the_lookahead_refuses_that_union_and_keeps_the_two_bins():
    union = pool_of(CHAIN, ("union",))
    guarded = consolidation.select(union, scored(union, chain_scores), 50, 10, lookahead=True)
    assert total(guarded) == 160
    assert {s.candidate.kind for s in guarded.chosen} == {consolidation.ORIGINAL}
    assert guarded.rejected_by_lookahead == 2


def test_the_lookahead_packs_its_alternative_over_input_bins_and_intersections_only():
    """With every operation the pool also holds a competing union worth 85. Counting it as the
    alternative would let the first union through."""
    pool = pool_of(CHAIN)
    assert {"union", "difference"} <= {c.kind for c in pool.values()}

    def score_fn(kind, parents):
        if kind == "difference":
            return (10.0, 0.0)  # below -c, not considered
        return chain_scores(kind, parents)

    guarded = consolidation.select(pool, scored(pool, score_fn), 50, 10)
    assert total(guarded) == 160


def test_the_lookahead_takes_a_union_that_outscores_what_it_blocks():
    """The union of a and b blocks a and c. It is refused at 99 against 60 + 60 and taken at 99
    against 45 + 45."""
    union = pool_of(CHAIN, ("union",))

    def scores_with(original):
        def score_fn(kind, parents):
            if kind == consolidation.ORIGINAL:
                return (original, 0.0)
            return (99.0, 0.0) if parents == ("a/bin1", "b/bin1") else (41.0, 0.0)

        return scored(union, score_fn)

    refused = consolidation.select(union, scores_with(60.0), 40, 10)
    assert "union" not in {s.candidate.kind for s in refused.chosen}
    assert total(refused) == 120
    taken = consolidation.select(union, scores_with(45.0), 40, 10)
    assert taken.chosen[0].candidate.parents == ("a/bin1", "b/bin1")
    assert total(taken) == 99


def test_the_contamination_weight_changes_the_winner():
    bins = as_bins({"a/bin1": {"c1", "c2"}, "b/bin1": {"c1", "c2", "c3"}})
    pool = pool_of(bins, ())

    def score_fn(_kind, parents):
        return (80.0, 1.0) if parents[0] == "a/bin1" else (88.0, 2.8)

    scores = scored(pool, score_fn)
    at_5 = consolidation.select(pool, scores, 50, 10, weight=5)
    at_2 = consolidation.select(pool, scores, 50, 10, weight=2)
    assert [s.candidate.parents for s in at_5.chosen] == [("a/bin1",)]  # 75 against 74
    assert [s.candidate.parents for s in at_2.chosen] == [("b/bin1",)]  # 78 against 82.4
    assert consolidation.select(pool, scores, 50, 10).chosen == at_5.chosen
    assert CONTAMINATION_WEIGHT == 5.0


def test_a_candidate_scored_exactly_on_a_threshold_is_selected():
    """Inclusive on both bounds since 2.1.11, which is what `-c` and `-x` are documented to mean.

    These were strict here and inclusive in the post-consolidation cut, so a candidate at exactly
    `-c` or `-x` was selected by one reader and refused by the other. All three candidates below
    sit on or inside the request and all three are now taken.
    """
    bins = as_bins({"a/bin1": {"c1", "c2"}, "b/bin1": {"c5", "c6"}, "c/bin1": {"c8", "c9"}})
    pool = pool_of(bins, ())
    scores = scored(
        pool,
        lambda _k, p: {"a/bin1": (70.0, 1.0), "b/bin1": (90.0, 10.0), "c/bin1": (70.1, 9.9)}[p[0]],
    )
    result = consolidation.select(pool, scores, 70, 10)
    taken = {s.candidate.parents[0] for s in result.chosen}
    assert taken == {"a/bin1", "b/bin1", "c/bin1"}


def test_a_candidate_below_a_threshold_is_still_refused():
    """The bound moved by one scored value and not by a margin."""
    bins = as_bins({"a/bin1": {"c1", "c2"}, "b/bin1": {"c5", "c6"}})
    pool = pool_of(bins, ())
    scores = scored(pool, lambda _k, p: {"a/bin1": (69.9, 1.0), "b/bin1": (90.0, 10.1)}[p[0]])
    result = consolidation.select(pool, scores, 70, 10)
    assert [s.candidate.parents for s in result.chosen] == []


def test_ties_go_to_higher_n50_then_input_bins_then_signature():
    bins = as_bins({"a/bin1": {"c1", "c2"}, "b/bin1": {"c2", "c3"}})
    pool = pool_of(bins, ())
    flat = {k: (90.0, 1.0) for k in pool}

    def winner(lengths):
        result = consolidation.select(pool, flat, 50, 10, lengths=lengths)
        return [s.candidate.parents[0] for s in result.chosen]

    # The two bins overlap and score the same, so N50 decides which one is taken.
    assert winner({"c1": 300_000, "c2": 100_000, "c3": 150_000}) == ["a/bin1"]
    assert winner({"c1": 150_000, "c2": 100_000, "c3": 300_000}) == ["b/bin1"]
    # With no lengths the signature decides.
    assert winner(None) == [pool[min(pool)].parents[0]]

    # An input bin and a union with the same score and N50: the input bin is taken.
    lengths = {"x1": 150_000, "x2": 150_000, "y1": 150_000}
    bins = as_bins({"a/1": {"x1", "x2"}, "b/1": {"x2", "y1"}})
    pool = pool_of(bins, ("union",), lengths=lengths)
    keep = {k: (90.0, 1.0) for k, c in pool.items() if c.parents != ("b/1",)}
    assert {c.kind for k, c in pool.items() if k in keep} == {consolidation.ORIGINAL, "union"}
    result = consolidation.select(pool, keep, 50, 10, lengths=lengths, lookahead=False)
    assert [(s.candidate.kind, s.candidate.parents) for s in result.chosen] == [
        (consolidation.ORIGINAL, ("a/1",))
    ]


def test_input_order_does_not_change_the_pool_or_the_selection():
    rng = random.Random(11)
    contigs = ["k%03d" % i for i in range(60)]
    spec = {}
    for binner in "abc":
        shuffled = contigs[:]
        rng.shuffle(shuffled)
        for i in range(0, 60, 12):
            spec["%s/bin%d" % (binner, i)] = set(shuffled[i : i + 12 + rng.randint(0, 6)])
    bins = as_bins(spec)
    lengths = {c: 50_000 + 1000 * i for i, c in enumerate(contigs)}
    forward = consolidation.build_candidates(bins, lengths, min_overlap=0)
    backward = consolidation.build_candidates(
        dict(reversed(list(bins.items()))), lengths, min_overlap=0
    )
    assert list(forward.items()) == list(backward.items())
    scores = {k: (50 + int(k[:4], 16) % 50, int(k[4:6], 16) % 8) for k in forward}
    a = consolidation.select(forward, scores, 50, 10, lengths=lengths)
    b = consolidation.select(backward, scores, 50, 10, lengths=lengths)
    assert a == b and a.chosen


#: Builds a pool and selects from it, printing the result; run under two PYTHONHASHSEED values.
_DETERMINISM_SCRIPT = """
import json, random
from metawrap2 import consolidation
rng = random.Random(5)
contigs = ["contig_%d" % i for i in range(80)]
bins = {}
for binner in ("metabat2", "semibin2", "comebin"):
    order = contigs[:]
    rng.shuffle(order)
    for i in range(0, 80, 16):
        bins["%s/bin_%d" % (binner, i)] = frozenset(order[i : i + 16 + rng.randint(0, 8)])
lengths = {c: 40000 + 977 * i for i, c in enumerate(contigs)}
pool = consolidation.build_candidates(bins, lengths, min_overlap=0)
scores = {k: (50 + int(k[:4], 16) % 50, int(k[4:6], 16) % 8) for k in pool}
result = consolidation.select(pool, scores, 50, 10, lengths=lengths)
print(json.dumps({
    "pool": [[c.signature, c.kind, list(c.parents)] for c in pool.values()],
    "chosen": [s.candidate.signature for s in result.chosen],
    "counts": [result.blocked, result.rejected_by_lookahead],
}))
"""


def test_the_result_does_not_depend_on_the_hash_seed():
    src = str(Path(consolidation.__file__).parents[1])
    outputs = []
    for seed in ("0", "12345"):
        env = dict(os.environ, PYTHONHASHSEED=seed, PYTHONPATH=src)
        done = subprocess.run(
            [sys.executable, "-c", _DETERMINISM_SCRIPT],
            capture_output=True,
            text=True,
            check=True,
            env=env,
        )
        outputs.append(json.loads(done.stdout))
    assert outputs[0] == outputs[1]
    assert outputs[0]["chosen"]
    assert {kind for _sig, kind, _p in outputs[0]["pool"]} >= {"original", "union"}


# --- bin_refinement's default consolidator ---------------------------------------------------

CONTIGS = {"c%02d" % i: ("ACGT" * (50000 + i * 2500)) for i in range(1, 13)}
#: Two genomes. Both binners split the first one, at different places; the union of their halves
#: is the whole genome, which the default consolidator cannot produce.
GENOMES = {"g1": ["c01", "c02", "c03", "c04", "c05", "c06"], "g2": ["c07", "c08", "c09", "c10"]}
GENOME_OF = {c: g for g, members in GENOMES.items() for c in members}
BIN_SETS = {
    "A": {"bin.1": ["c01", "c02", "c03", "c04"], "bin.2": ["c07", "c08", "c09", "c10"]},
    "B": {"bin.1": ["c03", "c04", "c05", "c06"], "bin.2": ["c07", "c08", "c09", "c11"]},
}


def _truth_scores(contigs):
    """Completeness against the bin's main genome and contamination from the other contigs."""
    counts = {}
    for c in contigs:
        counts[GENOME_OF.get(c, "other")] = counts.get(GENOME_OF.get(c, "other"), 0) + 1
    main = max(sorted(g for g in counts if g != "other") or ["other"], key=counts.get)
    if main == "other":
        return 0.0, 100.0
    size = len(GENOMES[main])
    return 100.0 * counts[main] / size, 100.0 * (len(contigs) - counts[main]) / size / 4


def _fake_run_checkm(bins_dir, **kwargs):
    rows = []
    for name in sorted(os.listdir(bins_dir)):
        if not name.endswith(BIN_EXTENSION):
            continue
        path = os.path.join(bins_dir, name)
        records = list(iter_fasta(path))
        comp, cont = _truth_scores([contig_id(h) for h, _ in records])
        rows.append(
            [
                os.path.splitext(name)[0],
                "%.2f" % comp,
                "%.2f" % cont,
                "0.500",
                "Bacteria",
                str(max(len(s) for _, s in records)),
                str(sum(len(s) for _, s in records)),
            ]
        )
    stats_path = bins_dir + STATS_SUFFIX
    checkm_mod.write_stats(rows, stats_path)
    return stats_path


@pytest.fixture
def scored_dirs(monkeypatch):
    """Fake CheckM; returns the list of bin directories it was run on."""
    calls = []

    def counting(bins_dir, **kwargs):
        calls.append(os.path.basename(bins_dir))
        return _fake_run_checkm(bins_dir, **kwargs)

    monkeypatch.setattr(bin_refinement._checkm, "run_checkm", counting)
    monkeypatch.setattr(checkm_mod, "run_checkm", counting)
    monkeypatch.setattr(_common, "_require_env_manager", lambda env: None)
    return calls


def _inputs(root):
    dirs = []
    for letter in "AB":
        directory = root / ("binner_%s" % letter)
        directory.mkdir(parents=True, exist_ok=True)
        for bin_name, contigs in BIN_SETS[letter].items():
            with open(directory / ("%s.fa" % bin_name), "w") as fh:
                fh.writelines(">%s\n%s\n" % (c, CONTIGS[c]) for c in contigs)
        dirs.append(str(directory))
    return dirs


def _run(root, extra=(), resume=False, out_name="refined"):
    dirs = _inputs(root)
    out = root / out_name
    argv = ["-o", str(out), "-t", "1", "-m", "8", "-c", "50", "-x", "10", "--skip-gunc"]
    argv += ["-A", dirs[0], "-B", dirs[1], *extra]
    command.set_resume(resume)
    try:
        assert bin_refinement.main(argv) == 0
    finally:
        command.set_resume(False)
    return str(out)


def _final_bins(out):
    final = os.path.join(out, "metawrap_50_10_bins")
    return {
        name: sorted(contig_id(h) for h, _ in iter_fasta(os.path.join(final, name)))
        for name in sorted(os.listdir(final))
    }


def _layout(out):
    """Every path in the output except work_files and .metawrap2."""
    found = set()
    for root, dirs, files in os.walk(out):
        rel = os.path.relpath(root, out)
        if rel.split(os.sep)[0] in ("work_files", ".metawrap2"):
            continue
        found.update(os.path.normpath(os.path.join(rel, f)) for f in files + dirs)
    # Bin numbers differ between consolidators; the names and files around them do not.
    return {re.sub(r"bin_\d+", "bin_N", p) for p in found}


def test_the_default_joins_two_halves_of_a_genome_that_mw1_refinement_cannot(tmp_path, scored_dirs):
    out = _run(tmp_path / "default")
    final = _final_bins(out)
    assert sorted(final.values()) == [GENOMES["g1"], GENOMES["g2"]]

    work = os.path.join(out, "work_files")
    with open(os.path.join(work, bin_refinement.CONSOLIDATED_BINS_FILE)) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh]
    assert rows[0] == [
        "bin",
        "kind",
        "parents",
        "completeness",
        "contamination",
        "score",
        "tier",
        "candidate",
    ]
    assert [(r[0], r[1], r[2], r[3]) for r in rows[1:]] == [
        # Both score 100; the second genome's contigs are longer, so its N50 is higher.
        ("bin_001", "original", "binsA/bin.2", "100.00"),
        ("bin_002", "union", "binsA/bin.1,binsB/bin.1", "100.00"),
    ]
    # Derived candidates are scored as their own bin sets, beside the input sets.
    assert {"binsA", "binsB", "bins_candidates_union"} <= set(scored_dirs)
    assert not any(d.startswith("binsAB") for d in os.listdir(work))
    assert not os.path.isdir(os.path.join(work, "binsM"))

    # The final stats table has the default's header and the same columns.
    with open(os.path.join(out, "metawrap_50_10_bins" + STATS_SUFFIX)) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        body = [line.split("\t") for line in fh]
    assert header[: len(checkm_mod.STATS_HEADER)] == list(checkm_mod.STATS_HEADER)
    assert [r[0] for r in body] == ["bin_001", "bin_002"] and body[0][1] == "100.00"

    # --skip-refinement keeps the MetaWrap1 run fast; its bins are still subsets of input bins.
    mw1 = _run(tmp_path / "mw1", ["--mw1-refinement", "--skip-refinement"])
    assert max(len(c) for c in _final_bins(mw1).values()) < len(GENOMES["g1"])
    assert _layout(out) == _layout(mw1)
    # The method is recorded even when --skip-refinement leaves no refine step to recognise it
    # by, so a resume without --mw1-refinement cannot continue this run as the default.
    with open(os.path.join(mw1, "work_files", bin_refinement.CONSOLIDATOR_FILE)) as fh:
        assert fh.read().strip() == bin_refinement.MW1_CONSOLIDATOR


def test_a_resumed_run_rescores_nothing_and_gives_the_same_bins(tmp_path, scored_dirs):
    out = _run(tmp_path)
    before = _final_bins(out)
    del scored_dirs[:]
    _run(tmp_path, resume=True)
    assert scored_dirs == []
    assert _final_bins(out) == before


def test_the_weight_reaches_the_selection_and_the_record(tmp_path, scored_dirs):
    """--contamination-weight belongs to the gated method, so the run asks for it by name."""
    out = _run(tmp_path, ["--consolidator", "strict-refiner", "--contamination-weight", "2"])
    with open(os.path.join(out, "metawrap2.log")) as fh:
        assert "at contamination weight 2;" in fh.read()
    with open(os.path.join(out, "run_config.json")) as fh:
        text = fh.read()
    assert '"contamination_weight": 2.0' in text and '"consolidator": "strict-refiner"' in text


def test_a_second_weight_reuses_every_score_from_the_shared_cache(tmp_path, monkeypatch):
    db = tmp_path / "uniref100.KO.1.dmnd"
    db.write_text("db")
    config = tmp_path / "metawrap2.toml"
    config.write_text(
        '[settings]\nuse_conda_envs = false\nscore_cache_dir = "%s"\n\n[databases]\n'
        'CHECKM2DB = "%s"\n' % (tmp_path / "cache", db)
    )
    monkeypatch.setenv("METAWRAP2_CONFIG", str(config))
    monkeypatch.setattr(scorecache, "tool_version", lambda *a: "checkm2=1.1.0=b")
    calls = []

    def counting(bins_dir, **kwargs):
        calls.append(os.path.basename(bins_dir))
        return _fake_run_checkm(bins_dir, **kwargs)

    monkeypatch.setattr(checkm_mod, "run_checkm", counting)
    monkeypatch.setattr(_common, "_require_env_manager", lambda env: None)

    gated = ["--consolidator", "strict-refiner"]
    first = _run(tmp_path / "w5", [*gated, "--checkm-jobs", "3"])
    assert calls
    del calls[:]
    second = _run(tmp_path / "w2", [*gated, "--contamination-weight", "2"])
    assert calls == [], "the pool is the same, so every candidate was scored by the first run"
    assert _final_bins(first) == _final_bins(second)


def _resolved(extra, capsys=None):
    """What resolve_consolidator makes of *extra*, and the note it printed."""
    args = bin_refinement._parse_args(["-o", "o", "-A", "a", "-B", "b", *extra])
    chosen = bin_refinement.resolve_consolidator(args)
    said = capsys.readouterr().out if capsys is not None else ""
    return chosen, args, " ".join(said.split())


def test_no_flag_gives_the_default_with_no_note(capsys):
    chosen, args, said = _resolved([], capsys)
    assert chosen == "refiner" == bin_refinement.DEFAULT_CONSOLIDATOR
    assert args.contamination_weight == CONTAMINATION_WEIGHT
    assert args.refine_combinations == bin_refinement.DEFAULT_COMBINATIONS
    assert "older name" not in said and "applies to" not in said


@pytest.mark.parametrize(
    "extra, chosen, note",
    [
        (["--consolidator", "refiner"], "refiner", None),
        (["--consolidator", "strict-refiner"], "strict-refiner", None),
        (["--consolidator", "dastool"], "dastool", None),
        (["--mw1-refinement"], "metawrap1", None),
        # Every spelling these methods have had, each still accepted with a one-line note.
        (["--consolidator", "coverage"], "refiner", "older name; using --consolidator refiner"),
        (["--consolidator", "default"], "refiner", "older name; using --consolidator refiner"),
        (
            ["--consolidator", "metawrap2"],
            "strict-refiner",
            "older name; using --consolidator strict-refiner",
        ),
        (
            ["--consolidator", "strict"],
            "strict-refiner",
            "older name; using --consolidator strict-refiner",
        ),
        (
            ["--consolidator", "hybrid"],
            "strict-refiner",
            "older name; using --consolidator strict-refiner",
        ),
        (["--consolidator", "metawrap"], "metawrap1", "older name; using --mw1-refinement"),
        (["--consolidator", "metawrap", "--mw1-refinement"], "metawrap1", "older name"),
    ],
)
def test_consolidator_names_and_aliases(capsys, extra, chosen, note):
    got, _args, said = _resolved(extra, capsys)
    assert got == chosen
    if note:
        assert note in said
    else:
        assert "older name" not in said


def test_every_alias_resolves_and_none_of_them_is_an_error(capsys):
    """A published run request uses the old spellings, so each one has to keep running.

    The table is read from the module rather than repeated here, so a new alias is covered by this
    test the moment it is added.
    """
    for alias, method in bin_refinement.CONSOLIDATOR_ALIASES.items():
        got, _args, _said = _resolved(["--consolidator", alias], capsys)
        assert got == method, alias
    assert set(bin_refinement.CONSOLIDATOR_ALIASES.values()) == {
        bin_refinement.REFINER_CONSOLIDATOR,
        bin_refinement.STRICT_CONSOLIDATOR,
        bin_refinement.MW1_CONSOLIDATOR,
    }


def test_the_old_flag_spellings_parse_to_the_new_ones():
    """The three renamed flags keep their former spellings, writing the same namespace."""
    base = ["-o", "o", "-A", "a"]
    old = bin_refinement._parse_args(
        base
        + ["--coverage-protect", "--coverage-max-covered", "0.5", "--coverage-min-length", "1000"]
    )
    new = bin_refinement._parse_args(
        base + ["--max-recall", "--max-covered", "0.5", "--min-bin-length", "1000"]
    )
    assert (old.max_recall, old.max_covered, old.min_bin_length) == (True, 0.5, 1000)
    assert (new.max_recall, new.max_covered, new.min_bin_length) == (
        old.max_recall,
        old.max_covered,
        old.min_bin_length,
    )
    plain = bin_refinement._parse_args(base)
    assert (plain.max_recall, plain.max_covered, plain.min_bin_length) == (
        False,
        0.20,
        bin_refinement.REFINER_MIN_BIN_LENGTH,
    )


@pytest.mark.parametrize(
    "extra, flag",
    [
        (["--skip-checkm"], "--skip-checkm"),
        (["--skip-refinement"], "--skip-refinement"),
        (["--skip-consolidation"], "--skip-consolidation"),
        (["--refine-combinations", "pairs"], "--refine-combinations"),
        (["--keep-ambiguous"], "--keep-ambiguous"),
        (["--remove-ambiguous"], "--remove-ambiguous"),
    ],
)
def test_an_option_only_mw1_uses_falls_back_to_it_with_a_note(capsys, extra, flag):
    chosen, _args, said = _resolved(extra, capsys)
    assert chosen == bin_refinement.MW1_CONSOLIDATOR
    assert "%s applies to MetaWrap1's refinement, so this run uses it" % flag in said
    # With --mw1-refinement given, there is nothing to say.
    chosen, _args, said = _resolved(extra + ["--mw1-refinement"], capsys)
    assert chosen == bin_refinement.MW1_CONSOLIDATOR and "applies to" not in said


@pytest.mark.parametrize(
    "extra, message",
    [
        (
            ["--consolidator", "strict-refiner", "--skip-checkm"],
            "strict-refiner and --skip-checkm cannot",
        ),
        (["--consolidator", "hybrid", "--skip-refinement"], "strict-refiner and --skip-refinement"),
        (["--consolidator", "strict-refiner", "--keep-ambiguous"], "and --keep-ambiguous cannot"),
        (
            ["--consolidator", "strict-refiner", "--refine-combinations", "all"],
            "--refine-combinations",
        ),
        (["--mw1-refinement", "--consolidator", "dastool"], "--consolidator dastool cannot"),
        (
            ["--mw1-refinement", "--consolidator", "strict-refiner"],
            "--consolidator strict-refiner cannot",
        ),
        (
            ["--mw1-refinement", "--contamination-weight", "2"],
            "--contamination-weight cannot be used with --mw1-refinement",
        ),
        (
            ["--skip-refinement", "--contamination-weight", "2"],
            "--contamination-weight cannot be used with --mw1-refinement",
        ),
        (
            ["--consolidator", "dastool", "--contamination-weight", "2"],
            "--contamination-weight cannot be used with --consolidator dastool",
        ),
    ],
)
def test_conflicting_options_are_refused(capsys, extra, message):
    with pytest.raises(SystemExit):
        _resolved(extra)
    captured = capsys.readouterr()
    assert message in " ".join((captured.out + captured.err).replace("*", " ").split())


def test_the_old_names_are_accepted_but_not_listed(capsys):
    with pytest.raises(SystemExit):
        bin_refinement._parse_args(["-h"])
    text = capsys.readouterr().out
    assert "{refiner,strict-refiner,dastool}" in text and "--mw1-refinement" in text
    choices = text.split("--consolidator", 1)[1].split("--mw1-refinement", 1)[0]
    for alias in bin_refinement.CONSOLIDATOR_ALIASES:
        assert alias not in choices, alias
    # The current spelling of each renamed flag is advertised; the former one is not.
    for flag in ("--max-recall", "--max-covered", "--min-bin-length"):
        assert flag in text, flag
    for flag in (
        "--coverage-consolidator",
        "--coverage-protect",
        "--coverage-max-covered",
        "--coverage-min-length",
    ):
        assert flag not in text, flag
    with pytest.raises(SystemExit):
        bin_refinement._parse_args(["-o", "o", "-A", "a", "--consolidator", "nonsense"])
    assert "invalid choice" in capsys.readouterr().err


def test_dastool_still_needs_an_assembly_and_the_default_does_not(tmp_path, scored_dirs, capsys):
    with pytest.raises(SystemExit):
        _run(tmp_path, ["--consolidator", "dastool"])
    captured = capsys.readouterr()
    assert "needs -a/--assembly" in captured.out + captured.err
    args = bin_refinement._parse_args(["-o", "o", "-A", "a"])
    assert args.assembly is None and args.consolidator is None


def test_a_mw1_run_cannot_be_resumed_with_the_default_and_the_reverse(
    tmp_path, scored_dirs, capsys
):
    # A MetaWrap1 run from before the method was recorded is known by its finished
    # Binning_refiner step.
    from argparse import Namespace

    from metawrap2.checkpoint import Checkpoint

    old = str(tmp_path / "old")
    Checkpoint(old, resume=False).done("refine")
    resumed = Checkpoint(old, resume=True)
    with pytest.raises(SystemExit):
        bin_refinement._check_resumed_consolidator(
            old, Namespace(consolidator="strict-refiner"), resumed
        )
    captured = capsys.readouterr()
    assert "started with MetaWrap1's refinement" in unbanner(captured.out + captured.err)
    bin_refinement._check_resumed_consolidator(old, Namespace(consolidator="metawrap1"), resumed)
    # Resuming it as what it is records the method, so the next resume needs no checkpoint to
    # recognise it by.
    with open(os.path.join(old, "work_files", bin_refinement.CONSOLIDATOR_FILE)) as fh:
        assert fh.read().strip() == bin_refinement.MW1_CONSOLIDATOR

    _run(tmp_path / "new")
    with pytest.raises(SystemExit):
        _run(tmp_path / "new", ["--mw1-refinement"], resume=True)
    captured = capsys.readouterr()
    assert "started with --consolidator refiner" in unbanner(captured.out + captured.err)


def test_one_bin_set_says_that_the_final_cut_is_not_the_methods_own(tmp_path, scored_dirs, capsys):
    """Both candidate-pool branches need two sets, so one set is cut at -c after all.

    The counts are then not comparable with a multi-set sample's, which is worth a line in the
    log: drop_empty_bin_sets relabels a two-binner run whose second binner found nothing as a
    single set, so a cohort reaches this without anyone asking for it.
    """
    root = tmp_path / "one_set"
    dirs = _inputs(root)
    out = root / "refined"
    argv = ["-o", str(out), "-t", "1", "-m", "8", "-c", "50", "-x", "10", "--skip-gunc"]
    assert bin_refinement.main(argv + ["-b", dirs[0]]) == 0
    said = unbanner(" ".join(capsys.readouterr()))
    assert "only one bin set" in said and "does not gate on -c" in said, said


def test_a_mw1_run_that_skipped_refinement_is_still_recognised_on_resume(
    tmp_path, scored_dirs, capsys
):
    """--skip-refinement sets no refine checkpoint.

    That used to leave nothing to recognise the method by, so a resume without --mw1-refinement
    continued the run as the default refiner and cut the inherited bins on contamination alone.
    """
    root = tmp_path / "mw1_no_refine"
    _run(root, ["--mw1-refinement", "--skip-refinement"])
    capsys.readouterr()
    with pytest.raises(SystemExit):
        _run(root, resume=True)
    said = unbanner(" ".join(capsys.readouterr()))
    assert "started with MetaWrap1's refinement" in said, said


@pytest.mark.parametrize(
    "recorded, resumes_as, refuses",
    [
        ("coverage", "refiner", "strict-refiner"),
        ("metawrap2", "strict-refiner", "refiner"),
        ("hybrid", "strict-refiner", "refiner"),
        ("refiner", "refiner", "strict-refiner"),
        ("strict-refiner", "strict-refiner", "refiner"),
    ],
)
def test_a_run_recorded_under_an_older_name_still_resumes(
    tmp_path, capsys, recorded, resumes_as, refuses
):
    """A run started before the rename recorded the name of the day; --resume maps it forward.

    Without this, every run in flight at the rename would refuse to continue under its own method.
    The mapping only renames: resuming as the other method is still refused.
    """
    from argparse import Namespace

    from metawrap2.checkpoint import Checkpoint

    out = str(tmp_path / recorded)
    work = os.path.join(out, "work_files")
    os.makedirs(work)
    with open(os.path.join(work, bin_refinement.CONSOLIDATOR_FILE), "w") as fh:
        fh.write(recorded + "\n")
    Checkpoint(out, resume=False).done("candidate_pool")
    resumed = Checkpoint(out, resume=True)

    bin_refinement._check_resumed_consolidator(out, Namespace(consolidator=resumes_as), resumed)
    with pytest.raises(SystemExit):
        bin_refinement._check_resumed_consolidator(out, Namespace(consolidator=refuses), resumed)
    said = unbanner(" ".join(capsys.readouterr()))
    assert "was started with --consolidator %s" % resumes_as in said, said
    # The file is left as the run wrote it, so it stays the record of what that run was.
    with open(os.path.join(work, bin_refinement.CONSOLIDATOR_FILE)) as fh:
        assert fh.read().strip() == recorded


def _toy_pool():
    """Four input bins over disjoint-ish contigs, with scores that straddle a 90/5 request."""
    import metawrap2.consolidation as c

    bins = {
        "a": ["c1", "c2", "c3"],  # 95.0 / 1.0 -> meets 90/5
        "b": ["c4", "c5"],  # 89.4 / 1.0 -> only inside a 10,5 margin
        "c": ["c6"],  # 70.0 / 1.0 -> outside even the margin
        "d": ["c7", "c8"],  # 92.0 / 7.0 -> only inside the margin, on contamination
    }
    pool = {}
    for name, contigs in bins.items():
        cand = c.Candidate(
            contigs=frozenset(contigs), kind=c.ORIGINAL, parents=(name,), signature=name
        )
        pool[name] = cand
    scores = {"a": (95.0, 1.0), "b": (89.4, 1.0), "c": (70.0, 1.0), "d": (92.0, 7.0)}
    return pool, scores


def test_a_margin_admits_near_threshold_bins_and_marks_their_tier():
    import metawrap2.consolidation as c

    pool, scores = _toy_pool()
    plain = c.select(pool, scores, 90.0, 5.0)
    assert [s.candidate.signature for s in plain.chosen] == ["a"]

    widened = c.select(pool, scores, 90.0, 5.0, completeness_margin=10.0, contamination_margin=5.0)
    picked = {s.candidate.signature: s.tier for s in widened.chosen}
    assert picked == {"a": 0, "b": 1, "d": 1}, picked
    assert "c" not in picked, "a bin outside the margin is still discarded"


def test_the_requested_tier_is_exactly_what_no_margin_returns():
    """The point of the tier sort: a margin can only add bins, never change the primary output."""
    import metawrap2.consolidation as c

    pool, scores = _toy_pool()
    plain = c.select(pool, scores, 90.0, 5.0)
    widened = c.select(pool, scores, 90.0, 5.0, completeness_margin=10.0, contamination_margin=5.0)
    tier0 = [s for s in widened.chosen if s.tier == 0]
    assert [s.candidate.signature for s in tier0] == [s.candidate.signature for s in plain.chosen]
    assert [s.score for s in tier0] == [s.score for s in plain.chosen]


def test_a_margin_bin_cannot_take_a_contig_a_requested_bin_wanted():
    """A near-threshold bin that overlaps a requested bin loses, however high it would score."""
    import metawrap2.consolidation as c

    small = c.Candidate(contigs=frozenset(["c1"]), kind=c.ORIGINAL, parents=("hi",), signature="hi")
    big = c.Candidate(
        contigs=frozenset(["c1", "c2", "c3", "c4"]),
        kind=c.ORIGINAL,
        parents=("near",),
        signature="near",
    )
    pool = {"hi": small, "near": big}
    # the near-threshold bin scores far higher, so only the tier can keep it from winning
    scores = {"hi": (90.5, 0.0), "near": (89.9, 0.0)}
    out = c.select(pool, scores, 90.0, 5.0, completeness_margin=10.0, contamination_margin=5.0)
    assert [s.candidate.signature for s in out.chosen] == ["hi"]


def test_zero_margins_are_the_same_as_no_margin():
    import metawrap2.consolidation as c

    pool, scores = _toy_pool()
    a = c.select(pool, scores, 90.0, 5.0)
    b = c.select(pool, scores, 90.0, 5.0, completeness_margin=0.0, contamination_margin=0.0)
    assert [x.candidate.signature for x in a.chosen] == [x.candidate.signature for x in b.chosen]


#: A third genome both binners only partially recover, on contigs no other bin touches, so its
#: best candidate sits between the requested and the widened completeness and nothing blocks it.
PARTIAL = {"g3": ["c13", "c14", "c15", "c16", "c17", "c18"]}


def _inputs_with_a_partial_genome(root):
    """binsA and binsB as usual, plus one bin each holding 4 of g3's 6 contigs."""
    for name, contigs in PARTIAL.items():
        GENOMES.setdefault(name, contigs)
        for c in contigs:
            CONTIGS.setdefault(c, "ACGT" * 60000)
            GENOME_OF.setdefault(c, name)
    dirs = []
    for letter, extra_bin in (("A", ["c13", "c14", "c15", "c16"]), ("B", ["c13", "c14", "c15"])):
        directory = root / ("partial_%s" % letter)
        directory.mkdir(parents=True, exist_ok=True)
        bins = dict(BIN_SETS[letter])
        bins["bin.9"] = extra_bin
        for bin_name, contigs in bins.items():
            with open(directory / ("%s.fa" % bin_name), "w") as fh:
                fh.writelines(">%s\n%s\n" % (c, CONTIGS[c]) for c in contigs)
        dirs.append(str(directory))
    return dirs


#: --consolidator strict-refiner spelled out. The gated method stopped being the default after
#: 2.1.6, so a test of -c/-x gating, of --contamination-weight or of the near-threshold tier has to
#: ask for it by name instead of relying on the default.
GATED = ["--consolidator", "strict-refiner"]


def _run_at(root, comp, cont, extra=(), out_name="strict"):
    """Run a consolidator at explicit thresholds and return (out dir, final dir)."""
    dirs = _inputs_with_a_partial_genome(root)
    out = root / out_name
    argv = ["-o", str(out), "-t", "1", "-m", "8", "-c", str(comp), "-x", str(cont), "--skip-gunc"]
    argv += ["-A", dirs[0], "-B", dirs[1], *extra]
    assert bin_refinement.main(argv) == 0
    final = os.path.join(str(out), "metawrap_%d_%d_bins" % (comp, cont))
    return str(out), final


def test_a_near_threshold_bin_survives_to_the_output_directory(tmp_path, scored_dirs):
    """The margin is worthless if a later filter deletes what it admitted.

    The post-dereplication cleanup re-scores the consolidated bins and removes any that now fail
    the thresholds. Applied at the requested thresholds it deletes every near-threshold bin by
    construction, so the flag parses, tiers and selects correctly and then has no effect at all.
    This test fails if that filter stops honouring the margin.
    """
    _, strict_dir = _run_at(tmp_path, 90, 5, extra=GATED, out_name="strict")
    strict = sorted(f for f in os.listdir(strict_dir) if f.endswith(BIN_EXTENSION))

    _, margin_dir = _run_at(
        tmp_path, 90, 5, extra=[*GATED, "--near-threshold-margin", "30,5"], out_name="margin"
    )
    kept = sorted(f for f in os.listdir(margin_dir) if f.endswith(BIN_EXTENSION))

    assert len(kept) > len(strict), (
        "the margin admitted bins that a later filter then deleted: %d kept against %d without "
        "the margin" % (len(kept), len(strict))
    )


def test_the_output_stats_keep_the_near_threshold_bins_too(tmp_path, scored_dirs):
    """A bin on disk with no row in the stats file would be invisible to every downstream step."""
    _, margin_dir = _run_at(
        tmp_path, 90, 5, extra=[*GATED, "--near-threshold-margin", "30,5"], out_name="margin"
    )
    on_disk = {os.path.splitext(f)[0] for f in os.listdir(margin_dir) if f.endswith(BIN_EXTENSION)}
    with open(margin_dir + STATS_SUFFIX) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh][1:]
    scored = {r[0] for r in rows if r}
    assert on_disk == scored, "bins on disk and rows in the stats file disagree"
    assert any(float(r[1]) < 90 for r in rows if r), "no near-threshold bin reached the stats file"


def _stats_rows(stats_path):
    with open(stats_path) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    return rows[0], rows[1:]


def test_the_delivered_stats_name_the_tier_of_every_bin(tmp_path, scored_dirs):
    """A consumer reading only the delivered stats must be able to drop the extra tier.

    Without a `tier` column the distinction lives only in work_files/consolidated_bins.tsv, which
    nothing downstream reads, so a near-threshold bin is indistinguishable from a requested one.
    """
    _, margin_dir = _run_at(
        tmp_path, 90, 5, extra=[*GATED, "--near-threshold-margin", "30,5"], out_name="margin"
    )
    header, rows = _stats_rows(margin_dir + STATS_SUFFIX)
    assert bin_refinement.TIER_COLUMN in header, header
    at = header.index(bin_refinement.TIER_COLUMN)
    tiers = {r[0]: r[at] for r in rows}
    assert tiers, "no rows in the delivered stats"
    assert set(tiers.values()) <= {
        bin_refinement.REQUESTED_TIER,
        bin_refinement.NEAR_THRESHOLD_TIER,
    }, tiers
    assert bin_refinement.NEAR_THRESHOLD_TIER in tiers.values(), (
        "no bin is marked near_threshold, so the column cannot be used to drop the extra tier: %s"
        % tiers
    )
    # Every bin the column calls requested meets the thresholds that were asked for; every bin it
    # calls near_threshold does not. That is the claim the column makes.
    comp_at, cont_at = header.index("completeness"), header.index("contamination")
    for row in rows:
        meets = float(row[comp_at]) > 90 and float(row[cont_at]) < 5
        if row[at] == bin_refinement.REQUESTED_TIER:
            assert meets, "a requested bin does not meet the thresholds: %s" % row
        else:
            assert not meets, "a near_threshold bin meets the thresholds: %s" % row


def test_a_run_without_a_margin_has_no_tier_column(tmp_path, scored_dirs):
    """Nothing to distinguish, so nothing is added: the stats format is unchanged by default."""
    _, strict_dir = _run_at(tmp_path, 90, 5, extra=GATED, out_name="plain")
    header, _ = _stats_rows(strict_dir + STATS_SUFFIX)
    assert bin_refinement.TIER_COLUMN not in header, header


def test_annotating_tiers_twice_does_not_append_the_column_twice(tmp_path):
    """--resume re-runs the final steps; the column is overwritten, not duplicated."""
    stats = tmp_path / "bins.stats.tsv"
    stats.write_text("bin\tcompleteness\tcontamination\nbin_001\t95.0\t1.0\nbin_002\t88.0\t1.0\n")
    tiers = {"bin_002": bin_refinement.NEAR_THRESHOLD_TIER}
    assert bin_refinement.annotate_tier(str(stats), tiers) == 2
    assert bin_refinement.annotate_tier(str(stats), tiers) == 2
    header, rows = _stats_rows(str(stats))
    assert header.count(bin_refinement.TIER_COLUMN) == 1, header
    at = header.index(bin_refinement.TIER_COLUMN)
    assert [r[at] for r in rows] == [
        bin_refinement.REQUESTED_TIER,
        bin_refinement.NEAR_THRESHOLD_TIER,
    ]


def test_the_reported_tier_split_is_counted_from_the_table_it_annotated(tmp_path):
    """The near_threshold half of the reported split used to be counted over the bin files, so it
    disagreed with the row count whenever the directory and the table did."""
    stats = tmp_path / "bins.stats.tsv"
    stats.write_text("bin\tcompleteness\tcontamination\nbin_001\t95.0\t1.0\nbin_002\t88.0\t1.0\n")
    tiers = {"bin_002": bin_refinement.NEAR_THRESHOLD_TIER, "bin_404": "near_threshold"}
    n = bin_refinement.annotate_tier(str(stats), tiers)
    near = bin_refinement.count_tier(str(stats), bin_refinement.NEAR_THRESHOLD_TIER)
    assert (n, near) == (2, 1), "bin_404 is in no row, so it is in neither half"
    assert bin_refinement.count_tier(str(stats), bin_refinement.REQUESTED_TIER) == n - near


def test_the_refiner_delivers_bins_below_the_requested_completeness(tmp_path, scored_dirs):
    """`-c` is deliberately not a gate under this method, and the output has to show that.

    The point of the method is that a gate on the candidate pool deletes a genome before it can be
    chosen whenever the estimator misjudges its only good bin. If the delivered set still held only
    bins above `-c`, the flag would be doing nothing.
    """
    _, strict_dir = _run_at(tmp_path, 90, 5, extra=GATED, out_name="gated")
    _, cov_dir = _run_at(tmp_path, 90, 5, extra=["--consolidator", "refiner"], out_name="refiner")
    header, rows = _stats_rows(cov_dir + STATS_SUFFIX)
    comp_at = header.index("completeness")
    assert rows, "the refiner delivered no bins"
    assert any(
        float(r[comp_at]) < 90 for r in rows
    ), "every delivered bin meets -c, so the gate is still being applied: %s" % [
        r[comp_at] for r in rows
    ]
    gated = len([f for f in os.listdir(strict_dir) if f.endswith(BIN_EXTENSION)])
    kept = len([f for f in os.listdir(cov_dir) if f.endswith(BIN_EXTENSION)])
    assert kept >= gated, "%d bins against the gated run's %d" % (kept, gated)


def test_the_refiners_flags_are_refused_where_they_would_be_ignored(tmp_path, scored_dirs):
    """A flag that silently does nothing is worse than an error."""
    dirs = _inputs_with_a_partial_genome(tmp_path)
    base = [
        "-t",
        "1",
        "-m",
        "8",
        "-c",
        "70",
        "-x",
        "10",
        "--skip-gunc",
        "-A",
        dirs[0],
        "-B",
        dirs[1],
    ]
    for extra in (
        ["--coverage-consolidator", "--mw1-refinement"],
        ["--coverage-consolidator", "--consolidator", "dastool"],
        ["--coverage-consolidator", "--consolidator", "strict-refiner"],
        ["--coverage-consolidator", "--near-threshold-margin", "10,0"],
        # The refiner's flags apply to it and are refused with the other methods, under either
        # spelling.
        [*GATED, "--max-recall"],
        [*GATED, "--max-covered", "0.5"],
        [*GATED, "--min-bin-length", "100"],
        [*GATED, "--coverage-protect"],
        [*GATED, "--coverage-max-covered", "0.5"],
        [*GATED, "--coverage-min-length", "100"],
        ["--mw1-refinement", "--max-recall"],
        ["--consolidator", "refiner", "--max-covered", "1.5"],
    ):
        out = tmp_path / ("refuse_%d" % abs(hash(tuple(extra))))
        with pytest.raises(SystemExit):
            bin_refinement.main(["-o", str(out), *base, *extra])


# --- the default is the refiner ---------------------------------------------------------------


def _contigs_by_bin(final_dir):
    """``{bin file: sorted contig names}`` for a delivered bin directory."""
    return {
        name: sorted(contig_id(h) for h, _ in iter_fasta(os.path.join(final_dir, name)))
        for name in sorted(os.listdir(final_dir))
        if name.endswith(BIN_EXTENSION)
    }


def test_a_plain_run_uses_the_refiner(tmp_path, scored_dirs):
    """No flag at all selects the refiner, and the run records which method it was.

    The method is legible in three places a later reader has: the provenance record, the log line
    the selection prints, and the file --resume reads to refuse continuing the run as another
    method.
    """
    out = _run(tmp_path)
    with open(os.path.join(out, "run_config.json")) as fh:
        record = json.load(fh)
    assert record["parameters"]["consolidator"] == "refiner"
    # The record names the method and the refiner's controls as the CLI spells them now.
    for key in ("max_recall", "max_covered", "min_bin_length"):
        assert key in record["parameters"], key
    for key in ("coverage_protect", "coverage_max_covered", "coverage_min_length"):
        assert key not in record["parameters"], key
    with open(os.path.join(out, "metawrap2.log")) as fh:
        log = fh.read()
    assert "--consolidator refiner" in log
    assert "by score and sequence novelty" in log
    assert "at contamination weight" not in log, "the gated method's line in a refiner run"
    with open(os.path.join(out, "work_files", bin_refinement.CONSOLIDATOR_FILE)) as fh:
        assert fh.read().strip() == "refiner"


def test_c_is_not_a_gate_under_the_refiner_and_is_one_under_the_strict_refiner(
    tmp_path, scored_dirs
):
    """The point of the new default, asserted on the delivered bins of both methods.

    `--consolidator refiner` was already tested this way. This one passes no flag, because the
    cleanup after consolidation has to follow the method when the method is in force by being the
    default and not by being asked for.
    """
    _, plain = _run_at(tmp_path, 90, 5, out_name="plain_default")
    _, gated = _run_at(tmp_path, 90, 5, extra=GATED, out_name="gated_default")

    header, rows = _stats_rows(plain + STATS_SUFFIX)
    comp_at = header.index("completeness")
    assert rows, "the refiner delivered no bins"
    assert any(
        float(r[comp_at]) < 90 for r in rows
    ), "every delivered bin meets -c, so -c is still being applied as a gate: %s" % [
        r[comp_at] for r in rows
    ]

    gheader, grows = _stats_rows(gated + STATS_SUFFIX)
    gcomp, gcont = gheader.index("completeness"), gheader.index("contamination")
    assert grows, "the gated consolidator delivered no bins"
    assert all(float(r[gcomp]) > 90 and float(r[gcont]) < 5 for r in grows), (
        "--consolidator strict-refiner delivered a bin outside -c/-x: %s" % grows
    )
    assert len(rows) >= len(grows), "%d bins against the gated run's %d" % (len(rows), len(grows))


def test_the_old_flag_and_the_new_name_are_the_same_run(tmp_path, scored_dirs):
    """--coverage-consolidator keeps working as a way to ask for the refiner explicitly."""
    assert _resolved(["--coverage-consolidator"])[0] == bin_refinement.DEFAULT_CONSOLIDATOR
    assert _resolved(["--consolidator", "coverage"])[0] == bin_refinement.DEFAULT_CONSOLIDATOR
    assert _resolved(["--consolidator", "refiner"])[0] == bin_refinement.DEFAULT_CONSOLIDATOR
    _, flagged = _run_at(tmp_path, 90, 5, extra=["--coverage-consolidator"], out_name="by_flag")
    _, named = _run_at(tmp_path, 90, 5, extra=["--consolidator", "refiner"], out_name="by_name")
    _, aliased = _run_at(tmp_path, 90, 5, extra=["--consolidator", "coverage"], out_name="alias")
    assert _contigs_by_bin(flagged) == _contigs_by_bin(named) == _contigs_by_bin(aliased)


def test_the_strict_refiner_restores_the_gated_behaviour(tmp_path, scored_dirs):
    """--consolidator strict-refiner is the method that was the default, not a variant of it.

    Pinned on what distinguishes it: the weighted score with the lookahead guard, its own log line,
    the name it records for --resume, and the bins it chooses on the fixture that has one genome
    split between the two binners.
    """
    out = _run(tmp_path / "gated", GATED)
    with open(os.path.join(out, "metawrap2.log")) as fh:
        log = fh.read()
    assert "at contamination weight 5;" in log
    assert "refused by the lookahead check" in log
    assert "by score and sequence novelty" not in log
    with open(os.path.join(out, "run_config.json")) as fh:
        assert '"consolidator": "strict-refiner"' in fh.read()
    with open(os.path.join(out, "work_files", bin_refinement.CONSOLIDATOR_FILE)) as fh:
        assert fh.read().strip() == "strict-refiner"
    assert sorted(_final_bins(out).values()) == [GENOMES["g1"], GENOMES["g2"]]
    with open(os.path.join(out, "work_files", bin_refinement.CONSOLIDATED_BINS_FILE)) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh][1:]
    assert [(r[0], r[1], r[2]) for r in rows] == [
        ("bin_001", "original", "binsA/bin.2"),
        ("bin_002", "union", "binsA/bin.1,binsB/bin.1"),
    ]


def test_the_contamination_limit_is_the_stricter_of_x_and_the_methods_ceiling():
    """One expression for the limit, so the selection and the cleanup cannot disagree.

    The limit is the stricter of the requested -x and the method's own ceiling: -x narrows the
    chosen set, and a -x looser than the ceiling does not relax it. -c is still not a gate; this is
    the one threshold the method applies.
    """
    ceiling = bin_refinement.REFINER_CONTAMINATION_CEILING
    limit = bin_refinement.refiner_contamination_limit
    assert limit(5.0) == 5.0, "a strict -x must narrow the ceiling"
    assert limit(10.0) == 10.0
    assert limit(ceiling) == ceiling
    assert limit(70.0) == ceiling, "a -x looser than the ceiling must not relax it"
    assert limit(20.0, 10.0) == 10.0, "the ceiling argument is honoured when it is the stricter"


def test_x_is_a_ceiling_on_the_chosen_set_under_the_refiner():
    """-x limits the chosen set, through the limit above, and the method's ceiling caps it.

    Applied to the CHOSEN set rather than the candidate pool, so it cannot remove a genome before
    selection can reach it. This test is the record of the rule, so a change to either side has to
    change it here too.
    """
    limit = bin_refinement.refiner_contamination_limit
    pool, scores, lengths = {}, {}, {}
    for name, contamination in (("clean", 2.0), ("middling", 20.0), ("dirty", 60.0)):
        contigs = ["%s_%d" % (name, i) for i in range(4)]
        pool[name] = consolidation.Candidate(
            signature=name,
            contigs=frozenset(contigs),
            kind=consolidation.ORIGINAL,
            parents=(name,),
        )
        scores[name] = (95.0, contamination)
        lengths.update({contig: 300_000 for contig in contigs})

    def chosen(requested):
        out = consolidation.select_coverage(
            pool, scores, lengths, max_contamination=limit(requested), min_length=500_000
        )
        return sorted(s.candidate.signature for s in out.chosen)

    assert chosen(5.0) == ["clean"], "-x 5 must deliver nothing above 5% contaminated"
    assert chosen(30.0) == ["clean", "middling"], "a looser -x admits the middling bin"
    assert chosen(70.0) == ["clean", "middling"], "-x past the ceiling must not admit the dirty bin"


def test_the_refiners_cleanup_uses_the_same_ceiling_as_the_selection(tmp_path):
    """The cleanup must not delete what the selection admitted, and -x reaches it the same way."""
    ceiling = bin_refinement.REFINER_CONTAMINATION_CEILING
    stats = tmp_path / "bins.stats.tsv"
    stats.write_text(
        "bin\tcompleteness\tcontamination\n"
        "bin_001\t12.2\t1.0\n"  # far below any -c, and kept, because -c is not a gate here
        "bin_002\t95.0\t20.0\n"
        "bin_003\t95.0\t60.0\n"
    )
    assert bin_refinement.good_bins_refiner(str(stats), 5.0, ceiling) == ["bin_001"]
    assert bin_refinement.good_bins_refiner(str(stats), 30.0, ceiling) == ["bin_001", "bin_002"]
    # Past the method's own ceiling, -x stops widening: bin_003 is never delivered.
    assert bin_refinement.good_bins_refiner(str(stats), 70.0, ceiling) == ["bin_001", "bin_002"]


@pytest.mark.parametrize(
    "extra, message, points_at",
    [
        # The strict refiner's flags, refused with the refiner, however the refiner was selected.
        (
            ["--contamination-weight", "2"],
            "--contamination-weight cannot be used with --consolidator refiner",
            "--consolidator strict-refiner",
        ),
        (
            ["--consolidator", "refiner", "--contamination-weight", "2"],
            "--contamination-weight cannot be used with --consolidator refiner",
            "--consolidator strict-refiner",
        ),
        (
            ["--consolidator", "coverage", "--contamination-weight", "2"],
            "--contamination-weight cannot be used with --consolidator refiner",
            "--consolidator strict-refiner",
        ),
        (
            ["--coverage-consolidator", "--contamination-weight", "2"],
            "--contamination-weight cannot be used with --consolidator refiner",
            "--consolidator strict-refiner",
        ),
        (
            ["--near-threshold-margin", "10,0"],
            "--near-threshold-margin cannot be used with --consolidator refiner",
            "--consolidator strict-refiner",
        ),
        # The refiner's flags, refused with every method that cannot apply them. The message names
        # the current spelling whichever one was typed.
        (
            ["--consolidator", "strict-refiner", "--max-recall"],
            "--max-recall only applies to --consolidator refiner",
            "--consolidator refiner",
        ),
        (
            ["--consolidator", "strict-refiner", "--coverage-protect"],
            "--max-recall only applies to --consolidator refiner",
            "--consolidator refiner",
        ),
        (
            ["--consolidator", "strict-refiner", "--max-covered", "0.5"],
            "--max-covered only applies to --consolidator refiner",
            "--consolidator refiner",
        ),
        (
            ["--consolidator", "dastool", "--min-bin-length", "100"],
            "--min-bin-length only applies to --consolidator refiner",
            "--consolidator refiner",
        ),
        (
            ["--consolidator", "dastool", "--coverage-min-length", "100"],
            "--min-bin-length only applies to --consolidator refiner",
            "--consolidator refiner",
        ),
        (
            ["--mw1-refinement", "--max-recall"],
            "--max-recall only applies to --consolidator refiner",
            "--consolidator refiner",
        ),
    ],
)
def test_each_methods_flags_are_refused_with_the_other(capsys, extra, message, points_at):
    """A flag of one method under another is an error that names the method it belongs to."""
    with pytest.raises(SystemExit):
        _resolved(extra)
    captured = capsys.readouterr()
    said = " ".join((captured.out + captured.err).replace("*", " ").split())
    assert message in said
    assert points_at in said, "the message does not say which method to use: %s" % said


#: A cohort whose delivered set straddles -x: one clean genome split between the binners, one bin
#: 6.25% contaminated and one 56.25% contaminated. The genomes and the foreign ("f") contigs are
#: named so the stand-in scorer below can read the truth out of the contig names, which keeps the
#: expected scores exact instead of approximate. The dirty bins are identical in both bin sets, so
#: the candidate pool holds no cleaner version of them and the contamination limit is the only
#: thing that can decide whether they are delivered.
STRADDLE_SIZES = {"g1": 6, "g2": 16, "g3": 16}
STRADDLE_SETS = {
    "A": {
        "bin.1": ["g1_1", "g1_2", "g1_3", "g1_4"],
        "bin.2": ["g2_%d" % i for i in range(1, 17)] + ["f_1"],
        "bin.3": ["g3_%d" % i for i in range(1, 17)] + ["f_%d" % i for i in range(2, 11)],
    },
    "B": {
        "bin.1": ["g1_3", "g1_4", "g1_5", "g1_6"],
        "bin.2": ["g2_%d" % i for i in range(1, 17)] + ["f_1"],
        "bin.3": ["g3_%d" % i for i in range(1, 17)] + ["f_%d" % i for i in range(2, 11)],
    },
}


def _straddle_scores(contigs):
    """Completeness against the genome a bin mostly holds, and contamination from the rest."""
    counts = {}
    for name in contigs:
        genome = name.rsplit("_", 1)[0]
        if genome in STRADDLE_SIZES:
            counts[genome] = counts.get(genome, 0) + 1
    if not counts:
        return 0.0, 100.0
    main = max(sorted(counts), key=counts.get)
    size = STRADDLE_SIZES[main]
    return 100.0 * counts[main] / size, 100.0 * (len(contigs) - counts[main]) / size


@pytest.fixture
def straddle_dirs(tmp_path, monkeypatch):
    """The bin sets above on disk, with CheckM replaced by `_straddle_scores`."""

    def fake(bins_dir, **kwargs):
        rows = []
        for name in sorted(os.listdir(bins_dir)):
            if not name.endswith(BIN_EXTENSION):
                continue
            records = list(iter_fasta(os.path.join(bins_dir, name)))
            comp, cont = _straddle_scores([contig_id(h) for h, _ in records])
            rows.append(
                [
                    os.path.splitext(name)[0],
                    "%.2f" % comp,
                    "%.2f" % cont,
                    "0.500",
                    "Bacteria",
                    str(max(len(s) for _, s in records)),
                    str(sum(len(s) for _, s in records)),
                ]
            )
        stats_path = bins_dir + STATS_SUFFIX
        checkm_mod.write_stats(rows, stats_path)
        return stats_path

    monkeypatch.setattr(checkm_mod, "run_checkm", fake)
    monkeypatch.setattr(_common, "_require_env_manager", lambda env: None)

    dirs = []
    for letter in "AB":
        directory = tmp_path / ("straddle_%s" % letter)
        directory.mkdir(parents=True, exist_ok=True)
        for bin_name, contigs in STRADDLE_SETS[letter].items():
            with open(directory / ("%s.fa" % bin_name), "w") as fh:
                fh.writelines(">%s\n%s\n" % (c, "ACGT" * 50000) for c in contigs)
        dirs.append(str(directory))
    return dirs


def _run_straddle(root, dirs, cont, extra=()):
    """Run bin_refinement on the straddle sets at -c 50 -x *cont*; return the delivered stats."""
    out = root / ("x%d" % cont)
    argv = ["-o", str(out), "-t", "1", "-m", "8", "-c", "50", "-x", str(cont), "--skip-gunc"]
    argv += ["-A", dirs[0], "-B", dirs[1], *extra]
    assert bin_refinement.main(argv) == 0
    final = os.path.join(str(out), "metawrap_50_%d_bins" % cont)
    header, rows = _stats_rows(final + STATS_SUFFIX)
    at = header.index("contamination")
    return sorted(float(r[at]) for r in rows)


def test_a_stricter_x_narrows_the_delivered_set(tmp_path, straddle_dirs):
    """-x is a real limit on what the default delivers, not a name on the output directory.

    The pool holds one bin at 6.25% contamination with no cleaner version of itself, so -x 5 has to
    drop it and -x 10 has to keep it. If -x stopped reaching the chosen set, both runs would
    deliver the same bins.
    """
    loose = _run_straddle(tmp_path, straddle_dirs, 10)
    strict = _run_straddle(tmp_path, straddle_dirs, 5)
    assert loose == [0.0, 6.25]
    assert strict == [0.0], "-x 5 delivered a bin above 5%% contamination: %s" % strict
    assert len(strict) < len(loose)


def test_a_looser_x_does_not_widen_past_the_methods_own_ceiling(tmp_path, straddle_dirs):
    """The method's own ceiling caps -x, so a bin at 56.25% is never delivered.

    -x 50 and -x 70 both resolve to the 50% ceiling, so they deliver the same bins.
    """
    at_ceiling = _run_straddle(tmp_path, straddle_dirs, 50)
    past_ceiling = _run_straddle(tmp_path, straddle_dirs, 70)
    assert at_ceiling == [0.0, 6.25]
    assert past_ceiling == at_ceiling, "-x past the ceiling widened the delivered set"
    assert all(c <= bin_refinement.REFINER_CONTAMINATION_CEILING for c in past_ceiling)


@pytest.mark.parametrize("recorded", ["refiner", "strict-refiner", "metawrap1"])
def test_a_run_cannot_be_resumed_as_dastool(tmp_path, capsys, recorded):
    """dastool was exempt from the check, so a refiner run resumed with --consolidator dastool
    skipped DAS_Tool, took the refiner's selection, cut it at -c/-x and recorded dastool."""
    from argparse import Namespace

    from metawrap2.checkpoint import Checkpoint

    out = str(tmp_path / recorded)
    work = os.path.join(out, "work_files")
    os.makedirs(work)
    with open(os.path.join(work, bin_refinement.CONSOLIDATOR_FILE), "w") as fh:
        fh.write(recorded + "\n")
    Checkpoint(out, resume=False).done("consolidate")
    resumed = Checkpoint(out, resume=True)
    with pytest.raises(SystemExit):
        bin_refinement._check_resumed_consolidator(out, Namespace(consolidator="dastool"), resumed)
    said = unbanner(" ".join(capsys.readouterr()))
    assert "was started with" in said, said


def test_a_dastool_run_resumes_as_dastool(tmp_path):
    from argparse import Namespace

    from metawrap2.checkpoint import Checkpoint

    out = str(tmp_path / "das")
    work = os.path.join(out, "work_files")
    os.makedirs(work)
    with open(os.path.join(work, bin_refinement.CONSOLIDATOR_FILE), "w") as fh:
        fh.write("dastool\n")
    resumed = Checkpoint(out, resume=True)
    bin_refinement._check_resumed_consolidator(out, Namespace(consolidator="dastool"), resumed)
