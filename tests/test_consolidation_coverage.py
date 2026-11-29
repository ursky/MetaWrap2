"""Tests for :func:`metawrap2.consolidation.select_coverage`.

Each test pins one behaviour the method was built for, with the measurement that motivated it in
the docstring of the function under test. The point of these is that the three differences from
the older :func:`select` -- no gate on the candidate pool, contamination from two separate
signals, and dereplication by cumulative coverage -- cannot be silently undone.
"""

from __future__ import annotations

import pathlib

import pytest

from metawrap2.consolidation import Candidate, select_coverage, signature


def cand(contigs, kind="original", parents=()):
    cs = frozenset(contigs)
    return Candidate(signature=signature(cs), contigs=cs, kind=kind, parents=tuple(parents))


def pool_of(*candidates):
    return {c.signature: c for c in candidates}


def lengths_of(*names, size=200_000):
    return {n: size for n in names}


def test_picks_the_better_scored_candidate_first():
    a = cand(["c1", "c2", "c3"])
    b = cand(["c4", "c5", "c6"])
    pool = pool_of(a, b)
    scores = {a.signature: (95.0, 1.0), b.signature: (60.0, 1.0)}
    out = select_coverage(pool, scores, lengths_of("c1", "c2", "c3", "c4", "c5", "c6"))
    assert [s.candidate.signature for s in out.chosen] == [a.signature, b.signature]


def test_no_threshold_gate_on_the_pool():
    """A candidate far below any usual completeness gate is still selectable.

    This is the behaviour that separates this method from ``select``: a gate on the candidate
    pool deletes a genome before it can be chosen whenever the estimator misjudges its only
    representative. Nothing here is filtered before selection.
    """
    low = cand(["c1", "c2", "c3", "c4"])
    pool = pool_of(low)
    scores = {low.signature: (12.2, 0.0)}  # the median the estimator gave truly NC genomes
    out = select_coverage(pool, scores, lengths_of("c1", "c2", "c3", "c4"))
    assert len(out.chosen) == 1
    assert out.chosen[0].completeness == pytest.approx(12.2)


def test_marker_contamination_changes_the_ranking():
    """Both contamination signals matter, and the marker one is not ignored.

    The two candidates below carry identical CheckM2 scores and differ only in duplicated
    single-copy markers, so a scorer that ranked on CheckM2 contamination alone would order them
    arbitrarily.
    """
    clean = cand(["c1", "c2", "c3"])
    dirty = cand(["c4", "c5", "c6"])
    pool = pool_of(clean, dirty)
    scores = {clean.signature: (90.0, 2.0), dirty.signature: (90.0, 2.0)}
    markers = {clean.signature: 0.0, dirty.signature: 0.8}
    out = select_coverage(
        pool,
        scores,
        lengths_of("c1", "c2", "c3", "c4", "c5", "c6"),
        marker_contamination=markers,
        weight=1.0,
    )
    assert [s.candidate.signature for s in out.chosen] == [clean.signature, dirty.signature]


def test_cumulative_coverage_rejects_a_mostly_covered_candidate():
    best = cand(["c1", "c2", "c3", "c4"])
    overlapping = cand(["c1", "c2", "c3", "c9"])  # 3 of its 4 contigs already taken
    pool = pool_of(best, overlapping)
    scores = {best.signature: (95.0, 1.0), overlapping.signature: (90.0, 1.0)}
    out = select_coverage(pool, scores, lengths_of("c1", "c2", "c3", "c4", "c9"), max_covered=0.20)
    assert [s.candidate.signature for s in out.chosen] == [best.signature]
    assert out.blocked == 1


def test_cumulative_coverage_sees_sequence_shared_with_several_kept_bins():
    """The case pairwise containment cannot see.

    ``third`` is only half contained in each of the two bins kept before it, so a pairwise
    containment rule at 0.5 would admit it -- but between them they already hold all of its
    sequence. This is the gap that let a real 46-sample dataset emit 1,111 bins where
    dereplication on cumulative shared base pairs showed 577 were enough.
    """
    first = cand(["c1", "c2", "c3", "c4"])
    second = cand(["c5", "c6", "c7", "c8"])
    third = cand(["c1", "c2", "c5", "c6"])
    pool = pool_of(first, second, third)
    scores = {
        first.signature: (99.0, 0.0),
        second.signature: (98.0, 0.0),
        third.signature: (97.0, 0.0),
    }
    names = ["c%d" % i for i in range(1, 9)]
    out = select_coverage(pool, scores, lengths_of(*names), max_covered=0.50)
    picked = {s.candidate.signature for s in out.chosen}
    assert third.signature not in picked
    assert picked == {first.signature, second.signature}


def test_protect_rescues_a_clean_bin_from_a_dirtier_container():
    """A chimera that has absorbed a genome must not suppress the clean bin for it.

    On cami2_skin, of 17 high-quality genomes a competing refiner recovered and this method
    missed, 16 already had a high-quality candidate in the pool. Several were clean bins rejected
    for overlapping a larger, higher-scoring, dirtier bin.
    """
    chimera = cand(["c1", "c2", "c3", "c4", "c5", "c6"])
    clean = cand(["c1", "c2", "c3"])
    pool = pool_of(chimera, clean)
    scores = {chimera.signature: (99.0, 40.0), clean.signature: (85.0, 1.0)}
    names = ["c%d" % i for i in range(1, 7)]

    off = select_coverage(
        pool,
        scores,
        lengths_of(*names),
        max_covered=0.20,
        contamination_weight=0.0,
        protect=False,
        max_contamination=100.0,
    )
    assert clean.signature not in {s.candidate.signature for s in off.chosen}

    on = select_coverage(
        pool,
        scores,
        lengths_of(*names),
        max_covered=0.20,
        contamination_weight=0.0,
        protect=True,
        max_contamination=100.0,
    )
    assert clean.signature in {s.candidate.signature for s in on.chosen}


def test_protect_does_not_rescue_a_bin_a_cleaner_one_already_covers():
    """Protection is not a licence to emit duplicates.

    Here the covering bin is cleaner than the incoming one, so the incoming bin is a redundant
    copy rather than a rescued genome, and it stays rejected even with protection on.
    """
    cleaner = cand(["c1", "c2", "c3", "c4", "c5", "c6"])
    dup = cand(["c1", "c2", "c3"])
    pool = pool_of(cleaner, dup)
    scores = {cleaner.signature: (99.0, 0.5), dup.signature: (85.0, 2.0)}
    names = ["c%d" % i for i in range(1, 7)]
    out = select_coverage(
        pool,
        scores,
        lengths_of(*names),
        max_covered=0.20,
        contamination_weight=0.0,
        protect=True,
        max_contamination=100.0,
    )
    assert dup.signature not in {s.candidate.signature for s in out.chosen}


def test_limits_apply_to_the_chosen_set_not_the_pool():
    """A tiny candidate is dropped, but only after it has had its chance to be selected.

    The distinction is observable: the small bin here would have been selected first on score,
    and dropping it must not stop the larger one from being chosen.
    """
    tiny = cand(["t1"])
    big = cand(["c1", "c2", "c3"])
    pool = pool_of(tiny, big)
    scores = {tiny.signature: (99.0, 0.0), big.signature: (80.0, 1.0)}
    lengths = {"t1": 10_000, "c1": 200_000, "c2": 200_000, "c3": 200_000}
    out = select_coverage(pool, scores, lengths, min_length=500_000)
    assert [s.candidate.signature for s in out.chosen] == [big.signature]
    assert out.blocked == 1


def test_contamination_ceiling_drops_an_obvious_chimera():
    wrecked = cand(["c1", "c2", "c3"])
    pool = pool_of(wrecked)
    scores = {wrecked.signature: (100.0, 108.6)}  # a real value seen on a 6.6 Mbp bin
    out = select_coverage(pool, scores, lengths_of("c1", "c2", "c3"), max_contamination=50.0)
    assert out.chosen == []
    assert out.blocked == 1


def test_candidate_without_a_score_is_skipped_not_assumed_clean():
    scored = cand(["c1", "c2", "c3"])
    unscored = cand(["c4", "c5", "c6"])
    pool = pool_of(scored, unscored)
    scores = {scored.signature: (90.0, 1.0)}
    out = select_coverage(pool, scores, lengths_of("c1", "c2", "c3", "c4", "c5", "c6"))
    assert [s.candidate.signature for s in out.chosen] == [scored.signature]


def test_original_bins_break_ties_against_derived_ones():
    """Two candidates scoring identically: prefer the input bin a binner actually produced."""
    original = cand(["c1", "c2", "c3"])
    derived = cand(["c4", "c5", "c6"], kind="union", parents=("a", "b"))
    pool = pool_of(original, derived)
    scores = {original.signature: (90.0, 1.0), derived.signature: (90.0, 1.0)}
    out = select_coverage(pool, scores, lengths_of("c1", "c2", "c3", "c4", "c5", "c6"))
    assert out.chosen[0].candidate.kind == "original"


def test_selection_is_deterministic_regardless_of_pool_order():
    a = cand(["c1", "c2", "c3"])
    b = cand(["c4", "c5", "c6"])
    c = cand(["c7", "c8", "c9"])
    scores = {a.signature: (90.0, 1.0), b.signature: (90.0, 1.0), c.signature: (90.0, 1.0)}
    names = ["c%d" % i for i in range(1, 10)]
    first = select_coverage(pool_of(a, b, c), scores, lengths_of(*names))
    second = select_coverage(pool_of(c, b, a), scores, lengths_of(*names))
    assert [s.candidate.signature for s in first.chosen] == [
        s.candidate.signature for s in second.chosen
    ]


def test_rejects_a_nonsensical_coverage_fraction():
    a = cand(["c1", "c2"])
    with pytest.raises(ValueError, match="fraction between 0 and 1"):
        select_coverage(
            pool_of(a), {a.signature: (90.0, 1.0)}, lengths_of("c1", "c2"), max_covered=20.0
        )


def test_empty_pool_yields_an_empty_selection():
    out = select_coverage({}, {}, {})
    assert out.chosen == []
    assert out.blocked == 0


def test_protect_uses_the_dirtiest_coverer_not_every_coverer():
    """Pins the rule `--max-recall` actually applies, which is weaker than its description.

    A contig held by both a clean kept bin and a dirty one records the dirty bin's contamination,
    so the incoming candidate sees "every coverer is dirtier" even though one coverer is cleaner
    than it is, and it is rescued as though a chimera had absorbed it. Under the stricter reading
    it would be a duplicate of the clean bin and would stay rejected.

    Every benchmark number for this method was measured with the rule as it stands, so the
    behaviour is kept and pinned here rather than tightened silently. Tightening it means holding
    the minimum contamination per contig instead of the maximum, and re-measuring.
    """
    dirty = cand(["c1", "c2", "c3", "c4", "c5", "c6"])
    cleaner = cand(["c1", "c2", "c7", "c8", "c9"])
    incoming = cand(["c1", "c2", "c3"])
    pool = pool_of(dirty, cleaner, incoming)
    scores = {
        dirty.signature: (99.0, 40.0),
        cleaner.signature: (95.0, 0.2),
        incoming.signature: (85.0, 1.0),
    }
    names = ["c%d" % i for i in range(1, 10)]
    out = select_coverage(
        pool,
        scores,
        lengths_of(*names),
        max_covered=0.20,
        contamination_weight=0.0,
        protect=True,
        max_contamination=100.0,
        min_length=0,
    )
    kept = {s.candidate.signature for s in out.chosen}
    assert dirty.signature in kept and cleaner.signature in kept
    assert incoming.signature in kept, (
        "the dirtiest-coverer rule rescues this candidate; if this assertion ever fails the rule "
        "was tightened, and every benchmark number for the method needs re-measuring"
    )


def test_an_unscored_pool_is_refused_instead_of_delivering_no_bins(monkeypatch, capsys):
    """A bin count of zero cannot be told apart from a sample with no recoverable genome.

    Reaching this with a non-empty pool means the scorer produced nothing usable, which exits 0
    and writes an empty result unless it is refused. One measured run of the shipped default
    reported 0 bins with exit code 0 after 30.6 CPU-hours, which is what this guards.
    """
    from metawrap2.modules import bin_refinement as br

    with pytest.raises(SystemExit) as caught:
        br._refuse_empty_consolidation(
            candidates=412,
            scored=0,
            assembly_bp=9_000_000,
            refiner=True,
            completeness=70.0,
            contamination=10.0,
            min_length=500_000,
            out="/tmp/x",
        )
    assert caught.value.code != 0
    said = capsys.readouterr()
    text = said.out + said.err
    assert "412 candidate(s)" in text
    assert "not one candidate carries a CheckM2 score" in text


def test_a_zero_length_assembly_is_named_as_the_cause(capsys):
    """A contig name the assembly does not hold contributes no length, so the size prune empties."""
    from metawrap2.modules import bin_refinement as br

    with pytest.raises(SystemExit):
        br._refuse_empty_consolidation(
            candidates=412,
            scored=412,
            assembly_bp=0,
            refiner=True,
            completeness=70.0,
            contamination=10.0,
            min_length=500_000,
            out="/tmp/x",
        )
    text = "".join(capsys.readouterr())
    assert "naming mismatch" in text


def test_a_scored_pool_emptied_by_the_limits_says_which_limits(capsys):
    """The remaining case: scores and lengths are fine and the chosen-set limits removed everything."""
    from metawrap2.modules import bin_refinement as br

    with pytest.raises(SystemExit):
        br._refuse_empty_consolidation(
            candidates=412,
            scored=412,
            assembly_bp=9_000_000,
            refiner=True,
            completeness=70.0,
            contamination=5.0,
            min_length=500_000,
            out="/tmp/x",
        )
    text = "".join(capsys.readouterr())
    assert "--min-bin-length" in text and "500000 bp" in text


def test_the_gated_methods_keep_writing_an_empty_result(tmp_path):
    """Under the strict refiner, -c and -x are a gate, so an empty set is the honest answer.

    `bin_refinement -c 100` cannot be met by anything, and the documented contract there is an
    empty final bin set rather than an error. The refusal above is scoped to the refiner, where -c
    is not a gate and an empty set therefore cannot be explained by what was asked for.
    """
    from metawrap2.modules import bin_refinement as br

    src = pathlib.Path(br.__file__).read_text()
    marker = "if refiner and pool and not result.chosen:"
    assert marker in src, "the refusal must stay scoped to the refiner"
