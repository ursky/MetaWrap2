"""Bin consolidation from union, difference and intersection candidates, selected greedily.

One candidate pool, two selectors over it. :func:`select_coverage` implements the refiner,
bin_refinement's default (``--consolidator refiner``): no completeness gate, ranking on CheckM2
completeness minus a weighted CheckM2 contamination term, and admission on novel sequence.
:func:`select` is the strict refiner (``--consolidator strict-refiner``), the default up to 2.1.6,
described next.

MetaWrap1's method (``--mw1-refinement``) builds intersections of the input bin sets with
Binning_refiner, so every candidate is a subset of an
input bin and no output bin can be more complete than the best input version of it. This one adds
unions, which can, and differences:

1. Bins are nodes of an overlap graph. Two bins are adjacent when they share at least
   :data:`MIN_OVERLAP_FRACTION` of the smaller bin's contigs and their lengths are within
   :data:`MAX_LENGTH_RATIO` of each other.
2. Every clique of 2 to :data:`MAX_COMBO` bins gives an intersection, a union and one difference
   per member. Cliques, because a connected component can be a chain (A overlaps B, B overlaps C,
   A and C share nothing), and the union of A and C is two genomes.
3. Derived candidates outside :data:`MIN_LENGTH`..:data:`MAX_LENGTH` bp are dropped; the input bins
   are kept whatever their length. Identical contig sets are kept once, under the first kind that
   produced them (input bins first). The length exemption for input bins reaches as far as the
   pool: the scoring prefilter (:data:`metawrap2.checkm.MIN_PLAUSIBLE_BIN_BP`, 200 kb) records a
   smaller bin as 0% complete and 100% contaminated rather than measuring it, and no selector
   takes such a bin. ``--score-everything`` scores them instead.
4. Every candidate is scored with CheckM, and candidates are taken best first by
   ``completeness - weight * contamination``, skipping any that shares a contig with one already
   taken. Ties are broken by N50 (higher first), then input bins before derived ones, then the
   candidate's signature.
5. Lookahead guard: before a derived candidate is taken, the candidates it would block are packed
   greedily over input bins and intersections only, and the derived candidate is taken only if it
   scores at least that packing. Without it, the union of A and B in the chain above blocks A and
   C together, scoring less than the two of them.

The candidate pool borrows from two other consolidators. Intersection, union and difference
candidates over cliques of the overlap graph, the length window, pruning of identical contig sets
and the N50 tiebreak follow Binette (Mainguy and Hoede, 2024). Merging overlapping bins into new
candidates also follows MAGScoT (Ruehlemann et al., 2022). The lookahead guard is MetaWrap2's own.

Every collection that is iterated is sorted first, so the result does not depend on
``PYTHONHASHSEED`` or on the order bins were read in.
"""

from __future__ import annotations

import hashlib
import itertools
from dataclasses import dataclass
from typing import Dict, FrozenSet, Iterator, List, Mapping, Optional, Sequence, Set, Tuple

from .checkm import MAX_PLAUSIBLE_BIN_BP, MIN_PLAUSIBLE_BIN_BP
from .constants import CONTAMINATION_WEIGHT
from .refinement import passes

# ─── CONSTANTS ───────────────────────────────────────────────────────────────────────────
#: Set operations that build derived candidates.
OPERATIONS = ("intersection", "union", "difference")
#: Two bins are adjacent in the overlap graph when they share at least this fraction of the smaller
#: bin's contigs. With no floor (any shared contig, as in Binette) the pool, and so the CheckM cost,
#: grows several-fold on large samples, and the floor also gave more clean high-quality MAGs.
MIN_OVERLAP_FRACTION = 0.10
#: Two bins whose lengths differ more than this many times are not adjacent, so a large bin is not
#: merged with a small fragment. 0 turns the check off.
MAX_LENGTH_RATIO = 4.0
#: Largest clique combined. Three binners give at most three-way cliques.
MAX_COMBO = 3
#: Length window (bp) for derived candidates, the bounds outside which a bin is not scored.
MIN_LENGTH = MIN_PLAUSIBLE_BIN_BP
MAX_LENGTH = MAX_PLAUSIBLE_BIN_BP
#: Characters of the SHA-256 hex digest kept as a candidate's signature.
SIGNATURE_LENGTH = 24
# ───────────────────────────────────────────────────────────────────────────────────────────

ORIGINAL = "original"
#: Kinds the lookahead guard packs its alternative over: what MetaWrap1's method can reach.
BASELINE_KINDS = (ORIGINAL, "intersection")


@dataclass(frozen=True)
class Candidate:
    """One candidate bin: its contigs, how it was made, and from which input bins."""

    signature: str
    contigs: FrozenSet[str]
    kind: str
    parents: Tuple[str, ...]


@dataclass(frozen=True)
class Selected:
    """A candidate chosen for the consolidated set, with the scores it was chosen on."""

    candidate: Candidate
    completeness: float
    contamination: float
    score: float
    #: 0 when the bin meets the requested thresholds, 1 when it only clears the widened ones.
    #: Tier 0 is placed before any tier 1 candidate is considered, so the tier 0 output of a run
    #: with margins is identical to the output of the same run without them.
    tier: int = 0


@dataclass
class Selection:
    """The chosen candidates, best first, and counts of what was passed over."""

    chosen: List[Selected]
    blocked: int = 0
    rejected_by_lookahead: int = 0


def signature(contigs) -> str:
    """A stable identifier for a contig set, so identical candidates are kept once."""
    digest = hashlib.sha256("\n".join(sorted(contigs)).encode()).hexdigest()
    return digest[:SIGNATURE_LENGTH]


def total_length(contigs, lengths: Mapping[str, int]) -> int:
    return sum(lengths.get(c, 0) for c in contigs)


def n50(contigs, lengths: Mapping[str, int]) -> int:
    """N50 of a contig set, the first tiebreak between equally scored candidates."""
    sizes = sorted((lengths.get(c, 0) for c in contigs), reverse=True)
    total = sum(sizes)
    if total == 0:
        return 0
    half, running = total / 2.0, 0
    for size in sizes:
        running += size
        if running >= half:
            return size
    return sizes[-1]


def overlap_graph(
    bins: Mapping[str, FrozenSet[str]],
    lengths: Mapping[str, int],
    min_overlap: float = MIN_OVERLAP_FRACTION,
    max_length_ratio: float = MAX_LENGTH_RATIO,
) -> Dict[str, Set[str]]:
    """Adjacency of the bins that share enough contigs to be combined.

    Built from a contig-to-bins index, so pairs that share nothing are never compared.
    """
    by_contig: Dict[str, List[str]] = {}
    for name in sorted(bins):
        for contig in bins[name]:
            by_contig.setdefault(contig, []).append(name)

    shared: Dict[Tuple[str, str], int] = {}
    for names in by_contig.values():
        if len(names) < 2:
            continue
        for pair in itertools.combinations(sorted(set(names)), 2):
            shared[pair] = shared.get(pair, 0) + 1

    adjacency: Dict[str, Set[str]] = {}
    for (a, b), n_shared in sorted(shared.items()):
        smaller = min(len(bins[a]), len(bins[b]))
        if min_overlap > 0 and (not smaller or n_shared / smaller < min_overlap):
            continue
        if max_length_ratio > 0:
            len_a, len_b = total_length(bins[a], lengths), total_length(bins[b], lengths)
            low, high = min(len_a, len_b), max(len_a, len_b)
            if low <= 0 or high / low > max_length_ratio:
                continue
        adjacency.setdefault(a, set()).add(b)
        adjacency.setdefault(b, set()).add(a)
    return adjacency


def components(adjacency: Mapping[str, Set[str]], names: Sequence[str]) -> List[List[str]]:
    """Connected components of the overlap graph, each sorted, ordered by their first member."""
    seen: Set[str] = set()
    found: List[List[str]] = []
    for start in sorted(names):
        if start in seen:
            continue
        stack, members = [start], []
        seen.add(start)
        while stack:
            node = stack.pop()
            members.append(node)
            for neighbour in sorted(adjacency.get(node, ())):
                if neighbour not in seen:
                    seen.add(neighbour)
                    stack.append(neighbour)
        found.append(sorted(members))
    return found


def cliques(
    members: Sequence[str], adjacency: Mapping[str, Set[str]], size: int
) -> Iterator[Tuple[str, ...]]:
    """Every clique of *size* among sorted *members*, in lexicographic order.

    The same tuples as filtering ``itertools.combinations(members, size)`` for cliques, without
    enumerating the combinations that are not.
    """

    def extend(clique: Tuple[str, ...], pool: Sequence[str]) -> Iterator[Tuple[str, ...]]:
        if len(clique) == size:
            yield clique
            return
        for i, node in enumerate(pool):
            neighbours = adjacency.get(node, set())
            yield from extend(clique + (node,), [m for m in pool[i + 1 :] if m in neighbours])

    yield from extend((), sorted(members))


def build_candidates(
    bins: Mapping[str, FrozenSet[str]],
    lengths: Mapping[str, int],
    operations: Sequence[str] = OPERATIONS,
    max_combo: int = MAX_COMBO,
    min_overlap: float = MIN_OVERLAP_FRACTION,
    max_length_ratio: float = MAX_LENGTH_RATIO,
    min_length: int = MIN_LENGTH,
    max_length: int = MAX_LENGTH,
) -> Dict[str, Candidate]:
    """The candidate pool, ``{signature: Candidate}`` in a fixed order: input bins first.

    *bins* maps a bin name to its contig ids, *lengths* a contig id to its length.
    """
    unknown = sorted(set(operations) - set(OPERATIONS))
    if unknown:
        raise ValueError("unknown operation(s): %s" % ", ".join(unknown))
    pool: Dict[str, Candidate] = {}

    def add(contigs: FrozenSet[str], kind: str, parents: Tuple[str, ...]) -> None:
        if not contigs:
            return
        if kind != ORIGINAL:
            length = total_length(contigs, lengths)
            if length < min_length or length > max_length:
                return
        key = signature(contigs)
        if key not in pool:
            pool[key] = Candidate(key, contigs, kind, parents)

    for name in sorted(bins):
        add(frozenset(bins[name]), ORIGINAL, (name,))

    adjacency = overlap_graph(bins, lengths, min_overlap, max_length_ratio)
    for members in components(adjacency, list(bins)):
        for size in range(2, min(max_combo, len(members)) + 1):
            for combo in cliques(members, adjacency, size):
                sets = [frozenset(bins[n]) for n in combo]
                if "intersection" in operations:
                    add(frozenset.intersection(*sets), "intersection", combo)
                if "union" in operations:
                    add(frozenset.union(*sets), "union", combo)
                if "difference" in operations:
                    for i, name in enumerate(combo):
                        others = [s for j, s in enumerate(sets) if j != i]
                        add(sets[i].difference(*others), "difference", (name,) + combo)
    return pool


def select(
    pool: Mapping[str, Candidate],
    scores: Mapping[str, Tuple[float, float]],
    min_completeness: float,
    max_contamination: float,
    weight: float = CONTAMINATION_WEIGHT,
    lookahead: bool = True,
    lengths: Optional[Mapping[str, int]] = None,
    completeness_margin: float = 0.0,
    contamination_margin: float = 0.0,
) -> Selection:
    """Choose disjoint candidates best first. *scores* maps a signature to (completeness,
    contamination); candidates with no score or failing the thresholds are not considered.

    The strict refiner, ``--consolidator strict-refiner``, which was the default up to 2.1.6.
    :func:`select_coverage` is the default now; this one is still selectable by name and is what
    ``--contamination-weight`` and ``--near-threshold-margin`` belong to.

    With a margin, a candidate is admitted when it clears thresholds widened by
    *completeness_margin* and *contamination_margin*, and candidates are ranked in two tiers:
    tier 0 meets the requested thresholds, tier 1 only the widened ones. Tier 0 is packed before
    any tier 1 candidate is considered and the lookahead guard compares a candidate only against
    alternatives of its own tier, so **the tier 0 output is exactly what the same run returns with
    no margin**. A margin can only add bins built from contigs that nothing in tier 0 claimed.

    The thresholds are applied to an estimate, and the comparison in :func:`passes` is strict, so
    without a margin a candidate the estimator puts at 89.4% complete is discarded by
    ``min_completeness=90`` even when it is in truth more complete than that. The margin turns
    that into a ranking penalty rather than a deletion.
    """
    admit_completeness = min_completeness - completeness_margin
    admit_contamination = max_contamination + contamination_margin
    ranked = []
    for key in sorted(pool):
        if key not in scores:
            continue
        completeness, contamination = scores[key]
        if not passes(completeness, contamination, admit_completeness, admit_contamination):
            continue
        tier = 0 if passes(completeness, contamination, min_completeness, max_contamination) else 1
        cand = pool[key]
        score = completeness - weight * contamination
        ranked.append((score, completeness, contamination, cand, tier))
    ranked.sort(
        key=lambda item: (
            item[4],
            -item[0],
            -n50(item[3].contigs, lengths) if lengths else 0,
            0 if item[3].kind == ORIGINAL else 1,
            item[3].signature,
        )
    )

    holders: Dict[str, List[int]] = {}
    for index, item in enumerate(ranked):
        for contig in item[3].contigs:
            holders.setdefault(contig, []).append(index)

    def alternative(index: int, contigs: FrozenSet[str], used: Set[str], tier: int) -> float:
        """What the baseline kinds of the same tier could still score from this candidate's contigs.

        Packed over input bins and intersections only, the pool MetaWrap1's method searches.
        Packing over every kind lets a competing union stand in for the alternative, and then the
        guard never rejects anything. Restricted to *tier* so that a candidate admitted only by a
        margin can never stand in as the alternative to one that meets the requested thresholds,
        which is what keeps the tier 0 result independent of the margin.
        """
        blocked: Set[int] = set()
        for contig in contigs:
            blocked.update(holders.get(contig, ()))
        blocked.discard(index)
        total = 0.0
        taken: Set[str] = set()
        for j in sorted(blocked):
            if ranked[j][4] != tier:
                continue
            other = ranked[j][3]
            if other.kind not in BASELINE_KINDS:
                continue
            if other.contigs & used or other.contigs & taken:
                continue
            total += ranked[j][0]
            taken |= other.contigs
        return total

    result = Selection(chosen=[])
    used: Set[str] = set()
    for index, (score, completeness, contamination, cand, tier) in enumerate(ranked):
        if cand.contigs & used:
            result.blocked += 1
            continue
        guard = lookahead and cand.kind != ORIGINAL
        if guard and score < alternative(index, cand.contigs, used, tier):
            result.rejected_by_lookahead += 1
            continue
        result.chosen.append(Selected(cand, completeness, contamination, score, tier))
        used |= cand.contigs
    return result


def count_kinds(candidates) -> Dict[str, int]:
    """``{kind: count}`` over Candidates or Selected, in OPERATIONS order after the input bins."""
    counts = {kind: 0 for kind in (ORIGINAL,) + OPERATIONS}
    for item in candidates:
        cand = item.candidate if isinstance(item, Selected) else item
        counts[cand.kind] = counts.get(cand.kind, 0) + 1
    return counts


# ───────────────────────────────────────────────────────────────────────────────────────────
# The refiner: selection by score and sequence novelty
# ───────────────────────────────────────────────────────────────────────────────────────────


def select_coverage(
    pool: Mapping[str, Candidate],
    scores: Mapping[str, Tuple[float, float]],
    lengths: Mapping[str, int],
    marker_contamination: Optional[Mapping[str, float]] = None,
    weight: float = 0.25,
    contamination_weight: float = 2.0,
    max_covered: float = 0.20,
    protect: bool = False,
    protect_completeness: float = 70.0,
    protect_contamination: float = 10.0,
    min_length: int = 500_000,
    max_contamination: float = 50.0,
) -> Selection:
    """Consolidate by score, admitting a candidate only while its sequence is still novel.

    This implements the refiner, bin_refinement's default consolidator (``--consolidator refiner``).
    It is a different method from :func:`select` above, not a tuning of it, and it was built against
    gold-standard truth on the four CAMI cohorts. Three differences, each with the measurement that
    forced it.

    It is the default at ``protect=False``, the operating point whose near-complete bin count
    equals its near-complete genome count on every CAMI cohort, so no clean bin it delivers
    duplicates a genome it already recovered. ``protect=True`` recovers 7 to 11 more near-complete
    genomes per cohort and takes total bins per near-complete genome to 2.3-4.8x, so it stays
    opt-in (``--max-recall``).

    **No threshold gate on the candidate pool.** :func:`select` admits only candidates that pass
    the requested ``-c/-x`` thresholds, which deletes a genome before it can be chosen whenever
    the estimator happens to score its only good bin below the line. On cami3_toy the estimator
    puts the best input bin of a truly near-complete genome at a median 12.2% completeness, so a
    90/5 gate cannot see those genomes at all. Here nothing is filtered before selection; quality
    limits apply to the CHOSEN set (``min_length``, ``max_contamination``), which cannot remove a
    genome that is already represented.

    **Completeness is ranked from CheckM2, contamination from marker genes.** Measured over 3,635
    CAMI bins against truth, CheckM2 completeness correlates r=0.909 with true completeness while
    marker completeness reaches only 0.798 -- so a marker-only scorer throws away the better
    signal. In the other direction CheckM2's contamination separates truly contaminated bins at
    AUC 0.530, which is chance, so ranking on ``completeness - 5 * contamination`` ranks on noise
    in the term meant to punish chimeras. Duplicated single-copy markers are an observation
    rather than a prediction, so both contamination terms are carried with separate weights and
    neither stands alone. Nothing in MetaWrap2 computes marker genes for candidate bins, so
    *marker_contamination* is empty on every shipped run and the default is the CheckM2-only
    variant of the measured method. The parameter is kept so a caller that has marker counts
    reproduces the measured configuration exactly.

    **Dereplication is by cumulative coverage, not pairwise containment.** Pairwise containment
    normalises by the smaller of two bins, so it catches a small bin inside a large one but not
    two large bins that each share 40% with the other, and it never sees sequence a candidate
    shares with several kept bins at once. Measured on a real 46-sample dataset, tightening
    pairwise containment from 0.65 to 0.50 moved the output only from 1,111 bins to 1,030, while
    dereplicating that same output on cumulative shared base pairs cut it to 577 -- and showed
    that 246 of its 502 clean high-quality MAGs were duplicates of genomes already recovered.
    Admitting on novel base pairs prevents that at the source.

    ``protect`` trades redundancy for recall and is off by default. With it on, a candidate that
    is itself high quality is admitted even when mostly covered, provided the DIRTIEST bin
    covering each of its contigs is dirtier than it is. That rescues clean genomes a chimera has
    absorbed -- on cami2_skin, of 17 high-quality genomes a competing refiner recovered and this
    method missed, 16 already had a high-quality candidate in the pool, so they were ranking
    losses rather than missing candidates. It also raises the bin count roughly twofold, which is
    why it is opt-in.

    The "dirtiest coverer" rule is weaker than "every coverer is dirtier", and the difference is
    not academic: a contig held by both a clean kept bin and a dirty one records the dirty value,
    so a candidate that merely duplicates the clean bin can still be rescued. Every benchmark
    number for this method was measured with the rule as written here, so it is kept rather than
    tightened; ``_covered`` would hold the minimum instead of the maximum if it were.
    :func:`test_protect_uses_the_dirtiest_coverer_not_every_coverer` pins the current behaviour.

    Returns the chosen candidates best first; ``blocked`` counts candidates passed over for
    offering too little novel sequence.
    """
    if not 0.0 <= max_covered <= 1.0:
        raise ValueError("max_covered must be a fraction between 0 and 1, got %r" % (max_covered,))
    mcont = marker_contamination or {}

    ranked = []
    for key in sorted(pool):
        if key not in scores:
            continue
        completeness, contamination = scores[key]
        cand = pool[key]
        score = (
            completeness / 100.0
            - weight * mcont.get(key, 0.0)
            - contamination_weight * (contamination / 100.0)
        )
        ranked.append((score, completeness, contamination, cand))
    ranked.sort(
        key=lambda item: (
            -item[0],
            0 if item[3].kind == ORIGINAL else 1,
            len(item[3].contigs),
            item[3].signature,
        )
    )

    chosen: List[Selected] = []
    # contig -> the highest contamination among the kept bins that already hold it
    covered: Dict[str, float] = {}
    blocked = 0
    for score, completeness, contamination, cand in ranked:
        total = novel = 0
        all_covers_dirtier = True
        for contig in cand.contigs:
            size = lengths.get(contig, 0)
            total += size
            if contig in covered:
                if covered[contig] <= contamination:
                    all_covers_dirtier = False
            else:
                novel += size
        if total <= 0:
            # No length is known for any of its contigs, so there is nothing to divide by and
            # nothing to prefer it for. Counted as blocked so the reported "N candidates were
            # passed over" accounts for every scored candidate.
            blocked += 1
            continue
        if 1.0 - novel / total > max_covered:
            rescued = (
                protect
                and completeness >= protect_completeness
                and contamination <= protect_contamination
                and all_covers_dirtier
            )
            if not rescued:
                blocked += 1
                continue
        # Limits on the CHOSEN set. Applied here rather than to the pool, so a genome whose only
        # representative is marginal still gets selected and only then judged.
        if total < min_length or contamination > max_contamination:
            blocked += 1
            continue
        chosen.append(
            Selected(
                candidate=cand,
                completeness=completeness,
                contamination=contamination,
                score=score,
                tier=0,
            )
        )
        for contig in cand.contigs:
            previous = covered.get(contig)
            # The DIRTIEST bin that holds this contig; see the note on ``protect`` above, which is
            # the only consumer of this value.
            covered[contig] = contamination if previous is None else max(previous, contamination)
    return Selection(chosen=chosen, blocked=blocked)
