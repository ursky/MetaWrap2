"""Choose which samples of a cohort get co-assembled together, from read sketches alone.

A cohort too large to co-assemble whole is usually split by hand, or by overall community
similarity. This module picks the split by maximising the **union of assemblable k-mers**: the
distinct k-mers that *some* group pools to assemblable depth, counted once across the whole
cohort. Everything here is pure - it takes a hash x sample abundance matrix and returns a
partition - so `metawrap2.modules.group_samples` owns the sourmash calls and the file layout and
this file can be tested without either.

Why this quantity. A FracMinHash sketch built with ``abund`` records, for each kept hash, how
many times that k-mer occurred in the reads; for a genome at coverage C most of its k-mers occur
about C times, so a hash's abundance approximates the coverage of the organism it came from. A
group's pooled coverage of a hash is then a column sum, and "would this group assemble that
organism" is a threshold on it.

Measured basis, on 50 gut metagenomes (MEGAHIT, metaBAT2, CheckM2 + GUNC, one dereplication pass
per arm at 95% ANI), against dereplicated clean high-quality MAG counts:

    arm                 union assemblable   redundancy   clean HQ MAGs
    single                      158.6 M         2.87          22
    random_k5 x3             244-262 M      2.15-2.26       50-52
    ward_cosine_k5              378.7 M         1.29          70
    magneto_k5                  381.1 M         1.28          73

r = +0.972 (Spearman +0.771) over the six measured arms; the matching redundancy ratio (summed
assemblable content over its union) correlates r = -0.970. Two earlier objectives are dead ends
and are not implemented here:

1. **Summed rescued content** - content no member can assemble alone that the group together can,
   added up over groups. Monotone in group size, so it made one giant group: at k=2 its peak load
   was 1,124 M k-mers against the full co-assembly's 1,148 M, 98% of the memory the feature exists
   to avoid. At k=10, where its groups stayed small, it recovered 42 dereplicated clean HQ MAGs
   against a random partition's 37 - above random but far below similarity grouping's 67 at the
   same k.
2. **Union of *rescued* content.** Added to stop two groups claiming the same organism; it changed
   almost nothing, because rescuable content is a small, broadly shared set (summed-to-union ratio
   1.00-1.09 for every arm). The duplication that decides MAG yield is in content that was
   *already* assemblable, which is most of the assembly.

The union of sets is submodular, so local search has traction on it. Group count is held fixed by
the seed partition and the neighbourhood includes swaps as well as moves, so a partition's group
sizes can be preserved exactly.
"""

from __future__ import annotations

import csv
import gzip
import json
import zipfile
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .utils import flag_text

#: 2**64. A FracMinHash sketch stores its scaling as ``max_hash``; ``scaled`` is the ratio.
_HASH_SPACE = 2**64


@dataclass(frozen=True)
class Thresholds:
    """Coverage thresholds, in units of k-mer abundance.

    A hash's abundance is its k-mer's multiplicity in the reads, which approximates the coverage
    of the organism it came from, so these are coverages. ``t_low`` is the depth below which a
    sample cannot assemble an organism alone; ``t_pool`` is the depth at which a pool can. Both
    are hyperparameters; the defaults live in ``modules.group_samples``' CONSTANTS block, which is
    the one place they are written down.

    The objective and the searches read ``t_pool``. ``t_low`` is read by
    :func:`rescued_hashes`, which is reported per group and not optimised.
    """

    t_low: float
    t_pool: float


@dataclass
class SketchMatrix:
    """Dense hash x sample abundance matrix, plus the labels for each axis.

    Dense on purpose. After dropping abundance-1 hashes the 50-sample gut cohort is 1.15 M rows -
    0.23 GB as int32 - so the sparse form buys nothing and costs a large constant factor on the
    millions of group evaluations a search makes.
    """

    counts: np.ndarray  # (n_hashes, n_samples), int32
    hashes: np.ndarray  # uint64, row order
    samples: List[str]  # column order
    ksize: int
    scaled: int
    #: Each sample's total k-mer count, from the sketch's abundances before the min_abund filter
    #: and scaled back up. Used for the per-group sequence totals; it is the sketch's estimate of
    #: the sample's k-mers, not a count of its bases.
    kmers_per_sample: np.ndarray = field(default_factory=lambda: np.zeros(0, dtype=np.int64))

    @property
    def n_hashes(self) -> int:
        return int(self.counts.shape[0])

    @property
    def n_samples(self) -> int:
        return int(self.counts.shape[1])

    def index(self, sample: str) -> int:
        return self.samples.index(sample)


@dataclass
class Partition:
    """A partition of the sample indices, and what the objective says about it."""

    groups: List[List[int]]
    #: Distinct hashes some group pools to ``t_pool`` or above, counted once cohort-wide.
    union: float
    #: Summed assemblable content over its union. 1.0 means perfectly complementary groups.
    redundancy: float
    #: Distinct hashes in the largest group: the memory proxy a budget caps.
    peak_hashes: float
    #: Which search produced it, for the provenance record.
    search: str = ""
    #: Accepted moves and swaps. Both searches count what they accepted, not what they tried.
    moves: int = 0
    swaps: int = 0
    #: Changes proposed, which only the annealer has: it rejects most of them.
    proposals: int = 0
    trace: List[float] = field(default_factory=list)


class SketchError(ValueError):
    """A sketch file that cannot be used for grouping, with the reason."""


# --- reading sketches ---------------------------------------------------------------------
# sourmash signatures are JSON, and a `manysketch` zip holds one gzipped JSON file per signature.
# They are read here with the standard library rather than by importing sourmash, because the
# sourmash package lives in the module's conda env and MetaWrap2's own interpreter cannot import
# from it.


def _signature_documents(path: str) -> List[object]:
    """Every JSON document in a signature zip, a plain ``.sig``, or a ``.sig.gz``."""
    if zipfile.is_zipfile(path):
        out: List[object] = []
        with zipfile.ZipFile(path) as archive:
            for name in sorted(archive.namelist()):
                if not name.endswith((".sig", ".sig.gz")):
                    continue  # SOURMASH-MANIFEST.csv and the like
                raw = archive.read(name)
                if name.endswith(".gz"):
                    raw = gzip.decompress(raw)
                out.append(json.loads(raw.decode("utf-8")))
        return out
    if path.endswith(".gz"):
        with gzip.open(path, "rb") as compressed:
            return [json.loads(compressed.read().decode("utf-8"))]
    with open(path, "rb") as fh:
        return [json.loads(fh.read().decode("utf-8"))]


def _minhashes(documents: Sequence[object], ksize: int) -> List[Tuple[str, dict]]:
    """``(name, minhash)`` for every signature at *ksize*, sorted by name.

    One sketching pass writes several k sizes into one file, so the k selection happens here.
    """
    found: List[Tuple[str, dict]] = []
    sizes: set = set()
    for document in documents:
        records = document if isinstance(document, list) else [document]
        for record in records:
            if not isinstance(record, dict):
                continue
            name = str(record.get("name") or record.get("filename") or "")
            for minhash in record.get("signatures") or []:
                sizes.add(int(minhash.get("ksize", 0)))
                if int(minhash.get("ksize", 0)) == ksize:
                    found.append((name, minhash))
    if not found:
        raise SketchError(
            "no k=%d signatures found (the file holds k=%s). Re-sketch with "
            "-p dna,k=%d,...; a sketch at another k cannot be converted."
            % (ksize, ", ".join(str(k) for k in sorted(sizes)) or "none", ksize)
        )
    found.sort(key=lambda pair: pair[0])
    return found


def _scaled_of(minhash: dict) -> int:
    """The sketch's scaling factor, from ``scaled`` if present or from ``max_hash``."""
    if minhash.get("scaled"):
        return int(minhash["scaled"])
    max_hash = int(minhash.get("max_hash") or 0)
    if max_hash <= 0:
        raise SketchError(
            "a signature has num-sketch (abundance-free) geometry, not a scaled FracMinHash "
            "sketch. Re-sketch with scaled=<N>."
        )
    return round(_HASH_SPACE / max_hash)


def load_sketches(
    path: str, *, ksize: int, min_abund: int, max_bytes: Optional[int] = None
) -> SketchMatrix:
    """Read a signature zip into a :class:`SketchMatrix`, dropping hashes below *min_abund*.

    The filter is applied per sample before the union is taken, so a hash kept because one sample
    saw it twice still contributes that sample's real count and zero for the samples that saw it
    once. Dropping a hash wherever it is a singleton is deliberate: error k-mers dominate the
    abundance-1 bin on real reads (median abundance 1, 99th percentile 10 on the gut cohort), and
    the objective must not count sequencing error as rescuable organisms.

    *max_bytes* caps the dense matrix, which is ``hashes x samples`` int32: the caller passes its
    memory grant, since this matrix is the run's own footprint and not the assembler's. It is
    checked after the hash union is known and before the matrix is allocated, so a cohort too
    large for the grant is refused instead of being killed by the kernel. 50 gut metagenomes are
    1.15 M rows, 0.23 GB.
    """
    signatures = _minhashes(_signature_documents(path), ksize)
    scalings = {_scaled_of(minhash) for _name, minhash in signatures}
    if len(scalings) != 1:
        raise SketchError(
            "signatures disagree on scaled (%s); they are not comparable. Re-sketch them in one "
            "pass." % ", ".join(str(s) for s in sorted(scalings))
        )

    per_sample: List[Tuple[np.ndarray, np.ndarray]] = []
    names: List[str] = []
    totals: List[int] = []
    for name, minhash in signatures:
        abundances = minhash.get("abundances")
        if abundances is None:
            raise SketchError(
                "%s has no abundances, so no group's pooled coverage can be computed. Re-sketch "
                "with 'abund' in the parameter string." % (name or path)
            )
        mins = np.asarray(minhash.get("mins") or [], dtype=np.uint64)
        counts = np.asarray(abundances, dtype=np.int64)
        if mins.size != counts.size:
            raise SketchError(
                "%s lists %d hashes and %d abundances; the signature is truncated."
                % (name or path, mins.size, counts.size)
            )
        keep = counts >= min_abund
        per_sample.append((mins[keep], counts[keep].astype(np.int32)))
        names.append(name)
        totals.append(int(counts.sum()))

    union = (
        np.unique(np.concatenate([h for h, _ in per_sample]))
        if any(h.size for h, _ in per_sample)
        else np.zeros(0, dtype=np.uint64)
    )
    needed = int(union.size) * len(per_sample) * 4
    if max_bytes is not None and needed > max_bytes:
        raise SketchError(
            "the hash x sample matrix needs %.1f GB (%d hashes x %d sample(s), int32) and the "
            "memory grant is %.1f GB. Raise -m, raise the [limits] memory budget, or group fewer "
            "samples at a time."
            % (needed / 1024**3, union.size, len(per_sample), max_bytes / 1024**3)
        )
    matrix = np.zeros((union.size, len(per_sample)), dtype=np.int32)
    for column, (hashes, counts) in enumerate(per_sample):
        if hashes.size:
            # searchsorted maps a sample's hashes to row indices in one vectorised pass; a dict
            # lookup over tens of millions of hashes is minutes slower for no gain.
            matrix[np.searchsorted(union, hashes), column] = counts
    scaled = scalings.pop()
    return SketchMatrix(
        counts=matrix,
        hashes=union,
        samples=names,
        ksize=ksize,
        scaled=scaled,
        kmers_per_sample=np.asarray(totals, dtype=np.int64) * scaled,
    )


# --- the objective ------------------------------------------------------------------------


def group_sum(counts: np.ndarray, members: Sequence[int]) -> np.ndarray:
    """Per-hash pooled abundance for one group."""
    if not len(members):
        return np.zeros(counts.shape[0], dtype=np.int64)
    return counts[:, list(members)].sum(axis=1, dtype=np.int64)


def _union_of(sums: Sequence[np.ndarray], t_pool: float) -> float:
    if not sums:
        return 0.0
    accumulated = sums[0] >= t_pool
    for pooled in sums[1:]:
        accumulated = accumulated | (pooled >= t_pool)
    return float(np.count_nonzero(accumulated))


def union_assemblable(counts: np.ndarray, groups: Sequence[Sequence[int]], th: Thresholds) -> float:
    """Distinct hashes assembled anywhere in the partition, counted once.

    This is the quantity a dereplicated catalogue is built from. Counting each group's content
    separately and adding it up rewards a partition for recovering one genome five times, which
    dereplication then throws away.
    """
    return _union_of([group_sum(counts, g) for g in groups], th.t_pool)


def summed_assemblable(
    counts: np.ndarray, groups: Sequence[Sequence[int]], th: Thresholds
) -> float:
    """Assemblable hashes added up over groups, counting shared content once per group."""
    return float(sum(np.count_nonzero(group_sum(counts, g) >= th.t_pool) for g in groups))


def rescued_hashes(counts: np.ndarray, members: Sequence[int], th: Thresholds) -> float:
    """Hashes no member holds at ``t_low`` or deeper that the group pools to ``t_pool``.

    This is the one place ``t_low`` is read. It is reported per group and nothing optimises it:
    summing it over groups is monotone in group size and was measured as a dead end (see this
    module's header and `metawrap2.modules.group_samples`). As a column it answers what pooling
    bought a group, which the union does not show per group.
    """
    if not len(members):
        return 0.0
    block = counts[:, list(members)]
    alone = block.max(axis=1) < th.t_low
    pooled = block.sum(axis=1, dtype=np.int64) >= th.t_pool
    return float(np.count_nonzero(alone & pooled))


def group_hashes(counts: np.ndarray, members: Sequence[int]) -> float:
    """Distinct hashes a group's co-assembly would have to hold.

    Peak assembler memory tracks distinct k-mer count rather than input bp, so this - not sample
    count, not Gbp - is what a memory budget caps. Measured over 25 co-assemblies of the gut
    cohort, peak RSS correlated with input reads at r = 0.985 and with sample count at only 0.924.
    """
    if not len(members):
        return 0.0
    return float(np.count_nonzero(group_sum(counts, members) > 0))


def evaluate(counts: np.ndarray, groups: Sequence[Sequence[int]], th: Thresholds) -> Partition:
    """Score a partition without changing it."""
    sums = [group_sum(counts, g) for g in groups]
    union = _union_of(sums, th.t_pool)
    summed = float(sum(np.count_nonzero(pooled >= th.t_pool) for pooled in sums))
    return Partition(
        groups=[list(g) for g in groups],
        union=union,
        redundancy=(summed / union) if union else 0.0,
        peak_hashes=max((float(np.count_nonzero(pooled > 0)) for pooled in sums), default=0.0),
    )


# --- partitions from a distance matrix ----------------------------------------------------


#: The similarities :func:`read_pairwise` keeps when the table has them.
PAIRWISE_FIELDS = ("containment", "max_containment", "jaccard", "average_containment")


def _average_containment(row: Dict[str, str]) -> Optional[float]:
    """Both containments' mean, from a row of a ``pairwise`` that predates the column.

    branchwater 0.9.14 added ``average_containment``; 0.9.11 to 0.9.13 write ``containment`` (the
    query's), ``jaccard`` and ``intersect_hashes``, from which the match's containment follows:
    the union is ``intersect / jaccard``, so the match holds ``union - intersect / containment +
    intersect`` hashes. None when a needed field is missing or not a number.
    """
    try:
        query = float(row["containment"])
        jaccard = float(row["jaccard"])
        shared = float(row["intersect_hashes"])
    except (KeyError, TypeError, ValueError):
        return None
    if shared <= 0 or query <= 0 or jaccard <= 0:
        return 0.0
    match_size = shared / jaccard - shared / query + shared
    match = shared / match_size if match_size > 0 else 0.0
    return (query + match) / 2.0


def read_pairwise(path: str) -> Dict[Tuple[str, str], Dict[str, float]]:
    """Read a branchwater ``pairwise`` CSV into a per-pair record, both orders.

    ``pairwise`` emits one row per unordered pair and omits self-pairs, so a caller must treat a
    missing diagonal as identity rather than as missing data.

    A record holds only the :data:`PAIRWISE_FIELDS` the table has, so :func:`distance_matrix`
    names a similarity it cannot find. They used to be zero-filled, and a plugin that wrote no
    ``average_containment`` column (before 0.9.14) made every distance 1.0 with no error. That
    column is derived from the others when it is missing.
    """
    pairs: Dict[Tuple[str, str], Dict[str, float]] = {}
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        header = set(reader.fieldnames or ())
        fields = [name for name in PAIRWISE_FIELDS if name in header]
        derive = "average_containment" not in header
        for row in reader:
            query, match = row.get("query_name"), row.get("match_name")
            if not query or not match:
                continue
            record = {}
            for field_name in fields:
                try:
                    record[field_name] = float(row.get(field_name) or 0.0)
                except ValueError:
                    record[field_name] = 0.0
            if derive:
                average = _average_containment(row)
                if average is not None:
                    record["average_containment"] = average
            pairs[(query, match)] = record
            pairs[(match, query)] = record
    return pairs


def distance_matrix(
    pairs: Dict[Tuple[str, str], Dict[str, float]],
    samples: Sequence[str],
    field_name: str = "average_containment",
) -> np.ndarray:
    """``1 - similarity`` in *samples* order, zero on the diagonal.

    ``average_containment`` is the default because cohorts differ in depth - the gut samples span
    150 MB to 540 MB per mate - and a one-sided containment reads a shallow sample inside a deep
    one as high similarity regardless of what the deep one holds. A pair with no row is treated as
    sharing nothing (distance 1.0), which is what ``pairwise`` means when it omits a pair.

    A *field_name* :func:`read_pairwise` does not keep raises, naming the fields it does, rather
    than giving a bare ``KeyError`` on the first pair that has a row.
    """
    held = set.intersection(*(set(record) for record in pairs.values())) if pairs else None
    if held is not None and field_name not in held:
        raise ValueError(
            "%r is not a similarity this pairwise table was read for; it holds %s"
            % (field_name, ", ".join(sorted(held)))
        )
    n = len(samples)
    distance = np.ones((n, n), dtype=float)
    np.fill_diagonal(distance, 0.0)
    for i in range(n):
        for j in range(i + 1, n):
            record = pairs.get((samples[i], samples[j]))
            value = float(record[field_name]) if record else 0.0
            distance[i, j] = distance[j, i] = max(0.0, 1.0 - value)
    return distance


def ward_partition(distance: np.ndarray, k: int, method: str = "ward") -> List[List[int]]:
    """Hierarchical clustering of a distance matrix, cut at *k* groups.

    This is MAGNETO's shape of answer (Churcheward et al., mSystems 2022: Ward linkage on a
    sample-by-sample distance, cut at k) on our own sketch distance. Deterministic and seconds
    rather than minutes, and on the gut cohort it recovered 82 dereplicated clean high-quality
    MAGs at k=2 and 67 at k=10 against the annealed partition's 89 - so it is the right choice
    when reproducibility matters more than the last few genomes, and it is also the seed the
    search below starts from.

    The cut is ``cut_tree``, which takes the top *k* branches of the tree and so always returns k
    groups when k < n. ``fcluster(criterion="maxclust")`` returns at most k and on some SciPy
    versions returns fewer: on a three-leaf average-linkage tree with merge heights 0.1 and 0.5 it
    gives one cluster under SciPy 1.11 and two under 1.18. A cut that quietly returns one group is
    a partition `divide` cannot refine, so the group count is taken from the tree instead.
    """
    # scipy is a declared dependency but is imported here, as everywhere else in this tree, so a
    # partial install fails in the function that needs it rather than at import time.
    from scipy.cluster.hierarchy import cut_tree, linkage
    from scipy.spatial.distance import squareform

    n = int(distance.shape[0])
    if k >= n:
        return [[i] for i in range(n)]
    if k <= 1:
        return [list(range(n))]
    condensed = np.array(distance, dtype=float)
    np.fill_diagonal(condensed, 0.0)
    # linkage needs exact symmetry; sketch distances can drift in the last bits.
    condensed = (condensed + condensed.T) / 2.0
    tree = linkage(squareform(condensed, checks=False), method=method)
    labels = [int(label) for label in cut_tree(tree, n_clusters=k).ravel()]
    return canonical([[i for i, label in enumerate(labels) if label == c] for c in set(labels)])


def canonical(groups: Sequence[Sequence[int]]) -> List[List[int]]:
    """Members sorted inside each group, groups ordered by their first member.

    Group labels end up in directory names and in every downstream step's argv, so the same
    partition must always be labelled the same way.
    """
    ordered = [sorted(int(i) for i in g) for g in groups if len(g)]
    ordered.sort(key=lambda g: g[0])
    return ordered


def _kept_labels(
    ordered: Sequence[Sequence[int]], samples: Sequence[str], given: Optional[Dict[str, str]]
) -> Optional[List[str]]:
    """*given*'s label per group, or ``None`` when *given* no longer describes this partition.

    Three ways it stops describing it: a grouped sample the table has no label for, a group whose
    members carry more than one label, and two groups carrying the same label. The first two are
    what a search that moved samples away from its seed looks like. The third would put two
    co-assemblies in one directory.
    """
    if not given:
        return None
    labels: List[str] = []
    for members in ordered:
        distinct = {given.get(samples[i], "").strip() for i in members}
        if len(distinct) != 1:
            return None
        label = distinct.pop()
        if not label:
            return None
        labels.append(label)
    if len(set(labels)) != len(labels):
        return None
    return labels


def group_names(
    groups: Sequence[Sequence[int]],
    samples: Sequence[str],
    given: Optional[Dict[str, str]] = None,
) -> List[str]:
    """One label per group of ``canonical(groups)``, in that order.

    *given* is the ``{sample: group}`` table the partition came from, when the caller has one. Its
    labels are used when they still describe this partition, so a curated ``groups.tsv`` read with
    ``--grouper none`` is written back under the names the user chose and the step is idempotent.
    The sheet-driven path in ``commands.run`` keeps a sheet's labels the same way.

    Without *given*, labels are ``G00``, ``G01``, ... unless every group holds one sample, in which
    case each group is named after its sample. That keeps a cohort with grouping off, or one the
    grouper left entirely unpooled, using the per-sample directory names it has today.
    """
    ordered = canonical(groups)
    kept = _kept_labels(ordered, samples, given)
    if kept is not None:
        return kept
    per_sample = all(len(members) == 1 for members in ordered)
    return [
        samples[members[0]] if per_sample else "G%02d" % number
        for number, members in enumerate(ordered)
    ]


def group_labels(
    groups: Sequence[Sequence[int]],
    samples: Sequence[str],
    given: Optional[Dict[str, str]] = None,
) -> List[Tuple[str, str]]:
    """``(sample, label)`` for every grouped sample, in input order.

    The labels are :func:`group_names`'. They are returned per sample index, so a cohort with two
    samples of the same name still gets one row per read set rather than one per name.
    """
    ordered = canonical(groups)
    names = group_names(ordered, samples, given)
    label_of: Dict[int, str] = {}
    for label, members in zip(names, ordered):
        for index in members:
            label_of[index] = label
    return [(samples[i], label_of[i]) for i in range(len(samples)) if i in label_of]


# --- the search ---------------------------------------------------------------------------


def repair_over_budget(
    counts: np.ndarray, groups: Sequence[Sequence[int]], budget_hashes: float
) -> List[List[int]]:
    """Move samples out of over-budget groups until every group fits, or nothing can move.

    The move and swap proposals below reject candidates that would breach the budget, but they
    never questioned the starting point, so a seed already over the cap stayed over it: at a 970 M
    k-mer budget a Jaccard seed with groups of 7 and 43 samples annealed to a reported peak of
    1,020 M and was still selected as the best arm for that budget. A result that violates its own
    constraint is worse than no result, because it is then compared against arms that honoured
    theirs.
    """
    members = [list(g) for g in groups]
    sums = [group_sum(counts, g) for g in members]
    for _ in range(counts.shape[1]):
        loads = [float(np.count_nonzero(pooled > 0)) for pooled in sums]
        worst = int(np.argmax(loads))
        if loads[worst] <= budget_hashes or len(members[worst]) <= 1:
            break
        # Shed the sample whose removal drops the most distinct hashes, into whichever other group
        # carries the least, so the repair converges instead of oscillating.
        shed, shed_load = members[worst][0], None
        for member in members[worst]:
            left = float(np.count_nonzero((sums[worst] - counts[:, member].astype(np.int64)) > 0))
            if shed_load is None or left < shed_load:
                shed, shed_load = member, left
        elsewhere = [load if index != worst else float("inf") for index, load in enumerate(loads)]
        destination = int(np.argmin(elsewhere))
        if destination == worst:
            break
        column = counts[:, shed].astype(np.int64)
        members[worst].remove(shed)
        members[destination].append(shed)
        sums[worst] = sums[worst] - column
        sums[destination] = sums[destination] + column
    return [list(g) for g in members]


def _fits(pooled: np.ndarray, budget_hashes: Optional[float]) -> bool:
    if budget_hashes is None:
        return True
    return float(np.count_nonzero(pooled > 0)) <= budget_hashes


def hill_climb(
    counts: np.ndarray,
    seed_groups: Sequence[Sequence[int]],
    th: Thresholds,
    *,
    max_passes: int = 40,
    max_group_samples: Optional[int] = None,
    budget_hashes: Optional[float] = None,
) -> Partition:
    """First-improvement local search on the union, from a seed partition.

    Each candidate is scored by recomputing only the two affected groups' pooled sums and
    re-unioning, so a candidate costs two column sums plus one pass over the hashes. That is what
    makes an exhaustive move-and-swap neighbourhood affordable.

    Swaps are tried after moves in each pass. A swap preserves both groups' sizes, so a balanced
    partition stays balanced; moves are what let the shape change when the caps allow it. A group
    is never emptied, so the partition keeps the group count the seed had.
    """
    groups = [list(g) for g in seed_groups]
    sums = [group_sum(counts, g) for g in groups]
    best = _union_of(sums, th.t_pool)
    trace = [best]
    moves = swaps = 0

    def union_with(replacements: Dict[int, np.ndarray]) -> float:
        return _union_of(
            [replacements.get(i, sums[i]) for i in range(len(groups))],
            th.t_pool,
        )

    for _ in range(max_passes):
        improved = False
        for source in range(len(groups)):
            if len(groups[source]) <= 1:
                continue  # never empty a group; that would change the group count
            for sample in list(groups[source]):
                column = counts[:, sample].astype(np.int64)
                shrunk = sums[source] - column
                for target in range(len(groups)):
                    if target == source:
                        continue
                    if (
                        max_group_samples is not None
                        and len(groups[target]) + 1 > max_group_samples
                    ):
                        continue
                    grown = sums[target] + column
                    if not _fits(grown, budget_hashes):
                        continue
                    candidate = union_with({source: shrunk, target: grown})
                    if candidate > best + 0.5:
                        groups[source].remove(sample)
                        groups[target].append(sample)
                        sums[source], sums[target] = shrunk, grown
                        best = candidate
                        moves += 1
                        improved = True
                        break
                if improved:
                    break
            if improved:
                break

        if not improved:
            for left in range(len(groups)):
                for right in range(left + 1, len(groups)):
                    for a in list(groups[left]):
                        column_a = counts[:, a].astype(np.int64)
                        for b in list(groups[right]):
                            column_b = counts[:, b].astype(np.int64)
                            swapped_left = sums[left] - column_a + column_b
                            swapped_right = sums[right] - column_b + column_a
                            if not (
                                _fits(swapped_left, budget_hashes)
                                and _fits(swapped_right, budget_hashes)
                            ):
                                continue
                            candidate = union_with({left: swapped_left, right: swapped_right})
                            if candidate > best + 0.5:
                                groups[left].remove(a)
                                groups[left].append(b)
                                groups[right].remove(b)
                                groups[right].append(a)
                                sums[left], sums[right] = swapped_left, swapped_right
                                best = candidate
                                swaps += 1
                                improved = True
                                break
                        if improved:
                            break
                    if improved:
                        break
                if improved:
                    break

        if not improved:
            break
        trace.append(best)

    result = evaluate(counts, groups, th)
    result.search = "hill_climb"
    result.moves = moves
    result.swaps = swaps
    result.trace = trace
    return result


def anneal(
    counts: np.ndarray,
    seed_groups: Sequence[Sequence[int]],
    th: Thresholds,
    *,
    budget_hashes: Optional[float] = None,
    max_group_samples: Optional[int] = None,
    iterations: int = 20000,
    t_start: float = 0.02,
    t_end: float = 0.0005,
    rng_seed: int = 0,
) -> Partition:
    """Simulated annealing on the union, because first-improvement search gets trapped.

    Measured on the gut cohort at k=5 under MAGNETO's own peak-memory budget (693.9 M distinct
    k-mers): first-improvement move-and-swap search was run from nine starting points and none
    beat MAGNETO's 381.1 M union, and MAGNETO's own partition could not be improved by a single
    move or swap. Annealing from three unrelated seeds reached 389.5-391.5 M at equal or lower
    peak memory. The landscape traps a greedy search because moving one sample out of a group
    drops that group below ``t_pool`` for a whole block of hashes at once, so every single change
    looks bad even when a pair of changes is good.

    Each proposal is a random move or swap, accepted with probability ``exp(delta / T)`` where
    delta is expressed as a fraction of the current union, so the temperature scale is
    dimensionless and transfers between cohorts of different size. Cooling is geometric: most of
    the exploration happens early, and the tail behaves like the local search it replaces.
    """
    rng = np.random.default_rng(rng_seed)
    groups = [list(g) for g in seed_groups]
    sums = [group_sum(counts, g) for g in groups]
    k = len(groups)
    current = _union_of(sums, th.t_pool)
    best_union = current
    best_groups = [list(g) for g in groups]
    moves = swaps = 0

    def union_with(replacements: Dict[int, np.ndarray]) -> float:
        return _union_of([replacements.get(i, sums[i]) for i in range(k)], th.t_pool)

    proposal: Tuple[int, Optional[int], np.ndarray, np.ndarray]
    for iteration in range(iterations):
        temperature = t_start * (t_end / t_start) ** (iteration / max(iterations - 1, 1))
        left = int(rng.integers(k))
        right = int(rng.integers(k))
        if left == right:
            continue

        if rng.random() < 0.5 and len(groups[left]) > 1:
            if max_group_samples is not None and len(groups[right]) + 1 > max_group_samples:
                continue
            moved = groups[left][int(rng.integers(len(groups[left])))]
            column = counts[:, moved].astype(np.int64)
            shrunk, grown = sums[left] - column, sums[right] + column
            if not _fits(grown, budget_hashes):
                continue
            candidate = union_with({left: shrunk, right: grown})
            proposal = (moved, None, shrunk, grown)
        else:
            if not groups[left] or not groups[right]:
                continue
            leaving = groups[left][int(rng.integers(len(groups[left])))]
            arriving = groups[right][int(rng.integers(len(groups[right])))]
            column_out = counts[:, leaving].astype(np.int64)
            column_back = counts[:, arriving].astype(np.int64)
            shrunk = sums[left] - column_out + column_back
            grown = sums[right] - column_back + column_out
            if not (_fits(shrunk, budget_hashes) and _fits(grown, budget_hashes)):
                continue
            candidate = union_with({left: shrunk, right: grown})
            proposal = (leaving, arriving, shrunk, grown)

        delta = (candidate - current) / max(current, 1.0)
        if delta >= 0 or rng.random() < np.exp(delta / max(temperature, 1e-9)):
            out_sample, back_sample, shrunk, grown = proposal
            groups[left].remove(out_sample)
            if back_sample is None:
                groups[right].append(out_sample)
                moves += 1
            else:
                groups[right].remove(back_sample)
                groups[left].append(back_sample)
                groups[right].append(out_sample)
                swaps += 1
            sums[left], sums[right] = shrunk, grown
            current = candidate
            if current > best_union:
                best_union = current
                best_groups = [list(g) for g in groups]

    result = evaluate(counts, best_groups, th)
    result.search = "anneal"
    result.moves = moves
    result.swaps = swaps
    result.proposals = iterations
    return result


def search_best(
    counts: np.ndarray,
    seed_groups: Sequence[Sequence[int]],
    th: Thresholds,
    *,
    budget_hashes: Optional[float] = None,
    max_group_samples: Optional[int] = None,
    iterations: int = 20000,
    rng_seed: int = 0,
) -> Partition:
    """Anneal and hill-climb from the same seed, and keep whichever scores higher.

    Annealing is stochastic and is not a free upgrade. On the gut cohort it beat hill climbing
    from all six seeds tried, but on the designed 20-sample cohort, where the landscape is one
    broad basin, annealing from a random seed recovered 135 of the 180 planted genomes where plain
    hill climbing from the same seed recovered 175. Both searches are cheap next to the assembly
    they plan, so both are run and the better union wins. Ties go to hill climbing, which is
    deterministic.
    """
    seed = canonical(seed_groups)
    if budget_hashes is not None:
        seed = repair_over_budget(counts, seed, budget_hashes)
    climbed = hill_climb(
        counts,
        seed,
        th,
        max_group_samples=max_group_samples,
        budget_hashes=budget_hashes,
    )
    annealed = anneal(
        counts,
        seed,
        th,
        budget_hashes=budget_hashes,
        max_group_samples=max_group_samples,
        iterations=iterations,
        rng_seed=rng_seed,
    )
    return annealed if annealed.union > climbed.union else climbed


def divide(
    counts: np.ndarray,
    th: Thresholds,
    budget_hashes: float,
    *,
    distance: Optional[np.ndarray] = None,
    max_splits: int = 64,
) -> List[List[int]]:
    """Split the cohort top-down until every group fits *budget_hashes*.

    Starts from the whole cohort - the quality ceiling, and what a user with unlimited memory
    would run - and repeatedly splits whichever group holds the most distinct hashes, which is the
    one breaching the budget. It stops as soon as every group fits, so the partition is as coarse
    as the memory allows and the group count emerges from the budget instead of being chosen.

    Each cut starts from average-linkage clustering of the group's own distance submatrix, because
    a cut along community structure is a better starting point than a greedy bipartition, and is
    then improved by the same moves and swaps used elsewhere.
    """
    groups: List[List[int]] = [list(range(counts.shape[1]))]
    for _ in range(max_splits):
        loads = [group_hashes(counts, g) for g in groups]
        # Heaviest first, but skip any group of one sample: a single sample over the ceiling cannot
        # be split, and stopping at it would leave a splittable group over the ceiling as well.
        # A stable sort, so two groups holding the same number of hashes (technical replicates do
        # this) are split in group order rather than in whichever order NumPy's quicksort leaves.
        over = [
            index
            for index in np.argsort([-load for load in loads], kind="stable")
            if loads[index] > budget_hashes and len(groups[index]) > 1
        ]
        if not over:
            break
        worst = int(over[0])
        pieces = _split_two(counts, groups[worst], th, distance)
        if len(pieces) < 2:
            break
        groups.pop(worst)
        groups.extend(pieces)
    return canonical(groups)


def _split_two(
    counts: np.ndarray,
    members: Sequence[int],
    th: Thresholds,
    distance: Optional[np.ndarray],
) -> List[List[int]]:
    """Split one group in two, keeping as much assemblable content as possible."""
    members = list(members)
    if len(members) < 2:
        return [members]
    if distance is not None:
        submatrix = distance[np.ix_(members, members)]
        halves = [
            [members[i] for i in half] for half in ward_partition(submatrix, 2, method="average")
        ]
    else:
        middle = len(members) // 2
        halves = [members[:middle], members[middle:]]
    halves = [half for half in halves if half]
    if len(halves) < 2:
        return [members]
    return hill_climb(counts, halves, th, max_passes=10).groups


# --- reporting ----------------------------------------------------------------------------


#: Columns of the per-group table, in order.
STATS_COLUMNS = (
    "group",
    "samples",
    "gbp",
    "distinct_kmers",
    "assemblable_kmers",
    "rescued_kmers",
    "union_contribution_kmers",
    "fits_ceiling",
    "members",
)


def stats_rows(
    matrix: SketchMatrix,
    groups: Sequence[Sequence[int]],
    th: Thresholds,
    *,
    budget_hashes: Optional[float] = None,
    given: Optional[Dict[str, str]] = None,
) -> List[Dict[str, object]]:
    """One row per group: size, Gbp, distinct k-mers, and its contribution to the union.

    The contribution is what the union loses if the group is dropped, which is the quantity the
    objective adds up: a group whose content every other group also pools contributes nothing,
    however much it assembles.

    ``gbp`` is the sketch's k-mer total for the group's samples, which is the sequence quantity
    available without re-reading the reads. It is within a read length per read of the bases.

    ``rescued_kmers`` is what pooling bought the group (see :func:`rescued_hashes`), and is the
    only column ``t_low`` enters.

    ``fits_ceiling`` answers the memory ceiling per group, in MetaWrap2's yes/no vocabulary
    (:func:`metawrap2.utils.flag_text`); it is blank when the run had no ceiling, as for any
    measurement that was not made. Only the largest group can breach it, but the column says which
    group that is without the reader converting hashes to k-mers.

    ``group`` is taken from :func:`group_names` by group position. A name-keyed lookup reported two
    groups under one label when a cohort held two samples of the same name, and the table then
    disagreed with ``groups.tsv``, which is written per index.
    """
    ordered = canonical(groups)
    labels = group_names(ordered, matrix.samples, given)
    sums = [group_sum(matrix.counts, g) for g in ordered]
    whole = _union_of(sums, th.t_pool)
    totals = matrix.kmers_per_sample
    rows: List[Dict[str, object]] = []
    for number, members in enumerate(ordered):
        others = [pooled for index, pooled in enumerate(sums) if index != number]
        without = _union_of(others, th.t_pool) if others else 0.0
        names = [matrix.samples[i] for i in members]
        gbp = float(totals[members].sum()) / 1e9 if totals.size else 0.0
        held = group_hashes(matrix.counts, members)
        rows.append(
            {
                "group": labels[number],
                "samples": len(members),
                "gbp": round(gbp, 3),
                "distinct_kmers": int(held * matrix.scaled),
                "assemblable_kmers": int(
                    np.count_nonzero(sums[number] >= th.t_pool) * matrix.scaled
                ),
                "rescued_kmers": int(rescued_hashes(matrix.counts, members, th) * matrix.scaled),
                "union_contribution_kmers": int((whole - without) * matrix.scaled),
                "fits_ceiling": flag_text(None if budget_hashes is None else held <= budget_hashes),
                "members": ";".join(names),
            }
        )
    return rows


def write_stats(path: str, rows: Sequence[Dict[str, object]]) -> None:
    """Write the per-group table, one row per group, columns in STATS_COLUMNS order."""
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(STATS_COLUMNS)
        for row in rows:
            writer.writerow([row[column] for column in STATS_COLUMNS])


def write_groups(
    path: str,
    groups: Sequence[Sequence[int]],
    samples: Sequence[str],
    given: Optional[Dict[str, str]] = None,
) -> None:
    """Write the ``sample<TAB>group`` table every consumer of a grouping reads.

    *given* is passed to :func:`group_names`, so a partition the user supplied keeps its own group
    names.
    """
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "group"])
        for sample, label in group_labels(groups, samples, given):
            writer.writerow([sample, label])


#: Group labels become directory names and are interpolated into every later step's argv, so these
#: are refused on the way in rather than at the first mkdir.
_BAD_IN_LABEL = ("/", "\\")


def read_groups(path: str) -> Dict[str, str]:
    """Read a ``sample<TAB>group`` table back, as ``{sample: group}``.

    A header row is required, as in ``diff_abundance -g``, so a file whose first line is data
    cannot silently lose a sample.

    A sample named twice is an error. The table folds to one entry per name, so a repeated name
    would drop a read set from the grouping without saying which. A group label that cannot be a
    directory name is an error for the same reason.
    """
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames or reader.fieldnames[:2] != ["sample", "group"]:
            raise ValueError(
                "%s must start with a 'sample<TAB>group' header line; found %r"
                % (path, ",".join(reader.fieldnames or []))
            )
        out: Dict[str, str] = {}
        for row in reader:
            sample, group = row.get("sample"), row.get("group")
            if not sample or not group:
                continue
            if sample in out:
                raise ValueError(
                    "%s lists the sample %r more than once (as %r and %r). Every sample belongs "
                    "to exactly one group, because every sample is assembled exactly once."
                    % (path, sample, out[sample], group)
                )
            if group in (".", "..") or any(bad in group for bad in _BAD_IN_LABEL):
                raise ValueError(
                    "%s gives the sample %r the group name %r, which cannot be a directory name. "
                    "Group names become assembly directory names." % (path, sample, group)
                )
            out[sample] = group
    return out


def groups_from_labels(labels: Dict[str, str], samples: Sequence[str]) -> List[List[int]]:
    """Turn ``{sample: group}`` into index groups, in *samples* order."""
    by_label: Dict[str, List[int]] = {}
    for index, sample in enumerate(samples):
        if sample in labels:
            by_label.setdefault(labels[sample], []).append(index)
    return canonical(list(by_label.values()))
