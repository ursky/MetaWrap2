"""Synthetic input bin sets for profiling :mod:`metawrap2.consolidation`.

The profiler needs an input of the shape the consolidation step really sees: three bin sets over
one co-assembly, each binner recovering most of the same genomes, so the overlap graph carries
triangles (a genome found by all three binners) and chains (a binner that split or merged a
genome). The sizes are calibrated against the measured runs in the paper repo:

* input bin counts per set, 129 to 719, and 1,921 bins in total on the Hadza sample;
* candidate pools of 1,801 to 8,225, which is 3.6 to 4.3 candidates per input bin
  (``23_preset_end_to_end/data/consolidator_cost_2_1_8.tsv``);
* bin lengths with a median near 3.2 Mb and a 95th percentile near 9.3 Mb, and contig counts of
  tens to low thousands (``04_binner_combinations/data/input_bins_checkm2.tsv``).

Nothing here reads a real dataset, so the profile is reproducible from the seed alone.
"""

from __future__ import annotations

import random
from typing import Dict, FrozenSet, List, Tuple

#: Mean contig length in a short-read MAG, used to turn a genome length into a contig count.
MEAN_CONTIG_BP = 18_000
#: Genome length distribution: lognormal in bp, clipped to this window.
GENOME_MEAN_LOG = 14.6  # exp(14.6) ~ 2.2 Mb
GENOME_SIGMA_LOG = 0.75
GENOME_MIN_BP = 300_000
GENOME_MAX_BP = 9_500_000

#: Per binner, the chance a given genome is recovered at all.
RECOVERY = 0.88
#: Genomes all three binners bin identically. These cost the pool almost nothing: the clique's
#: intersection and union both equal the input bin, so they are deduplicated by signature, and the
#: differences are empty. The fraction is what sets the pool size per input bin, and 0.20 puts it
#: at the 4.28 candidates per input bin measured on Hadza.
AGREEMENT = 0.20
#: Per recovered genome, the chance the binner splits it into two bins instead of one.
SPLIT = 0.12
#: Per recovered genome, the chance the binner merges it with the next genome.
MERGE = 0.05
#: Fraction of a recovered genome's contigs a binner captures, before splits.
RECALL_LOW, RECALL_HIGH = 0.85, 0.995
#: Fraction of a bin's contigs that come from other genomes.
CONTAMINATION_LOW, CONTAMINATION_HIGH = 0.0, 0.03


def _genome_contigs(rng: random.Random, index: int) -> Tuple[List[str], Dict[str, int]]:
    """Contig ids and lengths for one genome, named as MEGAHIT names them."""
    length = min(
        GENOME_MAX_BP,
        max(GENOME_MIN_BP, int(rng.lognormvariate(GENOME_MEAN_LOG, GENOME_SIGMA_LOG))),
    )
    count = max(1, round(length / MEAN_CONTIG_BP))
    names = ["k141_%d_%d" % (index, i) for i in range(count)]
    # Contig lengths spread around the mean so N50 is not degenerate.
    sizes = [max(1_000, int(rng.lognormvariate(9.2, 0.9))) for _ in names]
    scale = length / float(sum(sizes))
    return names, {n: max(1_000, int(s * scale)) for n, s in zip(names, sizes)}


def make_bin_sets(
    n_genomes: int,
    n_binners: int = 3,
    seed: int = 20261211,
) -> Tuple[Dict[str, FrozenSet[str]], Dict[str, int], Dict[str, List[str]]]:
    """Return ``(bins, lengths, per_set)``.

    *bins* maps ``"binsA/bin_001"`` to a contig set, the same naming the module gets from
    :func:`metawrap2.modules.bin_refinement._build_candidate_pool`. *per_set* lists the bin names
    of each set, so a caller can report the per-set counts the way the cost table does.
    """
    rng = random.Random(seed)
    genomes: List[List[str]] = []
    lengths: Dict[str, int] = {}
    for index in range(n_genomes):
        names, sizes = _genome_contigs(rng, index)
        genomes.append(names)
        lengths.update(sizes)
    every_contig = [c for g in genomes for c in g]
    agreed = {index for index in range(n_genomes) if rng.random() < AGREEMENT}

    bins: Dict[str, FrozenSet[str]] = {}
    per_set: Dict[str, List[str]] = {}
    for b in range(n_binners):
        label = "bins%s" % chr(ord("A") + b)
        produced: List[FrozenSet[str]] = []
        for index, contigs in enumerate(genomes):
            if rng.random() > RECOVERY:
                continue
            if index in agreed:
                produced.append(frozenset(contigs))
                continue
            recall = rng.uniform(RECALL_LOW, RECALL_HIGH)
            keep = rng.sample(contigs, max(1, int(len(contigs) * recall)))
            if rng.random() < MERGE and index + 1 < len(genomes):
                other = genomes[index + 1]
                keep = keep + rng.sample(other, max(1, int(len(other) * 0.5)))
            dirt = rng.uniform(CONTAMINATION_LOW, CONTAMINATION_HIGH)
            n_dirt = int(len(keep) * dirt)
            if n_dirt:
                keep = keep + rng.sample(every_contig, n_dirt)
            if rng.random() < SPLIT and len(keep) > 3:
                cut = len(keep) // 2
                produced.append(frozenset(keep[:cut]))
                produced.append(frozenset(keep[cut:]))
            else:
                produced.append(frozenset(keep))
        names = []
        for number, contigs in enumerate(produced, start=1):
            name = "%s/bin_%03d" % (label, number)
            bins[name] = contigs
            names.append(name)
        per_set[label] = names
    return bins, lengths, per_set


def synthetic_scores(pool, seed: int = 7) -> Dict[str, Tuple[float, float]]:
    """CheckM2-shaped ``{signature: (completeness, contamination)}`` for a pool.

    Selection cost depends on how many candidates are admitted, so the distribution matters:
    roughly a third of candidates score high, and contamination is mostly low with a dirty tail.
    """
    rng = random.Random(seed)
    scores: Dict[str, Tuple[float, float]] = {}
    for key in sorted(pool):
        if rng.random() < 0.35:
            completeness = rng.uniform(70.0, 100.0)
        else:
            completeness = rng.uniform(0.0, 70.0)
        contamination = min(100.0, max(0.0, rng.lognormvariate(0.4, 1.3)))
        scores[key] = (completeness, contamination)
    return scores
