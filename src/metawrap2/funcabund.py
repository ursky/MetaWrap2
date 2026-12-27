"""Gene and pathway abundance per genome, extended to whole samples.

For gene family *g* in sample *s*, summing over genomes *k*:

    A(g,s) = sum_k  n(g,k) * abundance(k,s)

where ``n(g,k)`` is the copy number of *g* in genome *k* and ``abundance(k,s)`` is that genome's
abundance in that sample.

``abundance(k,s)`` has to be proportional to the number of cells of genome *k*. Coverage-based
abundances (CoverM ``relative_abundance``, ``trimmed_mean``, mean depth, salmon's per-bin
median contig TPM) already are, and must not be divided by genome size. Two kinds of number scale with
cells times genome length and are divided by it once: read counts (raw counts, salmon
``NumReads``) and a fraction of the sample's sequence (sylph ``Sequence_abundance``, what
``quant_bins`` writes by default). Left undivided, a 6 Mb genome counts three times as much as a 2
Mb genome with the same number of cells. For MAGs, incompleteness cancels in
``aligned_bases / MAG_length``, so it biases the gene content term ``n(g,k)``, not the abundance
term.

Two units are reported, one file each:

=================================  ==========================================================
unit                               what it is comparable across
=================================  ==========================================================
``relative``                       composition within one sample; compositional, so it needs
                                   CoDA methods and must not go into a raw t-test
``per_genome_equivalent``          samples: mean copies per cell of the annotated genomes,
                                   ``A(g,s) / sum_k w(k,s)`` over the annotated genomes *k*
=================================  ==========================================================

``per_genome_equivalent`` divides by the summed cell-proportional abundance of the annotated
genomes in that sample, so the abundance unit cancels: a percentage table and a fraction table
give the same value, and so does the same community sequenced twice as deep. A single-copy KO
that every annotated genome carries is 1.0. It describes the cells of the annotated genomes only;
SingleM's read fraction does not convert it to the whole community, because a share of reads is
not a share of cells.

A per-kilobase unit is not offered. It would need a length for each KO or module, and a KO is a
set of genes of different lengths, so there is no length to divide by. Read counts are made
cell-proportional through :attr:`GenomeAbundance.cell_proportional` instead.

The module also reports the fraction of a sample's functional signal attributable to MAGs. Across
92,187 metagenomes about 10% of assembled base pairs reach a medium- or high-quality MAG, and the
unbinned remainder is not a random sample, so a MAG-only profile covers part of the community.
"""

from __future__ import annotations

import csv
import json
import os
from collections import defaultdict
from dataclasses import dataclass
from enum import Enum
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple


class Unit(Enum):
    """The denominator a value is expressed over. Written on every row.

    Every member is written to a file, so a reader who sees one here can look for the table. A
    ``length_normalised`` member was declared with no writer, which sent readers looking for a
    ``*_length_normalised.tsv`` that is never produced.
    """

    RELATIVE = "relative"
    PER_GENOME_EQUIVALENT = "per_genome_equivalent"


#: What each unit may be compared across. Written into the output beside each value.
UNIT_COMPARABLE: Mapping[str, str] = {
    Unit.RELATIVE.value: "within one sample only; compositional, needs CoDA methods",
    Unit.PER_GENOME_EQUIVALENT.value: (
        "across samples; mean copies per cell of the annotated genomes in the sample"
    ),
}


class AbundanceKind(Enum):
    """Whether an abundance number is per cell already, or scales with genome length too.

    Determines whether genome size is divided out. Treating coverage as counts would divide by
    length twice and under-estimate large genomes; treating a sequence fraction as coverage does
    not divide at all and over-estimates them.
    """

    #: CoverM relative_abundance / trimmed_mean, salmon's per-bin median contig TPM, mean depth.
    COVERAGE = "coverage"
    #: Raw mapped-read counts, salmon NumReads.
    READ_COUNT = "read_count"
    #: A share of the sample's sequence: sylph Sequence_abundance, quant_bins' default.
    SEQUENCE_FRACTION = "sequence_fraction"


#: The kinds whose values are divided by genome length.
LENGTH_SCALED_KINDS = frozenset({AbundanceKind.READ_COUNT, AbundanceKind.SEQUENCE_FRACTION})

#: The kind of number each ``quant_bins --quantifier`` writes in ``bin_abundance_table.tsv``. sylph's
#: ``Sequence_abundance`` is the share of the sample's sequence a bin accounts for (quant_bins'
#: SYLPH_ABUNDANCE_COLUMN), which scales with genome length; the other three are coverages.
QUANTIFIER_KIND: Mapping[str, AbundanceKind] = {
    "sylph": AbundanceKind.SEQUENCE_FRACTION,
    "coverm": AbundanceKind.COVERAGE,
    "salmon": AbundanceKind.COVERAGE,
    "depth": AbundanceKind.COVERAGE,
}


@dataclass(frozen=True)
class TableOrigin:
    """What ``quant_bins`` recorded about the run that wrote an abundance table."""

    quantifier: Optional[str]
    #: The bin folder it quantified, as recorded (possibly a path on another machine).
    bins: Optional[str]


def table_origin(table_path: str) -> TableOrigin:
    """The quantifier and bin folder from the ``run_config.json`` beside *table_path*.

    Both are None when there is no record, or the record is not a ``quant_bins`` run.
    """
    try:
        with open(
            os.path.join(os.path.dirname(os.path.abspath(table_path)), "run_config.json")
        ) as fh:
            record = json.load(fh)
    except (OSError, ValueError):
        return TableOrigin(None, None)
    if not isinstance(record, dict) or record.get("module") not in (None, "quant_bins"):
        return TableOrigin(None, None)
    parameters = record.get("parameters") or {}
    quantifier = parameters.get("quantifier")
    bins = parameters.get("bins")
    return TableOrigin(
        quantifier if isinstance(quantifier, str) else None,
        bins if isinstance(bins, str) else None,
    )


def genome_lengths(bins_dir: str) -> Dict[str, int]:
    """Genome length in bp per bin, keyed on :func:`metawrap2.constants.bin_label`."""
    from .constants import bin_label
    from .io.seqio import fasta_files, iter_fasta

    return {
        bin_label(os.path.basename(path)): sum(len(sequence) for _h, sequence in iter_fasta(path))
        for path in fasta_files(bins_dir)
    }


#: The ``--abundance-kind`` value that takes the kind from the quant_bins run that wrote the table.
AUTO_KIND = "auto"


@dataclass(frozen=True)
class ResolvedKind:
    """What an abundance table holds, and the genome lengths it needs, for one module run."""

    kind: AbundanceKind
    #: genome -> length in bp, for a :data:`LENGTH_SCALED_KINDS` table; None otherwise.
    lengths: Optional[Dict[str, int]]
    #: Where the kind and the lengths were taken from, for the log.
    notes: Tuple[str, ...] = ()


def resolve_kind(
    table_path: str,
    requested: str,
    genome_lengths_path: Optional[str] = None,
    bins_dir: Optional[str] = None,
) -> ResolvedKind:
    """The kind of *table_path*'s values and, when they scale with length, the genome lengths.

    *requested* is ``--abundance-kind``: :data:`AUTO_KIND` reads the quantifier from the
    ``run_config.json`` quant_bins leaves beside its table (:func:`table_origin`). Lengths come
    from *genome_lengths_path* (``genome<TAB>length_bp``), else *bins_dir*, else the bin folder
    quant_bins recorded, if it is on this machine. Raises ValueError, with what to pass, when
    either cannot be settled.
    """
    from .constants import bin_label

    origin = table_origin(table_path)
    notes: List[str] = []
    if requested == AUTO_KIND:
        found = QUANTIFIER_KIND.get(origin.quantifier or "")
        if found is None:
            raise ValueError(
                "cannot tell what %s holds: there is no quant_bins run_config.json beside it "
                "naming the quantifier. Pass --abundance-kind: sequence_fraction for sylph "
                "(quant_bins' default), coverage for coverm, salmon or depth, read_count for "
                "mapped read counts." % table_path
            )
        kind = found
        notes.append(
            "%s was written by quant_bins --quantifier %s, so it is read as %s"
            % (os.path.basename(table_path), origin.quantifier, kind.value)
        )
    else:
        kind = AbundanceKind(requested)
    if kind not in LENGTH_SCALED_KINDS:
        return ResolvedKind(kind, None, tuple(notes))
    if genome_lengths_path:
        lengths: Dict[str, int] = {}
        with open(genome_lengths_path) as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                try:
                    lengths[bin_label(parts[0])] = int(float(parts[1]))
                except (IndexError, ValueError):
                    continue
        return ResolvedKind(kind, lengths, tuple(notes))
    folder = bins_dir or (origin.bins if origin.bins and os.path.isdir(origin.bins) else None)
    if folder and os.path.isdir(folder):
        notes.append("genome lengths measured from %s" % folder)
        return ResolvedKind(kind, genome_lengths(folder), tuple(notes))
    raise ValueError(
        "--abundance-kind %s is divided by genome length, so it needs --genome-lengths or "
        "--bins%s. A share of sequence or a read count grows with genome length; undivided, a 6 Mb "
        "genome weighs three times as much as a 2 Mb genome with as many cells."
        % (
            kind.value,
            (" (quant_bins recorded %s, which is not here)" % origin.bins) if origin.bins else "",
        )
    )


def per_cell_table(
    values: Mapping[str, Mapping[str, float]],
    kind: AbundanceKind,
    lengths: Optional[Mapping[str, int]],
) -> Dict[str, Dict[str, float]]:
    """sample -> genome -> abundance, made proportional to cells.

    A :data:`LENGTH_SCALED_KINDS` value is divided by its genome's length and multiplied by the
    mean length of the genomes with one, so the numbers keep the magnitude of the input (a genome
    of average length keeps its value). A genome with no length gets 0. Other kinds are returned
    unchanged.
    """
    if kind not in LENGTH_SCALED_KINDS:
        return {sample: dict(genomes) for sample, genomes in values.items()}
    known = [length for length in (lengths or {}).values() if length]
    mean = sum(known) / float(len(known)) if known else 0.0
    return {
        sample: {
            genome: (value * mean / (lengths or {})[genome]) if (lengths or {}).get(genome) else 0.0
            for genome, value in genomes.items()
        }
        for sample, genomes in values.items()
    }


@dataclass(frozen=True)
class GenomeAbundance:
    """One genome's abundance in one sample, and what kind of number it is."""

    genome: str
    sample: str
    value: float
    kind: AbundanceKind
    #: Needed only to convert a read count or a sequence fraction into something cell-proportional.
    #: None for coverage.
    genome_length_bp: Optional[int] = None

    @property
    def cell_proportional(self) -> float:
        """The abundance as a per-cell quantity, whichever kind it started as.

        Coverage is returned as is. A read count or a sequence fraction is divided by genome length
        (0.0 if unknown).
        """
        if self.kind not in LENGTH_SCALED_KINDS:
            return self.value
        if not self.genome_length_bp:
            return 0.0
        return self.value / float(self.genome_length_bp)


def feature_abundance(
    per_genome: Mapping[str, Mapping[str, float]],
    abundances: Sequence[GenomeAbundance],
) -> Dict[str, Dict[str, float]]:
    """sample -> feature -> abundance, from per-genome feature counts and genome abundances.

    *per_genome* is genome -> feature -> copy number (a KO count, a module completeness, whatever
    the caller is propagating). A genome with no abundance entry for a sample contributes nothing to
    that sample.
    """
    out: Dict[str, Dict[str, float]] = defaultdict(lambda: defaultdict(float))
    for entry in abundances:
        features = per_genome.get(entry.genome)
        if not features:
            continue
        scale = entry.cell_proportional
        if not scale:
            continue
        for feature, copies in features.items():
            out[entry.sample][feature] += copies * scale
    return {sample: dict(features) for sample, features in out.items()}


def to_relative(features: Mapping[str, float]) -> Dict[str, float]:
    """Shares of the sample's total, summing to 1. Compositional: see UNIT_COMPARABLE."""
    total = sum(features.values())
    if not total:
        return {feature: 0.0 for feature in features}
    return {feature: value / total for feature, value in features.items()}


def to_genome_equivalents(
    features: Mapping[str, float], genome_equivalents: float
) -> Dict[str, float]:
    """Copies per genome equivalent: the cross-sample comparable unit.

    *genome_equivalents* is the summed cell-proportional abundance of the genomes behind
    *features* in that sample (:func:`genome_equivalents`), in the same unit as *features*, so the
    unit cancels. The result is the mean copy number per cell of those genomes, which does not
    depend on sequencing depth or on whether the table was a percentage.

    It replaces a division by SingleM's prokaryotic read fraction, which left the abundance unit
    in place: 100 times too large for a percentage table, and proportional to sequencing depth for
    a coverage table.
    """
    if genome_equivalents <= 0:
        raise ValueError(
            "genome_equivalents must be positive; %r would make every value infinite"
            % (genome_equivalents,)
        )
    return {feature: value / genome_equivalents for feature, value in features.items()}


def genome_equivalents(
    abundances: Sequence[GenomeAbundance], genomes: Iterable[str]
) -> Dict[str, float]:
    """sample -> summed cell-proportional abundance of *genomes*, the denominator of
    :func:`to_genome_equivalents`."""
    wanted = set(genomes)
    totals: Dict[str, float] = defaultdict(float)
    for entry in abundances:
        if entry.genome in wanted:
            totals[entry.sample] += entry.cell_proportional
    return dict(totals)


@dataclass(frozen=True)
class Assignable:
    """How much of a sample's functional signal a MAG-based profile accounts for."""

    sample: str
    #: Total abundance of all genomes observed in the sample, binned or not.
    total_abundance: float
    #: Abundance of the genomes that have functional annotation.
    annotated_abundance: float
    #: Share of the community SingleM says the bins represent, when `singlem appraise` has run.
    binned_fraction_of_community: Optional[float] = None

    @property
    def assignable_fraction(self) -> float:
        if not self.total_abundance:
            return 0.0
        return self.annotated_abundance / self.total_abundance


def assignable(
    abundances: Sequence[GenomeAbundance],
    annotated_genomes: Iterable[str],
    binned_fraction: Optional[Mapping[str, float]] = None,
) -> List[Assignable]:
    """Per-sample fraction of abundance covered by annotated genomes.

    ``assignable_fraction`` is relative to the genomes in the abundance table (were all quantified
    MAGs annotated). ``binned_fraction_of_community``, from SingleM, is relative to the whole
    community (what fraction of cells a MAG represents), and is usually much smaller.
    """
    annotated = set(annotated_genomes)
    totals: Dict[str, float] = defaultdict(float)
    covered: Dict[str, float] = defaultdict(float)
    for entry in abundances:
        value = entry.cell_proportional
        totals[entry.sample] += value
        if entry.genome in annotated:
            covered[entry.sample] += value
    return [
        Assignable(
            sample=sample,
            total_abundance=total,
            annotated_abundance=covered.get(sample, 0.0),
            binned_fraction_of_community=(binned_fraction or {}).get(sample),
        )
        for sample, total in sorted(totals.items())
    ]


#: Columns of the feature abundance table.
ABUNDANCE_COLUMNS: Tuple[str, ...] = (
    "sample",
    "feature",
    "feature_type",
    "value",
    "unit",
    "comparable_across",
    "abundance_kind",
    "n_genomes_contributing",
)

#: Columns of the assignable-fraction table.
ASSIGNABLE_COLUMNS: Tuple[str, ...] = (
    "sample",
    "total_abundance",
    "annotated_abundance",
    "assignable_fraction",
    "binned_fraction_of_community",
    "caveat",
)

#: Printed in every assignable row.
ASSIGNABLE_CAVEAT = (
    "a MAG-based functional profile describes only the binned fraction of the sample; "
    "across 92,187 metagenomes ~10% of assembled bp reach a medium- or high-quality MAG, "
    "and the unbinned remainder is a biased subset"
)


def abundance_rows(
    sample: str,
    features: Mapping[str, float],
    unit: Unit,
    feature_type: str,
    kind: AbundanceKind,
    contributors: Optional[Mapping[str, int]] = None,
) -> List[Dict[str, object]]:
    return [
        {
            "sample": sample,
            "feature": feature,
            "feature_type": feature_type,
            "value": "%.6g" % value,
            "unit": unit.value,
            "comparable_across": UNIT_COMPARABLE[unit.value],
            "abundance_kind": kind.value,
            "n_genomes_contributing": (contributors or {}).get(feature, 0),
        }
        for feature, value in sorted(features.items(), key=lambda kv: (-kv[1], kv[0]))
    ]


def assignable_row(entry: Assignable) -> Dict[str, object]:
    return {
        "sample": entry.sample,
        "total_abundance": "%.6g" % entry.total_abundance,
        "annotated_abundance": "%.6g" % entry.annotated_abundance,
        "assignable_fraction": "%.4f" % entry.assignable_fraction,
        "binned_fraction_of_community": (
            ""
            if entry.binned_fraction_of_community is None
            else "%.4f" % entry.binned_fraction_of_community
        ),
        "caveat": ASSIGNABLE_CAVEAT,
    }


def contributors_per_feature(
    per_genome: Mapping[str, Mapping[str, float]],
    abundances: Sequence[GenomeAbundance],
    sample: str,
) -> Dict[str, int]:
    """How many genomes contribute to each feature in one sample.

    Distinguishes a feature carried by one genome from one carried by many at the same abundance.

    A copy number of 0 is not a contribution, which is how :func:`feature_abundance` treats it.
    Counting those genomes inflated every count with genomes that do not carry the feature.
    """
    counts: Dict[str, int] = defaultdict(int)
    present = {
        entry.genome for entry in abundances if entry.sample == sample and entry.cell_proportional
    }
    for genome in present:
        for feature, copies in per_genome.get(genome, {}).items():
            if copies:
                counts[feature] += 1
    return dict(counts)


#: Column names `singlem microbial_fraction` uses for the figure, current and older. Checked
#: against singlem 0.21.4's read_fraction.py.
SINGLEM_FRACTION_COLUMNS: Tuple[str, ...] = (
    "read_fraction",
    "prokaryotic_fraction",
    "bacterial_archaeal_fraction",
)


def parse_singlem_fraction(path: str) -> Dict[str, float]:
    """sample -> prokaryotic fraction (0-1), from ``singlem microbial_fraction``.

    SingleM writes a percentage (``read_fraction.py`` computes ``account / metagenome_size * 100``,
    capped at 100), so the value is always divided by 100. Inferring the unit from the magnitude
    would misread a host-dominated sample at 0.8% as 0.8 (80%).
    """
    out: Dict[str, float] = {}
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = reader.fieldnames or []
        column = next((name for name in SINGLEM_FRACTION_COLUMNS if name in fields), None)
        if column is None:
            raise KeyError(
                "%s has none of the expected fraction columns %r; found %r"
                % (path, SINGLEM_FRACTION_COLUMNS, fields)
            )
        sample_column = "sample" if "sample" in fields else fields[0]
        for row in reader:
            raw = (row.get(column) or "").strip().rstrip("%")
            try:
                value = float(raw)
            except ValueError:
                continue
            if value > 100.0:
                raise ValueError(
                    "%s reports %s=%g for sample %r, above 100%%. The column is not a "
                    "percentage; check that this is the right file."
                    % (path, column, value, row[sample_column])
                )
            out[row[sample_column]] = value / 100.0
    return out
