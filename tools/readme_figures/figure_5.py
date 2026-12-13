"""Figure 5: filtering reads before assembly, one panel per dataset.

One row is one treatment, and the same rows sit at the same heights in every panel, on the row
pitch of figure_2.py and figure_3.py, so the three read at one scale. A treatment a panel cannot
measure keeps its row and its label and is drawn as an open stub, never as a zero.

The figure measures whether the filter reaches the same genomes as every read, and as the published
alternative, after discarding far more of the reads. The share of read pairs removed is printed
beside every count, as a text column outside the axes, so a row gives the genome count and the
share of the data it came from.

a, b, the two real datasets, which have no gold standard and are scored per bin with CheckM2 and
GUNC: the bar is clean MAGs with the near-complete subset dark inside it. c-f, the four simulated
datasets, scored against their de-anonymised gold standard, which never consults CheckM2: the bar
is genomes recovered at >=50% of their length with the >=90% subset dark inside, the same two-tier
idiom. Each panel also prints every arm's assembly wall clock in hours beside its bars, the `all
reads` row included, so each arm's assembly time sits on the same row as its genome counts.
g, the same assembly hours as a series per arm. h, what the filtering step itself cost, wall clock
and CPU time as two series, because the two order the arms differently. The filtering step is kept
out of the per-row hours: its cost belongs to the removal method rather than to the assembly, and
h is where the two are compared.

Two controls, each drawn as its own row: every read at the top, and a random subsample drawn to a
filter arm's own read count directly below the arm it controls for, so an arm and its control
differ only in which reads were discarded.

Two caveats hold throughout. Depth always comes from the raw reads, so no arm's binner is fed a
flattened coverage signal. And each dataset is concatenated into one read pair before coverage, so
the depth table carries one abundance column: absolute counts are below what per-sample depth
gives, identically for every arm, so a difference between arms is readable and an absolute count is
not.

A measurement that was not made is drawn as a stub. Assembly precision is not measured for any
arm, so no panel reports it.

The counts and costs are the measurements the read-filtering tables in docs/benchmarks.md carry.
Run this file to regenerate docs/figures/figure_5.png.
"""

import io
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------------------------
# Rows. One order for every panel: the MetaWrap2 arm, then the two competing tools, then the
# controls, with each random control under the arm whose read count it matches.
# ---------------------------------------------------------------------------------------------
ROW_GROUPS = [["none"], ["mw2norm_a10"], ["diginorm", "bbnorm"], ["random_a10"]]
ROW_KEYS = [k for group in ROW_GROUPS for k in group]
# A row label names what a reader would run. The filter row is `assembly --filter-reads`, which
# runs the vendored mw2norm build at the operating point it uses with no flags, and that is the
# arm drawn here; the flag is off by default. It is not labelled with a release, because the
# release that first shipped the filter could not run it. `diginorm` is the command
# `normalize-by-median` of khmer, so its row carries the package the command came from.
ROW_LABELS = {
    "none": "all reads",
    "mw2norm_a10": "MetaWrap2 --filter-reads",
    "diginorm": "khmer 2.1.1",
    "bbnorm": "bbnorm 39.06",
    "random_a10": "random read subsample",
}
BOLD_ROWS = {"mw2norm_a10"}
CONTROL_ROWS = {"none", "random_a10"}

#: Panels a and b, the two real datasets: (clean HQ, clean near-complete). Clean means the per-bin
#: join of CheckM2 >=70% / <=10% with a GUNC pass, near-complete the same at >=90% / <=5%, over
#: two-set bin sets (metaBAT2 with SemiBin2, then refinement) at 2.1.8. The all-reads controls were
#: re-binned under 2.1.8 from the end-to-end assemblies of figure_2.py.
CLEAN = {
    "hadza": {
        "none": (180, 57),
        "mw2norm": (198, 70),
        "mw2norm_a10": (198, 85),
        "diginorm": (187, 87),
        "bbnorm": (166, 69),
        "subsample": (97, 39),
        "random_a10": (100, 38),
    },
    "fmt": {
        "none": (79, 35),
        "mw2norm": (85, 43),
        "mw2norm_a10": (90, 49),
        "diginorm": (76, 38),
        "bbnorm": (80, 48),
        "subsample": (34, 16),
        "random_a10": (37, 24),
    },
}
#: Clean MAGs of the four simulated datasets, which c to f score against truth instead. They are
#: here because the alpha comparison and the two matched-depth pairs are clean-MAG results on all
#: six datasets, and the text quotes them; no panel draws these.
CLEAN_SIMULATED = {
    "cami3_toy": {
        "none": (232, 98, 57),
        "mw2norm": (237, 95, 51),
        "mw2norm_a10": (233, 101, 62),
        "diginorm": (242, 97, 55),
        "bbnorm": (215, 89, 57),
        "subsample": (169, 62, 35),
        "random_a10": (166, 74, 47),
    },
    "cami2_gi": {
        "none": (136, 61, 39),
        "mw2norm": (136, 72, 37),
        "mw2norm_a10": (140, 73, 35),
        "diginorm": (137, 70, 41),
        "bbnorm": (79, 52, 39),
        "subsample": (97, 52, 28),
        "random_a10": (95, 48, 25),
    },
    "cami2_oral": {
        "none": (130, 65, 36),
        "mw2norm": (135, 66, 38),
        "mw2norm_a10": (135, 63, 37),
        "diginorm": (134, 69, 43),
        "bbnorm": (72, 42, 30),
        "subsample": (92, 41, 26),
        "random_a10": (90, 38, 25),
    },
    "cami2_skin": {
        "none": (137, 53, 30),
        "mw2norm": (146, 52, 23),
        "mw2norm_a10": (147, 54, 28),
        "diginorm": (149, 61, 32),
        "bbnorm": (54, 27, 17),
        "subsample": (64, 27, 14),
        "random_a10": (63, 21, 8),
    },
}

#: Panels c to f: (genomes at >=50% of their length, genomes at >=90%). minimap2 asm5 against the
#: de-anonymised gold standard, recall per reference genome; the scoring script refuses to report
#: if under 50% of gold sequences join. This is assembly recall: a genome in the assembly still has
#: to bin.
RECALL = {
    "cami3_toy": {
        "none": (154, 107),
        "mw2norm": (145, 86),
        "mw2norm_a10": (159, 99),
        "diginorm": (170, 109),
        "bbnorm": (160, 108),
        "subsample": (142, 82),
        "random_a10": (144, 85),
    },
    "cami2_gi": {
        "none": (67, 34),
        "mw2norm": (67, 33),
        "mw2norm_a10": (68, 37),
        "diginorm": (66, 33),
        "bbnorm": (54, 32),
        "subsample": (51, 30),
        "random_a10": (51, 28),
    },
    "cami2_oral": {
        "none": (57, 28),
        "mw2norm": (53, 30),
        "mw2norm_a10": (55, 29),
        "diginorm": (57, 30),
        "bbnorm": (44, 21),
        "subsample": (37, 18),
        "random_a10": (37, 19),
    },
    "cami2_skin": {
        "none": (47, 20),
        "mw2norm": (47, 19),
        "mw2norm_a10": (47, 20),
        "diginorm": (46, 22),
        "bbnorm": (32, 15),
        "subsample": (23, 9),
        "random_a10": (23, 9),
    },
}

#: The text column beside every count panel: share of read pairs removed, per cent. Exact for the
#: MetaWrap2 arms, which report their own pairs in and kept, and counted from the output reads for
#: the others. A random subsample is drawn to the read count of the arm above it; one such pair was
#: counted both ways and agreed to 0.02 points.
REMOVED = {
    "mw2norm": {
        "hadza": 74.71,
        "fmt": 83.15,
        "cami3_toy": 84.95,
        "cami2_gi": 59.39,
        "cami2_oral": 65.10,
        "cami2_skin": 70.41,
    },
    "mw2norm_a10": {
        "hadza": 70.60,
        "fmt": 80.38,
        "cami3_toy": 80.40,
        "cami2_gi": 59.09,
        "cami2_oral": 64.61,
        "cami2_skin": 69.47,
    },
    "diginorm": {
        "hadza": 65.93,
        "fmt": 76.13,
        "cami3_toy": 76.74,
        "cami2_gi": 27.37,
        "cami2_oral": 29.93,
        "cami2_skin": 35.67,
    },
    "bbnorm": {
        "hadza": 34.18,
        "fmt": 59.59,
        "cami3_toy": 42.06,
        "cami2_gi": 42.27,
        "cami2_oral": 63.17,
        "cami2_skin": 71.56,
    },
    "subsample": {
        "hadza": 74.71,
        "fmt": 83.15,
        "cami3_toy": 84.94,
        "cami2_gi": 59.40,
        "cami2_oral": 65.10,
        "cami2_skin": 70.40,
    },
}
#: The random control is drawn to the filter's read count, so its removal share is the filter's.
#: That was checked on the other exponent's pair, where both arms were
#: counted from their output reads and agreed to 0.02 percentage points, so the figure prints the
#: number rather than the word "matched".
REMOVED["none"] = {
    "hadza": 0.0,
    "fmt": 0.0,
    "cami3_toy": 0.0,
    "cami2_gi": 0.0,
    "cami2_oral": 0.0,
    "cami2_skin": 0.0,
}
REMOVED["random_a10"] = dict(REMOVED["mw2norm_a10"])

#: Assembly recall against the same gold standard: the share of gold base pairs an arm's assembly
#: recovers, pooled over the dataset's reference genomes. The bars of c to f count genomes at two
#: completeness thresholds; this is the same measurement read as a fraction of the truth, the
#: share of what is there that the arm assembled.
POOLED = {
    "cami3_toy": {
        "none": 4.20,
        "mw2norm_a10": 4.23,
        "diginorm": 4.29,
        "bbnorm": 4.34,
        "random_a10": 3.95,
    },
    "cami2_gi": {
        "none": 28.10,
        "mw2norm_a10": 28.42,
        "diginorm": 28.49,
        "bbnorm": 23.19,
        "random_a10": 22.70,
    },
    "cami2_oral": {
        "none": 10.65,
        "mw2norm_a10": 10.57,
        "diginorm": 10.82,
        "bbnorm": 7.72,
        "random_a10": 6.87,
    },
    "cami2_skin": {
        "none": 10.19,
        "mw2norm_a10": 10.07,
        "diginorm": 10.29,
        "bbnorm": 6.66,
        "random_a10": 5.69,
    },
}

#: Baseline for the time-saved column: the wall clock of assembling every read, for all six
#: datasets, each re-assembled at the arms' own settings. The filtered arms assembled four at a
#: time while the filter ran alone, so the two terms of the sum were not measured under one
#: contention regime; the column answers a question an operator asks and is not a controlled timing.
#: Four of the six reproduce their control assembly to within 0.1% of its contigs and 0.02% of its
#: bases, which is what makes subtracting these wall clocks from the filtered arms legitimate: the
#: control assemblies were built this way. `fmt` and `cami2_gi` were checked against a >=1000 bp
#: threshold the controls are not filtered at, so their reproduction check is uncalibrated rather
#: than failing; their wall clocks are unaffected and both agree with the independent whole-pipeline
#: 2.1.8 measurement of the same dataset to 2.0% and 1.3%.
#: Concurrency varied from 2 to 5 against the filtered arms' 4, and it is the one thing here that
#: biases a saving rather than merely widening it. Four rows ran below 4 at a time, which finishes
#: faster, makes the baseline low and so understates their saving: `fmt` and `hadza` at 2,
#: `cami2_oral` at 3. `cami2_gi` and `cami3_toy` ran 4 at a time and are matched. `cami2_skin` ran
#: 5 at a time, slower than comparable, which inflates its baseline, so its saving is a ceiling
#: rather than a measurement. About 15 min of a concurrent unrelated run also overlapped
#: `cami2_gi`, 5% of its wall clock.
SAVED_BASE = {
    "fmt": 2.355,
    "cami2_gi": 4.934,
    "hadza": 6.062,
    "cami3_toy": 4.713,
    "cami2_oral": 4.405,
    "cami2_skin": 3.968,
}

#: Genomes in each simulated dataset's gold standard, the denominator that turns c to f's counts
#: into the recall percentage printed beside them.
GOLD_GENOMES = {"cami3_toy": 2077, "cami2_gi": 259, "cami2_oral": 797, "cami2_skin": 609}

#: Panel order and titles, with each dataset's sample count as figure_2.py and figure_3.py print.
DATASETS = [
    ("hadza", "Hadza gut (1 sample)", "clean"),
    ("fmt", "Faecal transplant (3 samples)", "clean"),
    ("cami3_toy", "CAMI3 toy (20 samples)", "recall"),
    ("cami2_gi", "CAMI2 gastrointestinal (10 samples)", "recall"),
    ("cami2_oral", "CAMI2 oral (10 samples)", "recall"),
    ("cami2_skin", "CAMI2 skin (10 samples)", "recall"),
]
DATASET_KEYS = [k for k, _t, _kind in DATASETS]

#: Four runs of one identical partition gave 127, 128, 129 and 131 clean MAGs, so a difference of
#: four or fewer clean MAGs is a tie. Measured on binning, so it is quoted for a and b only.
FLOOR = 4

#: The all-reads co-assembly wall clock. The six control assemblies of this benchmark were reused
#: from the end-to-end runs and carry no cost record of their own, so the all-reads reads were
#: re-assembled purely to time them, 2.355 to 6.062 h over all six. Two independent cross-checks
#: support the series: `fmt` and `cami2_gi` agree with the whole-pipeline 2.1.8 run of the shipping
#: default (2.31 h and 5.00 h) to 2.0% and 1.3%, and the four later rows reproduce their control
#: assembly to within 0.1% of its contigs and 0.02% of its bases, so the controls were built with
#: these settings. Concurrency varied 2 to 5 against the filtered arms' 4; SAVED_BASE records which
#: rows that biases and how.
ALL_READS_ASSEMBLY_H = (2.355, 6.062)

#: Panel g: wall-clock hours of the MEGAHIT co-assembly of each arm, from each arm's own cost
#: record. MEGAHIT 1.2.9, k=21..141, local assembly on, one thread and memory budget for every arm,
#: four assemblies at a time, so these are elapsed times under contention and a ratio between two
#: is not a speed-up. The all-reads arms were reused rather than re-assembled for binning; they
#: were re-assembled separately only to be timed.
ASSEMBLY_WALL_H = {
    "none": {
        "fmt": 2.355,
        "cami2_gi": 4.934,
        "hadza": 6.062,
        "cami3_toy": 4.713,
        "cami2_oral": 4.405,
        "cami2_skin": 3.968,
    },
    "mw2norm": {
        "hadza": 3.85,
        "fmt": 1.33,
        "cami3_toy": 1.98,
        "cami2_gi": 2.29,
        "cami2_oral": 2.10,
        "cami2_skin": 1.91,
    },
    "mw2norm_a10": {
        "hadza": 4.29,
        "fmt": 1.22,
        "cami3_toy": 2.19,
        "cami2_gi": 2.31,
        "cami2_oral": 2.39,
        "cami2_skin": 2.15,
    },
    "diginorm": {
        "hadza": 4.01,
        "fmt": 1.45,
        "cami3_toy": 2.26,
        "cami2_gi": 3.92,
        "cami2_oral": 3.77,
        "cami2_skin": 3.13,
    },
    "bbnorm": {
        "hadza": 4.22,
        "fmt": 1.24,
        "cami3_toy": 2.79,
        "cami2_gi": 2.61,
        "cami2_oral": 1.79,
        "cami2_skin": 1.28,
    },
    "subsample": {
        "hadza": 2.19,
        "fmt": 0.72,
        "cami3_toy": 1.46,
        "cami2_gi": 1.95,
        "cami2_oral": 1.74,
        "cami2_skin": 1.34,
    },
    "random_a10": {
        "hadza": 2.53,
        "fmt": 0.83,
        "cami3_toy": 1.97,
        "cami2_gi": 2.11,
        "cami2_oral": 1.67,
        "cami2_skin": 1.26,
    },
}

#: Panel h: the filtering step itself, wall-clock hours and CPU-hours of the same runs, from each
#: arm's own cost record.
#: Peak resident memory of each arm's co-assembly, in GB. This is the quantity the method exists
#: for: a co-assembly's memory is set by the k-mers it holds, so dropping redundant reads should let
#: a group fit where it otherwise would not.
#: Several of these values were recovered from the retained MEGAHIT logs, which emit one
#: `Real:/user:/sys:/maxrss:` line per `megahit_core` invocation, by taking the maximum over those
#: lines. The recovery was checked against the 12 arms that carry an independently measured figure,
#: agreeing to 0.2% on CPU for 12 of 12, so these are recovered measurements and not estimates and
#: not wall clock times threads. It is now checked on memory as well: on six datasets a recovered
#: arm was re-assembled under a cost wrapper and the recovery applied to that same execution's own
#: log, and the two readings agree to within 0.027% on 6 of 6. The same re-runs reproduce the older
#: logs these cells were read from to within 0.053%, so MEGAHIT's peak resident memory is
#: reproducible across executions of one input and settings.
#: This column is resident set size throughout. The runs behind it carry no anonymous-memory
#: figure, so none is quoted here, and a cell of it may not be read against the anonymous memory
#: figure_4.py draws.
ASSEMBLY_RSS_GB = {
    "none": {
        "hadza": 61.82,
        "fmt": 47.06,
        "cami3_toy": 78.93,
        "cami2_gi": 41.38,
        "cami2_oral": 39.56,
        "cami2_skin": 39.68,
    },
    "mw2norm_a10": {
        "hadza": 25.30,
        "fmt": 9.02,
        "cami3_toy": 15.51,
        "cami2_gi": 18.73,
        "cami2_oral": 18.01,
        "cami2_skin": 16.44,
    },
    "diginorm": {
        "hadza": 25.63,
        "fmt": 11.31,
        "cami3_toy": 18.40,
        "cami2_gi": 33.07,
        "cami2_oral": 28.18,
        "cami2_skin": 25.49,
    },
    "bbnorm": {
        "hadza": 40.78,
        "fmt": 19.00,
        "cami3_toy": 45.76,
        "cami2_gi": 22.92,
        "cami2_oral": 14.81,
        "cami2_skin": 11.69,
    },
    "random_a10": {
        "hadza": 18.22,
        "fmt": 9.29,
        "cami3_toy": 15.53,
        "cami2_gi": 18.38,
        "cami2_oral": 15.23,
        "cami2_skin": 12.13,
    },
}

FILTER_WALL_H = {
    "mw2norm": {
        "hadza": 6.045,
        "fmt": 3.881,
        "cami3_toy": 5.314,
        "cami2_gi": 2.625,
        "cami2_oral": 2.541,
        "cami2_skin": 2.439,
    },
    "mw2norm_a10": {
        "hadza": 6.230,
        "fmt": 3.358,
        "cami3_toy": 4.443,
        "cami2_gi": 2.217,
        "cami2_oral": 2.809,
        "cami2_skin": 2.157,
    },
    "diginorm": {
        "hadza": 6.543,
        "fmt": 4.094,
        "cami3_toy": 7.658,
        "cami2_gi": 4.867,
        "cami2_oral": 4.902,
        "cami2_skin": 4.834,
    },
    "bbnorm": {
        "hadza": 1.843,
        "fmt": 1.435,
        "cami3_toy": 2.489,
        "cami2_gi": 0.751,
        "cami2_oral": 0.600,
        "cami2_skin": 0.562,
    },
    "subsample": {
        "hadza": 0.733,
        "fmt": 0.323,
        "cami3_toy": 0.608,
        "cami2_gi": 0.478,
        "cami2_oral": 0.453,
        "cami2_skin": 0.432,
    },
    "random_a10": {
        "hadza": 0.477,
        "fmt": 0.325,
        "cami3_toy": 0.627,
        "cami2_gi": 0.419,
        "cami2_oral": 0.398,
        "cami2_skin": 0.371,
    },
}
FILTER_CPU_H = {
    "mw2norm": {
        "hadza": 5.943,
        "fmt": 5.447,
        "cami3_toy": 9.242,
        "cami2_gi": 4.725,
        "cami2_oral": 4.527,
        "cami2_skin": 4.506,
    },
    "mw2norm_a10": {
        "hadza": 6.230,
        "fmt": 4.810,
        "cami3_toy": 8.800,
        "cami2_gi": 4.264,
        "cami2_oral": 5.127,
        "cami2_skin": 4.015,
    },
    "diginorm": {
        "hadza": 7.079,
        "fmt": 4.691,
        "cami3_toy": 8.047,
        "cami2_gi": 5.284,
        "cami2_oral": 5.268,
        "cami2_skin": 5.254,
    },
    "bbnorm": {
        "hadza": 42.386,
        "fmt": 32.323,
        "cami3_toy": 58.576,
        "cami2_gi": 15.879,
        "cami2_oral": 12.554,
        "cami2_skin": 11.942,
    },
    "subsample": {
        "hadza": 0.495,
        "fmt": 0.323,
        "cami3_toy": 0.592,
        "cami2_gi": 0.439,
        "cami2_oral": 0.413,
        "cami2_skin": 0.392,
    },
    "random_a10": {
        "hadza": 0.476,
        "fmt": 0.324,
        "cami3_toy": 0.618,
        "cami2_gi": 0.414,
        "cami2_oral": 0.393,
        "cami2_skin": 0.367,
    },
}

# ---------------------------------------------------------------------------------------------
# Style and geometry, shared with figure_3.py so that the three figures read at one
# scale: MetaWrap2 blue, other software brown, the controls grey, one row pitch, one panel height.
# ---------------------------------------------------------------------------------------------
BLUE, BLUE_LIGHT = "#2b6cb0", "#90cdf4"
OTHER, OTHER_LIGHT = "#8a7a66", "#e4ddd3"
GREY, GREY_LIGHT = "#4a5568", "#cbd5e0"
INK, NOTE, GRID = "#1a202c", "#4a5568", "#e2e8f0"
NAC = "#a0aec0"  # a measurement that does not exist
#: Colour convention, as in figure_3.py: MetaWrap2 blue, every other arm brown, the controls
#: included. A control is set apart by its italic label rather than by a third colour.
COLOUR = {
    "none": (OTHER, OTHER_LIGHT),
    "mw2norm": (BLUE, BLUE_LIGHT),
    "mw2norm_a10": (BLUE, BLUE_LIGHT),
    "diginorm": (OTHER, OTHER_LIGHT),
    "bbnorm": (OTHER, OTHER_LIGHT),
    "subsample": (OTHER, OTHER_LIGHT),
    "random_a10": (OTHER, OTHER_LIGHT),
}

FIG_W = 7.09  # 180 mm, two-column width
ROW_H = 0.190  # the row pitch of the pipeline and consolidator figures
ROWS_PER_PANEL, GROUP_GAP = len(ROW_KEYS), 0.0
PANEL_SPAN = (ROWS_PER_PANEL - 1) + GROUP_GAP
ROW_PAD_TOP, ROW_PAD_BOTTOM = 0.62, 0.55
PANEL_H = (PANEL_SPAN + ROW_PAD_TOP + ROW_PAD_BOTTOM) * ROW_H
TOP_H, TITLE_H, XLABEL_H = 0.20, 0.27, 0.34
ROW_GAP_H, BOTTOM_H = 0.10, 0.03
BAR_H = 0.74  # the bar height of Figures 2 and 3
#: Width kept for a panel's own row labels, set by the longest, and for the removed column on the
#: right of a count panel.
#: The row labels are drawn once per row of panels, on the left column, and the gutter therefore
#: holds only the left panel's removed column and a small gap rather than a second set of labels.
#: Every panel carries the same five rows in the same order, which the caption states, so a reader
#: of a right-hand panel reads the names off the panel beside it instead of a repeated column.
LABEL_W, GUTTER_PAD, REMOVED_W = 1.00, 0.26, 1.50
#: The right edge leaves the last panel's removed column the same room the gutter gives the first.
LEFT, RIGHT = LABEL_W / FIG_W, 0.996 - REMOVED_W / FIG_W

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 7,
        "axes.titlesize": 7,
        "axes.labelsize": 6.5,
        "xtick.labelsize": 6.0,
        "ytick.labelsize": 6.0,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.0,
        "ytick.major.size": 0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)


def row_positions():
    """Row centres, one per treatment, on the shared pitch."""
    return list(range(len(ROW_KEYS)))


def row_axis(ax, ylabels, size=6.2):
    """Shared row geometry, so every panel is the same height and a bar the same thickness."""
    ypos = row_positions()
    ax.set_yticks(ypos)
    ax.set_yticklabels([ROW_LABELS[k] for k in ROW_KEYS] if ylabels else [], fontsize=size)
    if ylabels:
        for lab, key in zip(ax.get_yticklabels(), ROW_KEYS):
            # No row label is bold: bold marks the winning value of each metric, not a tool.
            if key in CONTROL_ROWS:
                lab.set_style("italic")
                lab.set_color(NOTE)
    ax.set_ylim(PANEL_SPAN + ROW_PAD_BOTTOM, -ROW_PAD_TOP)
    ax.xaxis.grid(True, color=GRID, lw=0.4)
    ax.set_axisbelow(True)
    return ypos


def band(fig_h, y_top, h):
    """Top and bottom of an axes band in figure fractions, given inches from the page top."""
    return 1.0 - y_top / fig_h, 1.0 - (y_top + h) / fig_h


def panel_letter(fig, ax, letter, dx=-0.038, dy=0.010):
    fig.text(
        ax.get_position().x0 + dx,
        ax.get_position().y1 + dy,
        letter,
        fontsize=9,
        fontweight="bold",
        ha="left",
        va="bottom",
    )


def fits(ax, renderer, x0, x1, y, text, size, margin=5):
    """Whether text of this size fits inside the segment [x0, x1]. As figures 2 and 3 measure it."""
    t = ax.text((x0 + x1) / 2, y, text, ha="center", va="center", fontsize=size)
    width_px = t.get_window_extent(renderer).width
    seg_px = ax.transData.transform((x1, y))[0] - ax.transData.transform((x0, y))[0]
    t.remove()
    return width_px + margin <= seg_px


def inside_right(ax, renderer, x0, x1, y, text, size, pad, colour, after=None):
    """House convention: a number sits inside its own segment, right-aligned against its end.

    Only a segment measured too short to hold the text puts the number immediately outside that
    end instead. `after` is the right edge of the number already placed in this row, so a number
    that has spilled out of its own segment shortens the next one's room.
    """
    start = x0 if after is None else max(x0, after)
    if fits(ax, renderer, start, x1, y, text, size):
        return ax.text(
            x1 - pad, y, text, ha="right", va="center", fontsize=size, color=colour, zorder=5
        )
    return ax.text(
        max(x1, start) + pad, y, text, ha="left", va="center", fontsize=size, color=INK, zorder=5
    )


def right_edge(ax, renderer, t):
    """Right edge of a drawn text, in data coordinates."""
    bb = t.get_window_extent(renderer)
    return ax.transData.inverted().transform((bb.x1, bb.y0))[0]


def blank_row(ax, y, note, frac=0.17, log=False):
    """A measurement that does not exist, drawn as an open stub with its reason."""
    lo, hi = ax.get_xlim()
    x1 = lo * (hi / lo) ** frac if log else lo + frac * (hi - lo)
    ax.plot([lo, x1], [y, y], color=NAC, lw=0.7, ls=(0, (1.6, 1.4)), zorder=3)
    ax.plot([x1], [y], "|", color=NAC, ms=4.0, mew=0.7, zorder=3)
    ax.annotate(
        note,
        xy=(x1, y),
        xytext=(4, 0),
        textcoords="offset points",
        fontsize=5.4,
        color=NAC,
        ha="left",
        va="center",
        style="italic",
    )


def axis_break(ax):
    """Two slashes through the left end of a value axis that does not start at zero."""
    ax.plot(
        [0.012, 0.046],
        [0, 0],
        transform=ax.transAxes,
        color="white",
        lw=1.8,
        clip_on=False,
        zorder=11,
        solid_capstyle="butt",
    )
    for x in (0.016, 0.040):
        ax.plot(
            [x - 0.009, x + 0.009],
            [-0.065, 0.018],
            transform=ax.transAxes,
            color=INK,
            lw=0.8,
            clip_on=False,
            zorder=12,
            solid_capstyle="butt",
        )


def truncated_axis(ax, lowest, highest):
    """Scale a count axis to its own panel and mark that it does not start at zero."""
    rng = highest - lowest
    step = 10.0 if rng >= 60 else 5.0
    lo = max(0.0, math.floor((lowest - 0.10 * rng) / step) * step)
    hi = highest + 0.16 * (highest - lo)
    ax.set_xlim(lo, hi)
    ticks = [t for t in ax.get_xticks() if lo + 0.07 * (hi - lo) < t <= highest]
    ax.set_xticks(ticks)
    ax.set_xticklabels(["%d" % t for t in ticks])
    if lo > 0:
        axis_break(ax)
    return lo


def count_panel(ax, renderer, cells, key, *, title, xlabel, ylabels):
    """One dataset: the outer count with its subset dark inside, and reads removed on the right.

    Bars and labels follow figures 2 and 3: one bar height, both segments starting at the
    panel's left edge, which the axis break says is not zero, and each number right-aligned inside
    its own segment, falling outside only where the segment is measured too short to hold it. As in
    those figures the best value of each tier is bold and no margin against another row is printed:
    the rows are one comparison and the reader takes the difference.

    """
    drawn = {k: v for k, v in cells.items() if v}
    best_outer = max(v[0] for v in drawn.values())
    best_inner = max(v[1] for v in drawn.values())
    lo = truncated_axis(ax, min(v[1] for v in drawn.values()), max(v[0] for v in drawn.values()))
    ypos = row_axis(ax, ylabels)
    pad = (ax.get_xlim()[1] - lo) * 0.012
    trans = ax.get_yaxis_transform()
    for y, row in zip(ypos, ROW_KEYS):
        cell = cells.get(row)
        if not cell:
            blank_row(ax, y, "not binned")
        else:
            outer, inner = cell
            dark, light = COLOUR[row]
            ax.barh(y, inner - lo, left=lo, color=dark, height=BAR_H, zorder=3)
            if outer > inner:
                ax.barh(y, outer - inner, left=inner, color=light, height=BAR_H, zorder=3)
            t = inside_right(ax, renderer, lo, inner, y, "%d" % inner, 5.8, pad, "white")
            if inner == best_inner:
                t.set_fontweight("bold")
            if outer > inner:
                label = "%d" % outer
                t = inside_right(
                    ax,
                    renderer,
                    inner,
                    outer,
                    y,
                    label,
                    6.0,
                    pad,
                    INK,
                    after=right_edge(ax, renderer, t),
                )
                if outer == best_outer:
                    t.set_fontweight("bold")
        # the column that carries the figure's claim, and precision beside it where it exists
        # Each column bolds its own winner, as the bars do: most reads removed, most gold bases
        # recovered. The all-reads arm removes nothing and is not a candidate for that column.
        best_out = max(
            v for k, v in REMOVED.items() if k in ROW_KEYS for v in [v[key]] if k != "none"
        )
        asm_h = _asm_hours(row, key)
        live_asm = [v for r in ROW_KEYS for v in [_asm_hours(r, key)] if v is not None]
        best_asm = min(live_asm) if live_asm else None
        rss = _asm_rss(row, key)
        live_rss = [v for r in ROW_KEYS for v in [_asm_rss(r, key)] if v is not None]
        best_rss = min(live_rss) if live_rss else None
        if key in POOLED:
            best_gold = max(POOLED[key].values())
            cols = [
                (
                    "%.0f%%" % REMOVED[row][key],
                    0.12,
                    row != "none" and REMOVED[row][key] >= best_out - 0.005,
                ),
                ("%.2f%%" % POOLED[key][row], 0.36, POOLED[key][row] >= best_gold - 0.005),
                (
                    "-" if asm_h is None else "%.2f h" % asm_h,
                    0.61,
                    asm_h is not None and asm_h <= best_asm + 0.005,
                ),
                (
                    "-" if rss is None else "%.1f" % rss,
                    0.87,
                    rss is not None and best_rss is not None and rss <= best_rss + 0.005,
                ),
            ]
        else:
            cols = [
                (
                    "%.0f%%" % REMOVED[row][key],
                    0.18,
                    row != "none" and REMOVED[row][key] >= best_out - 0.005,
                ),
                (
                    "-" if asm_h is None else "%.2f h" % asm_h,
                    0.52,
                    asm_h is not None and asm_h <= best_asm + 0.005,
                ),
                (
                    "-" if rss is None else "%.1f" % rss,
                    0.84,
                    rss is not None and best_rss is not None and rss <= best_rss + 0.005,
                ),
            ]
        for text, frac, best in cols:
            ax.text(
                1.0 + REMOVED_W * frac / _panel_w(),
                y,
                text,
                ha="center",
                va="center",
                fontsize=5.8,
                color=BLUE if row in BOLD_ROWS else NOTE,
                clip_on=False,
                transform=trans,
                fontweight="bold" if best else "normal",
            )
    # Two lines per header, so each column names its quantity and its unit inside the width the
    # column has. "peak GB" gave the unit without saying what was measured, and the removal column
    # was headed "reads out" in a and b against "reads" in c to f for the same quantity.
    heads = (
        [("reads\nremoved", 0.18), ("assembly\nhours", 0.52), ("peak\nRAM (GB)", 0.84)]
        if key not in POOLED
        else [
            ("reads\nremoved", 0.12),
            ("gold\nbases", 0.36),
            ("assembly\nhours", 0.61),
            ("peak\nRAM (GB)", 0.87),
        ]
    )
    for text, frac in heads:
        ax.text(
            1.0 + REMOVED_W * frac / _panel_w(),
            -0.42,
            text,
            ha="center",
            va="bottom",
            fontsize=5.4,
            color=NOTE,
            clip_on=False,
            transform=trans,
            linespacing=1.15,
        )
    ax.set_xlabel(xlabel, labelpad=1)
    # The title clears the two-line column headers to its right, which rise above the axes.
    ax.set_title(title, loc="left", pad=11)


def _asm_rss(row, key):
    """Peak resident memory of this arm's co-assembly, in GB.

    Lower is better here, so unlike every other column in this figure the winner is the smallest
    value, and the `all reads` row is what the others are read against. Against all reads the
    filter holds 54% to 81% less on all six datasets; the genome counts beside it say what that
    saving cost in genomes.
    """
    return ASSEMBLY_RSS_GB.get(row, {}).get(key)


def _asm_hours(row, key):
    """Wall-clock hours of this arm's co-assembly, the same quantity panel g plots.

    Printed as hours rather than as a share saved: a percentage of a baseline that differs per
    dataset hides whether the filtered assemblies are the shorter ones. The `all reads` row prints
    its own figure, so every other row in the column is read directly against it.
    """
    if row == "none":
        return SAVED_BASE.get(key)
    return ASSEMBLY_WALL_H.get(row, {}).get(key)


def _panel_w():
    """Width of one count panel in inches, for placing the removed column in axes fractions.

    One width for every panel of the figure, cost panels included, so a column is at one width
    throughout and the removed column sits at the same offset in both columns of panels.
    """
    return ((RIGHT - LEFT) * FIG_W - (REMOVED_W + GUTTER_PAD)) / 2.0


def cost_panel(ax, tables, *, title, xlabel, xlim, ticks, ylabels, stub, legend=None):
    """One cost quantity, one point per dataset and row; two series where two are given."""
    ax.set_xscale("log")
    ax.set_xlim(*xlim)
    ypos = row_axis(ax, ylabels)
    markers = ["o", "s"]
    for y, row in zip(ypos, ROW_KEYS):
        if row not in tables[0]:
            blank_row(ax, y, stub, log=True)
            continue
        dark, light = COLOUR[row]
        allv = [t[row][k] for t in tables for k in DATASET_KEYS if row in t and k in t[row]]
        ax.plot(
            [min(allv), max(allv)], [y, y], color=light, lw=3.0, solid_capstyle="round", zorder=1
        )
        offsets = [0.0] if len(tables) == 1 else [-0.17, 0.17]
        for table, marker, dy in zip(tables, markers, offsets):
            vals = [table[row][k] for k in DATASET_KEYS if k in table[row]]
            filled = marker == "o"
            ax.scatter(
                vals,
                [y + dy] * len(vals),
                s=14 if filled else 12,
                marker=marker,
                zorder=3,
                color=dark if filled else "white",
                edgecolors=dark,
                linewidths=0 if filled else 0.7,
            )
        parts = []
        for table in tables:
            vals = [table[row][k] for k in DATASET_KEYS if k in table[row]]
            fmt = "%.1f-%.1f" if max(vals) < 100 else "%.0f-%.0f"
            tag = "" if len(tables) == 1 else ("wall " if table is tables[0] else "CPU ")
            parts.append(
                tag
                + fmt % (min(vals), max(vals))
                + (
                    ""
                    if len(vals) == len(DATASET_KEYS)
                    else " (%d of %d)" % (len(vals), len(DATASET_KEYS))
                )
            )
        ax.text(
            max(allv) * 1.30,
            y,
            " / ".join(parts),
            ha="left",
            va="center",
            fontsize=6.0,
            color=INK if row in BOLD_ROWS else NOTE,
        )
    ax.set_xticks(ticks)
    ax.set_xticklabels([("%g" % t) for t in ticks])
    ax.set_xlabel(xlabel, labelpad=1)
    ax.set_title(title, loc="left", pad=3)
    if legend:
        # Top right, where the all-reads stub leaves the panel empty; the bottom row's range
        # label already occupies the other corner.
        ax.text(
            0.985,
            0.985,
            legend,
            transform=ax.transAxes,
            fontsize=5.4,
            color=NOTE,
            ha="right",
            va="top",
        )


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    y_ab = TOP_H + TITLE_H
    y_cd = y_ab + PANEL_H + XLABEL_H + ROW_GAP_H + TITLE_H
    y_ef = y_cd + PANEL_H + XLABEL_H + ROW_GAP_H + TITLE_H
    y_gh = y_ef + PANEL_H + XLABEL_H + ROW_GAP_H + TITLE_H
    fig_h = y_gh + PANEL_H + XLABEL_H + BOTTOM_H
    fig = plt.figure(figsize=(FIG_W, fig_h))
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()

    gutter = REMOVED_W + GUTTER_PAD
    count_w = _panel_w()

    def pair(y_top):
        """One row of two panels, on the one geometry every row of the figure uses."""
        top, bottom = band(fig_h, y_top, PANEL_H)
        return fig.add_gridspec(
            1, 2, left=LEFT, right=RIGHT, top=top, bottom=bottom, wspace=gutter / count_w
        )

    axes = []
    for i, y_top in enumerate((y_ab, y_cd, y_ef)):
        gs = pair(y_top)
        for col in (0, 1):
            key, title, kind = DATASETS[i * 2 + col]
            ax = fig.add_subplot(gs[0, col])
            cells = CLEAN[key] if kind == "clean" else RECALL[key]
            count_panel(
                ax,
                renderer,
                cells,
                key,
                title=title,
                ylabels=(col == 0),
                xlabel=(
                    "clean MAGs (CheckM2 with GUNC)"
                    if kind == "clean"
                    else "gold-standard genomes at >=50%, >=90% dark"
                ),
            )
            axes.append(ax)

    gs = pair(y_gh)
    ax_g = fig.add_subplot(gs[0, 0])
    cost_panel(
        ax_g,
        [ASSEMBLY_WALL_H],
        title="What the assembly cost",
        xlabel="wall-clock hours of MEGAHIT",
        xlim=(0.4, 20),
        ticks=[1, 10],
        ylabels=True,
        stub="not recorded",
        legend="one point per dataset",
    )
    ax_h = fig.add_subplot(gs[0, 1])
    cost_panel(
        ax_h,
        [FILTER_WALL_H, FILTER_CPU_H],
        title="What the filtering step cost",
        xlabel="hours",
        xlim=(0.2, 400),
        ticks=[1, 10, 100],
        ylabels=False,
        stub="no filtering step",
        legend="circle, wall clock   square, CPU time",
    )
    axes += [ax_g, ax_h]

    for ax, letter in zip(axes, "abcdefgh"):
        panel_letter(fig, ax, letter)

    out = os.path.join(here, "..", "..", "docs", "figures", "figure_5.png")
    save_png(fig, out)
    plt.close(fig)
    print("wrote", os.path.normpath(out))


def save_png(fig, path):
    """300 dpi PNG, reduced to a 256-colour palette so the file stays under the repository's
    512 KB per-file limit. Without Pillow the figure is written straight out, at the same
    resolution. Fixed metadata so repeated runs give identical files."""
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=300, metadata={"Software": None})
    try:
        from PIL import Image
    except ImportError:
        with open(path, "wb") as fh:
            fh.write(buf.getvalue())
        return
    buf.seek(0)
    im = Image.open(buf).convert("RGB").convert("P", palette=Image.ADAPTIVE, colors=256)
    im.save(path, format="PNG", optimize=True, dpi=(300, 300))


if __name__ == "__main__":
    main()
