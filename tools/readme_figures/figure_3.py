"""Figure 3: one run per consolidator given identical bin sets, on six datasets.

One row is one tool. A consolidator selects against the target it is given, and every tool that
takes a target is drawn at its >=70% / <=10% run, the run a user reads; each bar carries both
quality totals of that run, the high-quality total with its near-complete subset dark inside it.
The >=90% / <=5% runs of the same tools were measured and are left out rather than missing. DAS
Tool takes no quality target and has one run anyway.

a, what the method does, in four stages, drawn rather than described: the overlap graph, the
candidates cut from every clique, the score they are ranked by and the rule that admits a candidate
only while at most a fifth of its bases are already held by a bin kept before it. Nothing in it is
measured; the numbers in it are the method's own constants.
b, c, clean MAGs on the two real datasets, CheckM2 and GUNC joined per bin, best first.
The four CAMI cohorts have a gold standard, so they are counted against it alone and carry no
estimator panel: d-g, distinct genomes recovered on those four cohorts, one AMBER run per cohort
against one gold standard, rows best first by near-complete genomes. h, i, what the consolidation
step costs, in wall-clock hours and in CPU-hours. Every count panel sits on one pair of columns, so
a row is at one height and a column at one width throughout.

One MetaWrap2 row, the consolidator 2.1.8 ships, measured against the gold standard of all four
cohorts in d to g. On the two real datasets of b and c and in both cost panels it has no run over
these bin sets, so it keeps its row as a labelled blank: the runs that exist for it read a
different substrate, and a count or a cost from another substrate may not stand in for one of
these. The stricter gated method it replaces is not drawn, since it is not what a reader of this
release runs. Every arm a panel cannot measure keeps a row of its own, drawn as an open stub
carrying its label, so nothing missing is ever drawn as a zero.

Every arm consolidated the same filtered metaBAT2, SemiBin2 and COMEBin bin sets of one `deep`
run and the assembly they came from, so the consolidator is the only thing that differs.

Counts and costs are the measurements the tables in docs/benchmarks.md carry. Run this file to
regenerate docs/figures/figure_3.png.
"""

import io
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------------------------
# Arms and runs. Row keys are "arm|target"; no key and no command-line flag appears in the figure.
#   mw2      = the gated MetaWrap2 consolidator, the bin_refinement default of 2.1.6
#              (intersections, unions and differences over cliques, contamination weight 5,
#              lookahead selection), the strict method the current default replaces
#   cov      = the consolidator that ships as the default, labelled "MetaWrap2 refiner". Its
#              opt-in recall setting is not drawn here
#   mw1      = the MetaWrap1 consolidation method that MetaWrap2 replaces
#   binette, magscot, unitem, dastool = the standalone tools, each with a near-complete-target run
#              as well; MAGScoT at its defaults. DAS Tool has no completeness or contamination
#              target and so has one run. Ablations and threshold variants of the same comparison
#              (intersections only, contamination weight 2, no lookahead, three rounds of
#              candidate generation, the CheckM1 arm, the MetaWrap2 DAS Tool wrapper and the
#              Binette-pool selection arms) are not drawn: this figure holds the consolidator
#              identity and its target as its only variables.
# "70/10" is the >=70% completeness and <=10% contamination target, "90/5" the >=90% and <=5%
# target, each asked for in the tool's own units.
# ---------------------------------------------------------------------------------------------
ARMS = ["mw2", "mw1", "binette", "magscot", "unitem", "dastool"]
# The MetaWrap2 row is named by its consolidator rather than by a release, because three
# consolidators have been the `bin_refinement` default: the strict refiner up to 2.1.6 and the
# refiner since 2.1.8, which is the row drawn here. The release is in the README caption.
ARM_LABELS = {
    # "method", because this row is MetaWrap1's consolidation method run over the same bin sets as
    # every other row and not the MetaWrap1 pipeline, which is a row of figure_2.py. Its release is
    # in the README caption, where the column is wide enough to hold it.
    "mw1": "MetaWrap1 method",
    "binette": "Binette",
    "magscot": "MAGScoT",
    "unitem": "UniteM",
    "dastool": "DAS Tool",
    "cov": "MetaWrap2 refiner",
}
RUNS = [
    "mw2|70/10",
    "mw2|90/5",
    "mw1|70/10",
    "mw1|90/5",
    "binette|70/10",
    "binette|90/5",
    "magscot|70/10",
    "magscot|90/5",
    "unitem|70/10",
    "unitem|90/5",
    "dastool|no target",
]
#: The run of each tool that every panel draws: its >=70% / <=10% run, the one a user reads, and
#: DAS Tool's single run, which asks for no target. The >=90% / <=5% runs of the same tools are
#: measured; leaving them out is a choice, not a missing cell, so they get no row and no stub.
HQ_RUN = {
    "mw1": "mw1|70/10",
    "binette": "binette|70/10",
    "magscot": "magscot|70/10",
    "unitem": "unitem|70/10",
    "dastool": "dastool|no target",
    "cov": "cov|70/10",
}
REAL_RUN = HQ_RUN

# "cov" is the MetaWrap2 consolidation method that now ships as the default. It fills d to g, and
# it keeps a labelled blank in b, c, h and i, because the measurement those panels draw does not
# exist for it over these bin sets:
#   - on the two real datasets of b and c, the runs that exist for it read a different substrate.
#     Their recorded input bin counts and candidate pool match the `deep` binning pass of an
#     end-to-end project, where each dataset is binned from its own assembly, and not the three
#     bin sets this figure holds constant. One consolidator over one pair of bin sets cannot give
#     two pool sizes. Those runs also report a high-quality count and no near-complete count, and
#     these panels draw a high-quality total with its near-complete subset inside it; a
#     near-complete count may not be inferred from a high-quality one;
#   - its cost over these bin sets was never recorded. The runs that do carry a per-dataset cost
#     worked a candidate pool half the size of the pool the five drawn rows worked, so their cells
#     would read as the method costing half as much as its rivals when half of the difference is
#     the smaller substrate.
# Filling those rows needs the method measured the way each panel measures, not a value copied from
# a different comparison.


def arm_of(run):
    return run.split("|")[0]


def run_label(run):
    if "|" not in run:
        return ARM_LABELS[run]
    arm, target = run.split("|")
    return "%s, %s" % (ARM_LABELS[arm], target)


DATASETS = ["hadza", "fmt", "cami3_toy", "cami2_gi", "cami2_oral", "cami2_skin"]
#: The datasets with no gold standard. Only these carry an estimator-based quality panel: where a
#: truth exists, the count against it (c-f) is the only quality count drawn.
REAL = ["hadza", "fmt"]
DATASET_LABELS = {
    "hadza": "Hadza gut (1 sample)",
    "fmt": "Faecal transplant series (3 samples)",
    "cami3_toy": "CAMI3 toy gut (20 samples)",
    "cami2_gi": "CAMI2 gastrointestinal (10 samples)",
    "cami2_oral": "CAMI2 oral (10 samples)",
    "cami2_skin": "CAMI2 skin (10 samples)",
}

# ---------------------------------------------------------------------------------------------
# a, b: how a user reads a bin set, CheckM2 and GUNC joined per bin
# ---------------------------------------------------------------------------------------------
# Only the two datasets with no gold standard are drawn this way. The four CAMI blocks below are
# kept because panel g is computed from their GUNC columns over all six datasets; they are no
# longer drawn as quality panels, the quality count where a gold standard exists being the
# truth-based one of c-f.
# The high-quality count is a bin on its own joined row at >=70% completeness, <=10% contamination
# and a GUNC pass; the near-complete count is the >=90% / <=5% count of the same join, never a
# high-quality count scaled by a pass rate. Every output bin set, including the MetaWrap1 method's,
# was rescored centrally with CheckM2 and GUNC.
# (clean high-quality MAGs, clean near-complete MAGs, final bins, final bins failing GUNC)
COUNTS = {
    "hadza": {
        "mw1|70/10": (230, 132, 251, 10),
        "mw1|90/5": (150, 114, 155, 5),
        "binette|70/10": (260, 155, 281, 19),
        "binette|90/5": (152, 151, 159, 7),
        "magscot|70/10": (240, 140, 332, 32),
        "magscot|90/5": (91, 84, 93, 2),
        "unitem|70/10": (243, 133, 550, 76),
        "unitem|90/5": (243, 133, 550, 76),
        "dastool|no target": (180, 118, 241, 16),
    },
    "fmt": {
        "mw1|70/10": (99, 51, 114, 8),
        "mw1|90/5": (58, 45, 63, 5),
        "binette|70/10": (104, 62, 120, 16),
        "binette|90/5": (62, 61, 69, 7),
        "magscot|70/10": (101, 56, 138, 23),
        "magscot|90/5": (34, 30, 40, 6),
        "unitem|70/10": (106, 55, 200, 45),
        "unitem|90/5": (105, 54, 200, 46),
        "dastool|no target": (73, 48, 102, 17),
    },
    "cami3_toy": {
        "cov|70/10": (256, 225, 796, 105),
        "mw1|70/10": (260, 222, 277, 14),
        "mw1|90/5": (239, 221, 251, 12),
        "binette|70/10": (255, 225, 279, 24),
        "binette|90/5": (227, 226, 247, 20),
        "magscot|70/10": (249, 219, 319, 29),
        "magscot|90/5": (192, 182, 203, 11),
        "unitem|70/10": (237, 201, 451, 82),
        "unitem|90/5": (237, 201, 451, 82),
        "dastool|no target": (226, 191, 336, 47),
    },
    "cami2_gi": {
        "cov|70/10": (192, 174, 249, 14),
        "mw1|70/10": (191, 172, 197, 4),
        "mw1|90/5": (177, 170, 180, 3),
        "binette|70/10": (187, 172, 193, 6),
        "binette|90/5": (173, 173, 178, 5),
        "magscot|70/10": (191, 172, 206, 5),
        "magscot|90/5": (167, 162, 168, 1),
        "unitem|70/10": (189, 170, 235, 10),
        "unitem|90/5": (189, 170, 235, 10),
        "dastool|no target": (185, 165, 208, 7),
    },
    "cami2_oral": {
        "cov|70/10": (294, 244, 564, 64),
        "mw1|70/10": (286, 239, 299, 6),
        "mw1|90/5": (248, 238, 254, 6),
        "binette|70/10": (291, 242, 301, 10),
        "binette|90/5": (243, 242, 251, 8),
        "magscot|70/10": (279, 241, 368, 24),
        "magscot|90/5": (234, 225, 240, 6),
        "unitem|70/10": (280, 237, 568, 66),
        "unitem|90/5": (280, 237, 568, 66),
        "dastool|no target": (269, 230, 336, 14),
    },
    "cami2_skin": {
        "cov|70/10": (252, 196, 502, 83),
        "mw1|70/10": (255, 189, 272, 10),
        "mw1|90/5": (204, 188, 212, 8),
        "binette|70/10": (257, 196, 277, 19),
        "binette|90/5": (194, 194, 204, 10),
        "magscot|70/10": (244, 187, 319, 29),
        "magscot|90/5": (186, 178, 192, 5),
        "unitem|70/10": (247, 185, 389, 39),
        "unitem|90/5": (247, 185, 389, 39),
        "dastool|no target": (231, 178, 288, 20),
    },
}

# The shipped refiner has no cell in b or c and keeps a labelled blank in both. The two cells this
# figure carried until now, 604 bins with 263 clean high-quality MAGs on the Hadza sample and 225
# with 109 on the faecal-transplant series, are withdrawn. A later campaign of the same method
# records its substrate, which the table behind those two cells did not, and it reads neither this
# figure's bin sets nor the same runs: 628 bins and 235 clean high-quality MAGs on the Hadza sample
# and 226 and 106 on the faecal-transplant series, over a candidate pool that matches an end-to-end
# project's `deep` binning pass. That campaign reports no near-complete count either, and these
# panels draw a high-quality total with its near-complete subset inside it. What fills b and c is
# the refiner run over the same three bin sets per dataset the other five rows consolidated,
# reporting both tiers.

# ---------------------------------------------------------------------------------------------
# d to g: distinct genomes recovered, every arm through one gold standard
# ---------------------------------------------------------------------------------------------
# One AMBER 2.0.7 run per cohort, with every arm inside that one run. The count is distinct genomes
# recovered, so a genome recovered twice counts once.
# That gold standard is built from the substrate's own contig-to-genome truth, so completeness is
# assembly-relative. No cell here may be read against a count that pads each genome to its CAMI
# reference size, against the per-arm cells of figure_2.py, or against the CheckM2 counts of a
# and b. Those are four denominators and no two of them share an axis in this figure.
# The refiner's opt-in recall setting is not drawn here, and neither are the three input bin sets,
# which are not consolidators.
# MetaWrap1 is measured on all four cohorts through this gold standard. Its three CAMI2 cells came
# from bin sets staged for the purpose and scored against the same gold standard the CAMI3 toy
# cells used, checked first on CAMI3 toy, where MetaWrap1 returned 277 bins with 235 near-complete
# and 277 high-quality, matching that cohort's published row cell for cell.
# Rows of the competing tools are best first by near-complete genomes; the MetaWrap2 rows sit above
# them as their own block. On CAMI2 skin Binette's 228 near-complete genomes are above the
# refiner's 227, which the row order does not show and the printed numbers carry instead; the same
# cohort's high-quality tier goes the other way, 274 against 267.
# (high-quality genomes >=70% / <=10%, near-complete genomes >=90% / <=5%)
CAMI = ["cami3_toy", "cami2_gi", "cami2_oral", "cami2_skin"]
CAMI_LABELS = {
    "cami3_toy": "CAMI3 toy",
    "cami2_gi": "CAMI2 gastrointestinal",
    "cami2_oral": "CAMI2 oral",
    "cami2_skin": "CAMI2 skin",
}
GOLD_ROWS = {
    "cami3_toy": [
        ("cov", 317, 254),
        ("binette", 282, 240),
        ("unitem", 311, 238),
        ("magscot", 273, 235),
        ("dastool", 266, 211),
        # MetaWrap1 is kept at the end of this list, which is not the drawing order: every panel
        # draws ROW_GROUPS below, so it sits in its own fixed row, in the row where the other
        # three cohorts draw their stubs.
        ("mw1", 277, 235),
    ],
    "cami2_gi": [
        ("cov", 204, 183),
        ("magscot", 193, 181),
        ("binette", 193, 180),
        ("unitem", 196, 178),
        ("mw1", 189, 178),
        ("dastool", 186, 172),
    ],
    "cami2_oral": [
        ("cov", 322, 284),
        ("unitem", 314, 277),
        ("binette", 310, 275),
        ("magscot", 286, 265),
        ("dastool", 279, 262),
        ("mw1", 282, 255),
    ],
    "cami2_skin": [
        ("binette", 267, 228),
        ("magscot", 256, 227),
        ("cov", 274, 227),
        ("unitem", 264, 225),
        ("dastool", 240, 221),
        ("mw1", 251, 215),
    ],
}
#: Which rows a panel draws as open stubs is a property of the cohort, not of the figure.
#: gold_stubs below reads each cohort's own block, so an arm with a cell on one cohort and none on
#: another draws a bar where it has one and a labelled stub where it does not, in the same row of
#: the same fixed order in every panel. With MetaWrap1's three CAMI2 cells measured, no cohort has
#: a stub and d to g each draw six bars. The mechanism stays, because it is the cohort's own block
#: that decides and not this figure. The >=90% / <=5% run of each tool is measured and is not
#: drawn: this figure draws one run per tool, the >=70% / <=10% run, and a second target of the
#: same tool gets no row and no stub anywhere in it.


def gold_stubs(ds):
    """Rows of the fixed order with no cell in this cohort's block of that gold-standard table."""
    have = {key for key, _hq, _nc in GOLD_ROWS[ds]}
    return [key for key in ROW_KEYS if key not in have]


# ---------------------------------------------------------------------------------------------
# h, i: what the consolidation step costs
# ---------------------------------------------------------------------------------------------
# The refiner has no cost of the consolidation step over these bin sets, so both panels keep its
# row as a labelled blank. The row drawn here until now came from three sources in one line and is
# withdrawn: two of its cells have no provenance, two belong to a different arm, and two match no
# table. A later campaign does carry a per-dataset cost for the method on all six datasets, 0.69 to
# 2.44 wall hours and 12.50 to 40.28 CPU-hours, and those are measurements rather than estimates.
# They are left out because consolidation cost is set by the size of the candidate pool, and that
# campaign worked a pool of 4,261 on CAMI3 toy where the five rows these panels draw worked 8,348.
# A cost cell belongs here only from a run over this figure's own bin sets.
# These are the >=70% / <=10% runs, from each run's own wall-clock and CPU-time records.
# This is the cost of the consolidation step alone. The binners and the assembly are shared by
# every arm of a dataset and are not in these numbers.
# Order throughout: hadza, fmt, cami3_toy, cami2_gi, cami2_oral, cami2_skin.
WALL_HOURS = {
    "mw1": [3.8672, 3.6313, 11.8353, 6.4732, 10.3242, 10.0773],
    "binette": [0.2626, 0.1520, 0.3089, 0.1309, 0.2641, 0.2803],
    "magscot": [0.2848, 0.0955, 0.6025, 0.1900, 0.2957, 0.2659],
    "unitem": [0.5082, 0.2415, 0.8663, 0.4251, 0.6831, 0.6478],
    "dastool": [0.1895, 0.0555, 0.6686, 0.1149, 0.2626, 0.2282],
}
CPU_HOURS = {
    "mw1": [21.83, 18.48, 82.30, 48.61, 69.94, 72.86],
    "binette": [2.80, 1.38, 4.48, 2.21, 3.02, 3.15],
    "magscot": [2.24, 0.93, 5.34, 1.53, 2.30, 2.23],
    "unitem": [5.79, 2.64, 10.94, 4.70, 6.67, 6.87],
    "dastool": [2.32, 0.91, 6.03, 1.45, 2.55, 2.37],
}
# Peak memory of the consolidation step, drawn by no panel and kept here because it is the
# companion of the two time quantities above and docs/benchmarks.md reports it. It is the largest
# resident set size of the step, in GB (10^9 bytes), which misses the peaks inside the CheckM2 and
# GUNC forks: on the runs where both instruments exist, the running maximum of the process tree's
# anonymous memory is 4.0 to 4.9 times the resident-set figure. The two may not be mixed in one
# column, and the resident-set figure is a floor rather than a working set, which is why no panel
# of this figure draws memory.
PEAK_GB = {
    "mw1": [37.6, 37.2, 37.6, 37.1, 37.2, 37.1],
    "binette": [21.6, 16.9, 39.7, 17.0, 25.4, 26.4],
    "magscot": [3.3, 1.4, 6.0, 1.7, 2.2, 1.9],
    "unitem": [1.4, 0.6, 2.4, 1.1, 1.6, 1.7],
    "dastool": [1.7, 1.1, 3.3, 1.4, 1.9, 1.8],
}
# Cells that are lower bounds rather than measurements, drawn as an open marker. The set is empty
# because every cell these panels now draw is a competing tool's cold run.
COST_LOWER_BOUND = set()

# ---------------------------------------------------------------------------------------------
# Style
# ---------------------------------------------------------------------------------------------
#: Colour convention: MetaWrap2 blue, every other software brown. The dark shade of a pair is the
#: near-complete or inner segment and the light shade the high-quality or outer one.
BLUE, BLUE_LIGHT = "#2b6cb0", "#90cdf4"
OTHER, OTHER_LIGHT = "#8a7a66", "#e4ddd3"
CHIM, CHIM_LIGHT = "#c05621", "#f0c8a8"
INK, NOTE, GRID = "#1a202c", "#4a5568", "#e2e8f0"
#: The grey of a measurement that does not exist.
NAC = "#a0aec0"
KEY = {"mw2": (BLUE, BLUE_LIGHT), "mw1": (OTHER, OTHER_LIGHT), "other": (OTHER, OTHER_LIGHT)}
ARM_KEY = {
    "mw2": "mw2",
    "mw1": "mw1",
    "binette": "other",
    "magscot": "other",
    "unitem": "other",
    "dastool": "other",
    "cov": "mw2",
}

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 7,
        "axes.titlesize": 7.0,
        "axes.labelsize": 6.8,
        "xtick.labelsize": 6.0,
        "ytick.labelsize": 6.0,
        "legend.fontsize": 6.0,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.2,
        "ytick.major.size": 0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
    }
)
BAR_H = 0.74
BOLD_ROWS = {"mw2", "cov"}

# ---------------------------------------------------------------------------------------------
# Layout
# ---------------------------------------------------------------------------------------------
# Every panel of this figure draws the same number of rows at the same pitch, so every panel is
# the same height and a bar is the same thickness anywhere on the page: one block of MetaWrap2
# rows, then the competing tools. A panel with a row to spare is padded at the bottom rather than
# stretched, which row_axis does by fixing the value axis to PANEL_SPAN in every panel.
# The six count panels sit in a grid of three rows of two, a and b first, then c, d and e, f, so
# each is half the page wide and carries its own arm labels and none reads off a neighbour. No
# key: the axis labels, the counts printed in the bars and the README caption say what the fills
# mean.
FIG_W = 7.09  # 180 mm, two-column width
ROW_H = 0.190  # the row pitch of the pipeline figure, so the two read at one scale
#: Rows every panel draws, and the gap between row groups, which is zero: every row of every panel
#: is on one pitch, so no arm is set apart by its spacing. This figure is shorter than the
#: pipeline figure because it has six rows to that figure's seven, not because its panels differ.
ROWS_PER_PANEL, GROUP_GAP = 6, 0.0
PANEL_SPAN = (ROWS_PER_PANEL - 1) + GROUP_GAP
#: Space above the first row and below the last, in row units, applied by row_axis.
ROW_PAD_TOP, ROW_PAD_BOTTOM = 0.62, 0.55
PANEL_H = (PANEL_SPAN + ROW_PAD_TOP + ROW_PAD_BOTTOM) * ROW_H
#: Vertical furniture, in inches: the top margin, a panel title with its letter, the tick labels
#: and axis label under a panel, the gap between one row of panels and the next, and the bottom
#: margin. A panel title names its dataset and its axis label names the quantity and the
#: instrument; everything that would need a sentence is in the legend instead.
TOP_H, TITLE_H, XLABEL_H = 0.20, 0.16, 0.30
#: The schematic strip at the top: its own height, and the clearance under it. It spans the page.
SCHEM_H, SCHEM_GAP_H = 2.16, 0.26
#: Left edge of the schematic strip. The count panels start at LEFT, which reserves an inch for
#: their row labels; the schematic labels itself, so that inch would be blank.
SCHEM_LEFT = 0.049
ROW_GAP_H, BOTTOM_H = 0.10, 0.03
#: Width in inches kept for a panel's own arm labels, left of the axes and in the grid's gutter.
#: Set by the longest label, "MetaWrap2 refiner" at 6.5 pt bold, with MetaWrap1's beside it.
LABEL_W, GUTTER_PAD = 1.10, 0.07
LEFT, RIGHT = LABEL_W / FIG_W, 0.996


# ---------------------------------------------------------------------------------------------
# Panel a, what the consolidator does. Schematic: no value in this panel is a measurement. Every
# number printed in it is one of the method's own constants, from src/metawrap2/consolidation.py
# at release 2.1.8: the overlap floor and the length ratio that make two bins adjacent, the clique
# size, the length window a derived candidate has to fall inside, the contamination weight in the
# score, the novel-sequence fraction a candidate has to offer, and the ceiling on the chosen set.
#
# Four quadrants, read clockwise from the top left, so the account leaves the contig axis at the
# top left and comes back to the same contig axis at the bottom left: the input bins, the overlap
# graph with the set operations each clique of it gives, the score, and what is admitted. A block
# at a given x is the same contig in quadrant 1 and in quadrant 4, and a candidate named in one
# quadrant keeps its name in the others. Another tool's bin is grey, MetaWrap2's own candidates
# are blue, and the one warm colour in the panel is contamination.
# ---------------------------------------------------------------------------------------------
#: The outline of a set-operation icon, the one grey the panel uses outside the contig axis.
SCHEM_GREY = "#9aa5b1"


def panel_algorithm(ax):
    """What the consolidator does, in four quadrants read clockwise from the top left.

    Quadrant 1 is the input: one assembly and the bins three binners made of it, over a contig
    axis. Quadrant 2 is the overlap graph and the candidates cut out of a clique of it. Quadrant 3
    is the score the candidates are ranked by. Quadrant 4 returns to the contig axis of quadrant 1
    at the same x and takes candidates best first, while they still bring bases nothing kept has.

    Schematic. Nothing in it is a measurement; the numbers printed are the method's own constants
    at release 2.1.8.
    """
    from matplotlib.patches import Ellipse, FancyArrowPatch, Rectangle

    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    #: x-units per y-unit of the same length on paper, so that a circle drawn here comes out round.
    asp = SCHEM_H / ((RIGHT - SCHEM_LEFT) * FIG_W)
    CONT = "#c05621"  # contamination, the one warm quantity in the panel
    MINE, MINE_FILL = BLUE, "#cfe0f2"  # a MetaWrap2 candidate
    WASH, WASH_INK = "#dde9f6", "#3d6f9e"  # sequence the bins kept so far already hold
    BAND_A, BAND_B = "#eef1f5", "#e2e7ed"  # the two genomes, behind the input bins
    STRUCK = "#7c8795"  # a candidate passed over
    H, H1 = 0.034, 0.040  # height of one row of the contig axis, 1 and 4

    #: The three binners, each in its own grey because none of them is MetaWrap2, with the letter
    #: that stands for its bin in the other three quadrants.
    binners = [
        ("metaBAT2", "M", "#2d3748", "#ccd3dc"),
        ("SemiBin2", "S", "#445061", "#d8dee6"),
        ("COMEBin", "C", "#5b6775", "#e3e8ee"),
    ]
    #: Contig lengths along the shared axis: ten contigs of one genome, then eight of another.
    widths = [
        1.1,
        0.8,
        1.4,
        0.9,
        1.6,
        1.0,
        1.3,
        0.7,
        1.5,
        1.1,
        1.2,
        0.9,
        1.4,
        1.0,
        0.8,
        1.3,
        0.7,
        1.1,
    ]
    split = 10
    #: Who got what. C reaches into the other genome and holds all but one contig of its own, M and
    #: S each hold part of one genome, and M and S overlap, M and C overlap, S and C do not: the
    #: overlap graph is the chain C-M-S. The overlaps are small enough that C clears the admission
    #: rule of quadrant 4, which the printed share of new bases in that quadrant is read from.
    bins = {"M": [0, 1, 2, 3, 4], "S": [3, 4, 5, 6, 7, 8, 9], "C": [0] + list(range(10, 17))}

    # The contig axis, used at identical x by quadrant 1 and quadrant 4.
    AX0, AX1, GAP = 0.106, 0.372, 0.0016
    scale = (AX1 - AX0 - GAP * (len(widths) - 1)) / float(sum(widths))
    pos, _x = [], AX0
    for w in widths:
        pos.append((_x, w * scale))
        _x += w * scale + GAP
    RCOL = 0.506  # left edge of the right-hand column

    def blocks(idx, y, *, fill, edge, h=H, lw=0.4, z=4):
        for i in idx:
            px, pw = pos[i]
            ax.add_patch(Rectangle((px, y), pw, h, facecolor=fill, edgecolor=edge, lw=lw, zorder=z))

    def rail(y, h=H):
        ax.plot([AX0, AX1], [y + h / 2.0] * 2, color="#c9d0d8", lw=0.5, zorder=2)

    def tag(y, text, colour=INK, size=5.0, h=H, weight="normal", x=None):
        ax.text(
            AX0 - 0.009 if x is None else x,
            y + h / 2.0,
            text,
            fontsize=size,
            color=colour,
            ha="right",
            va="center",
            fontweight=weight,
        )

    def note(x, y, text, size=4.8, colour=INK, ha="left", va="top"):
        ax.text(x, y, text, fontsize=size, color=colour, ha=ha, va=va, linespacing=1.5)

    def heading(x, y, n, text):
        d = 0.066
        ax.add_patch(
            Ellipse((x + d * asp / 2.0, y), d * asp, d, facecolor=BLUE, edgecolor="none", zorder=5)
        )
        ax.text(
            x + d * asp / 2.0,
            y,
            "%d" % n,
            fontsize=4.8,
            color="#ffffff",
            ha="center",
            va="center",
            fontweight="bold",
            zorder=6,
        )
        ax.text(
            x + d * asp + 0.011,
            y,
            text,
            fontsize=5.8,
            color=INK,
            ha="left",
            va="center",
            fontweight="bold",
        )

    def frame(x0, y0, x1, y1):
        """A border round one step, so the four read as four separate steps."""
        from matplotlib.patches import FancyBboxPatch

        ax.add_patch(
            FancyBboxPatch(
                (x0, y0),
                x1 - x0,
                y1 - y0,
                boxstyle="round,pad=0.004,rounding_size=0.012",
                linewidth=0.6,
                edgecolor="#9aa5b1",
                facecolor="none",
                clip_on=False,
                zorder=0,
            )
        )

    def step_arrow(x0, y0, x1, y1):
        """The flow between two steps: 1 to 2 across the top, down the right, 3 to 4 back."""
        ax.add_patch(
            FancyArrowPatch(
                (x0, y0),
                (x1, y1),
                arrowstyle="-|>",
                mutation_scale=7,
                lw=0.9,
                color="#55606d",
                shrinkA=0,
                shrinkB=0,
                clip_on=False,
                zorder=7,
            )
        )

    # The four steps, framed: 1 and 2 across the top, 4 and 3 across the bottom.
    frame(0.004, 0.566, 0.460, 0.996)
    frame(0.490, 0.566, 0.951, 0.996)
    frame(0.004, 0.026, 0.460, 0.500)
    frame(0.490, 0.026, 0.951, 0.500)
    # Read clockwise: along the top, down the right-hand side, then back along the bottom.
    step_arrow(0.464, 0.781, 0.486, 0.781)
    step_arrow(0.720, 0.562, 0.720, 0.504)
    step_arrow(0.486, 0.263, 0.464, 0.263)

    # Indented past the panel letter, which sits where every other panel's letter sits.
    ax.text(
        0.030,
        1.010,
        "How the bin_refinement consolidator chooses a bin set",
        fontsize=6.8,
        fontweight="bold",
        color=INK,
        ha="left",
        va="bottom",
    )
    note(
        0.950,
        1.012,
        "schematic: no number in this panel is a measurement",
        size=5.0,
        ha="right",
        va="bottom",
    )

    # ---- 1, top left: one assembly, and what three binners made of it ------------------------
    heading(0.020, 0.958, 1, "one assembly, three binners' bins")
    y_asm, y_bin = 0.852, [0.786, 0.726, 0.666]
    x_split = pos[split][0] - GAP / 2.0
    band_top, band_bot = y_asm + H1 + 0.012, y_bin[-1] - 0.014
    ax.add_patch(
        Rectangle(
            (AX0 - 0.004, band_bot),
            x_split - AX0 + 0.004,
            band_top - band_bot,
            facecolor=BAND_A,
            edgecolor="none",
            zorder=1,
        )
    )
    ax.add_patch(
        Rectangle(
            (x_split, band_bot),
            AX1 + 0.004 - x_split,
            band_top - band_bot,
            facecolor=BAND_B,
            edgecolor="none",
            zorder=1,
        )
    )
    ax.plot([x_split] * 2, [band_bot, band_top], color="#ffffff", lw=1.1, zorder=2)
    note((AX0 + x_split) / 2.0, band_top + 0.005, "genome 1", ha="center", va="bottom")
    note((x_split + AX1) / 2.0, band_top + 0.005, "genome 2", ha="center", va="bottom")
    blocks(range(len(widths)), y_asm, fill="#ffffff", edge="#55606d", h=H1)
    tag(y_asm, "assembly", weight="bold", h=H1)
    for (name, key, edge, fill), yy in zip(binners, y_bin):
        rail(yy, h=H1)
        blocks(bins[key], yy, fill=fill, edge=edge, h=H1)
        tag(yy, "%s  %s" % (name, key), colour=edge, h=H1)
    note(0.020, 0.616, "No binner holds a whole genome, and one reaches into the other.")

    # The key for both contig axes, in the space between quadrant 1 and quadrant 4.
    key = [
        ("another tool's bin", "#dde2e9", "#4f5a68"),
        ("a MetaWrap2 candidate", MINE_FILL, MINE),
        ("bases already kept", "none", STRUCK),
    ]
    kx = 0.020
    for text, fill, edge in key:
        ax.add_patch(
            Rectangle((kx, 0.528), 0.013, 0.020, facecolor=fill, edgecolor=edge, lw=0.4, zorder=4)
        )
        ax.text(kx + 0.019, 0.538, text, fontsize=4.6, color=NOTE, ha="left", va="center")
        kx += 0.035 + 0.0056 * len(text)

    # ---- 2, top right: the overlap graph, and the candidates cut from a clique ----------------
    heading(RCOL, 0.958, 2, "overlap graph, cut into candidates")
    node_d, node_y = 0.076, 0.886
    node_x = {"C": RCOL + 0.030, "M": RCOL + 0.086, "S": RCOL + 0.142}
    for a, b in (("C", "M"), ("M", "S")):
        ax.plot([node_x[a], node_x[b]], [node_y] * 2, color="#2d3748", lw=1.1, zorder=3)
    ax.add_patch(
        FancyArrowPatch(
            (node_x["C"], node_y),
            (node_x["S"], node_y),
            arrowstyle="-",
            lw=0.7,
            color="#9aa5b1",
            linestyle=(0, (1.8, 1.8)),
            connectionstyle="arc3,rad=0.32",
            shrinkA=1,
            shrinkB=1,
            zorder=3,
        )
    )
    note(node_x["M"], node_y - 0.064, "no edge", size=4.6, ha="center", va="top")
    for name, key, edge, fill in binners:
        ax.add_patch(
            Ellipse(
                (node_x[key], node_y),
                node_d * asp,
                node_d,
                facecolor=fill,
                edgecolor=edge,
                lw=0.7,
                zorder=5,
            )
        )
        ax.text(
            node_x[key],
            node_y,
            key,
            fontsize=5.2,
            color=edge,
            ha="center",
            va="center",
            fontweight="bold",
            zorder=6,
        )
    note(
        RCOL + 0.172,
        0.906,
        "an edge: >= 10% of the smaller bin\nshared, lengths within 4x",
        size=4.6,
    )

    note(RCOL, 0.778, "each clique of two or three bins, here M and S, gives")
    icon_d, icon_y = 0.084, 0.698

    def venn(cx, kind, text):
        off = 0.30 * icon_d * asp
        rings = []
        for dx in (-off, off):
            ring = Ellipse(
                (cx + dx, icon_y),
                icon_d * asp,
                icon_d,
                facecolor="none",
                edgecolor="#5b6775",
                lw=0.6,
                zorder=6,
            )
            ax.add_patch(ring)
            rings.append(ring)
        if kind == "and":
            lens = Ellipse(
                (cx + off, icon_y),
                icon_d * asp,
                icon_d,
                facecolor=MINE_FILL,
                edgecolor="none",
                zorder=4,
            )
            ax.add_patch(lens)
            lens.set_clip_path(rings[0])
        else:
            for dx in ((-off, off) if kind == "or" else (-off,)):
                ax.add_patch(
                    Ellipse(
                        (cx + dx, icon_y),
                        icon_d * asp,
                        icon_d,
                        facecolor=MINE_FILL,
                        edgecolor="none",
                        zorder=4,
                    )
                )
            if kind == "not":
                ax.add_patch(
                    Ellipse(
                        (cx + off, icon_y),
                        icon_d * asp,
                        icon_d,
                        facecolor="#ffffff",
                        edgecolor="none",
                        zorder=5,
                    )
                )
        ax.text(
            cx, icon_y - icon_d / 2.0 - 0.018, text, fontsize=4.8, color=INK, ha="center", va="top"
        )

    venn(RCOL + 0.032, "and", "M and S")
    venn(RCOL + 0.098, "or", "M or S")
    venn(RCOL + 0.164, "not", "M not S")
    note(
        RCOL + 0.196,
        0.722,
        "one difference per member, and\nevery input bin kept as it is",
        size=4.6,
    )
    note(RCOL, 0.604, "Cliques, not components: a union of C and S is two genomes.")

    # ---- 3, bottom right: the score, and no gate in front of it -------------------------------
    heading(RCOL, 0.448, 3, "scored, with no completeness gate")
    BAR0, BAR1, BAR_H = 0.688, 0.912, 0.024  # baseline, 100% complete, height of one bar
    unit = (BAR1 - BAR0) / 100.0
    note(BAR0 - 0.005, 0.410, "2 x contamination", size=4.6, colour=CONT, ha="right", va="center")
    note(BAR0 + 0.005, 0.410, "completeness", size=4.6, colour=MINE, va="center")
    scored = [
        ("M or S", 95, 5, "1", 0.370),
        ("C", 92, 17, "2", 0.328),
        ("M not S", 30, 3, "3", 0.286),
        ("M or C", 68, 24, "4", 0.244),
        ("Z", 12, 4, None, 0.186),
    ]
    ax.plot([BAR0] * 2, [0.186 - 0.006, 0.370 + BAR_H + 0.006], color="#c6ced7", lw=0.5, zorder=3)
    for name, comp, cont, rank, y in scored:
        if rank is None:
            ax.plot(
                [RCOL, BAR1],
                [y + BAR_H + 0.016] * 2,
                color="#d7dde5",
                lw=0.5,
                linestyle=(0, (2, 2)),
                zorder=2,
            )
            note(
                BAR1,
                y + BAR_H / 2.0,
                "much further down the same ranking",
                size=4.6,
                ha="right",
                va="center",
            )
        ax.add_patch(
            Rectangle((BAR0, y), comp * unit, BAR_H, facecolor=MINE, edgecolor="none", zorder=4)
        )
        ax.add_patch(
            Rectangle(
                (BAR0 - 2.0 * cont * unit, y),
                2.0 * cont * unit,
                BAR_H,
                facecolor=CONT,
                edgecolor="none",
                zorder=4,
            )
        )
        tag(y, name, h=BAR_H, x=RCOL + 0.057, colour=INK if rank else NOTE)
        if rank:
            ax.text(
                RCOL,
                y + BAR_H / 2.0,
                rank,
                fontsize=5.0,
                ha="left",
                va="center",
                color=INK if rank == "1" else NOTE,
                fontweight="bold",
            )
    note(
        RCOL,
        0.130,
        "Nothing is filtered out first: Z, the best bin another genome\nhas, "
        "reads 12% complete, and a gate would delete it.",
    )

    # ---- 4, bottom left: best first, while a candidate still brings bases ---------------------
    heading(0.020, 0.448, 4, "taken best first, if it adds bases")
    rows = [
        ("M or S", sorted(set(bins["M"] + bins["S"])), True),
        ("C", bins["C"], True),
        ("M not S", [0, 1, 2], False),
        ("M or C", sorted(set(bins["M"] + bins["C"])), False),
    ]
    kept = set()
    for i, (name, idx, admit) in enumerate(rows):
        y = (0.390, 0.336, 0.252, 0.198)[i]
        if i == 2:  # everything the two kept bins hold, washed in behind the rest
            ax.add_patch(
                Rectangle(
                    (AX0 - 0.004, 0.186),
                    AX1 - AX0 + 0.008,
                    0.102,
                    facecolor=WASH,
                    edgecolor="none",
                    zorder=1,
                )
            )
            note(
                AX1,
                0.292,
                "bases the two bins above already hold, between them",
                size=4.6,
                colour=WASH_INK,
                ha="right",
                va="bottom",
            )
        new = [j for j in idx if j not in kept]
        frac = 100.0 * sum(widths[j] for j in new) / sum(widths[j] for j in idx)
        rail(y)
        if admit:
            blocks([j for j in idx if j in kept], y, fill="none", edge=STRUCK)
            blocks(new, y, fill=MINE_FILL, edge=MINE)
            kept.update(idx)
            tag(y, name, colour=MINE, weight="bold")
            note(AX1 + 0.012, y + H / 2.0, "%d%% new" % round(frac), colour=MINE, va="center")
        else:
            blocks(idx, y, fill="none", edge=STRUCK)
            tag(y, name, colour=STRUCK)
            note(AX1 + 0.012, y + H / 2.0, "%d%% new" % round(frac), colour=STRUCK, va="center")
            ax.plot([AX0, AX1], [y + H / 2.0] * 2, color=STRUCK, lw=0.6, zorder=6)

    # Under the last row, which kept bin holds which part of it: neither holds all of it.
    for span, text in (((0, 4), "all in M or S"), ((10, 16), "all in C")):
        x0, x1 = pos[span[0]][0], pos[span[1]][0] + pos[span[1]][1]
        ax.plot([x0, x0, x1, x1], [0.190, 0.184, 0.184, 0.190], color=WASH_INK, lw=0.5, zorder=5)
        note((x0 + x1) / 2.0, 0.180, text, size=4.6, colour=WASH_INK, ha="center")
    note(
        0.020,
        0.130,
        "Kept only while at most a fifth of its bases are already held by a bin kept before it.\n"
        "M or C brings nothing: M or S and C hold every base of it between them.",
    )


def colours(arm):
    return KEY[ARM_KEY[arm]]


def panel_letter(ax, letter, dx=0.0, x=None):
    """Letter at the left edge of the panel including its tick labels, level with the title.

    A panel that draws no row labels has a narrower tight box than the panel above it in the same
    column, so its letter would sit further right. Pass x to put a letter at the x another panel's
    letter used and keep a column of letters straight. Returns the x it drew at.
    """
    fig = ax.figure
    if x is None:
        bb = ax.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())
        x = max(bb.x0 + dx, 0.002)
    fig.text(
        x,
        ax.get_position().y1 + 0.005,
        letter,
        fontsize=9,
        fontweight="bold",
        ha="left",
        va="bottom",
    )
    return x


def row_positions(groups, gap=GROUP_GAP):
    """Row centres for one or more row groups, consecutive inside a group, a gap between groups."""
    pos, y = [], 0.0
    for i, group in enumerate(groups):
        if i:
            y += gap
        for _key in group:
            pos.append(y)
            y += 1.0
    return pos


def row_axis(ax, keys, ypos, labels, size=6.5):
    """Shared row geometry, one row per tool.

    Every panel gets the same value axis whatever it draws, from the same row count and the same
    row pitch, so all panels are the same height and a bar means the same thickness anywhere in
    the figure. A panel with a row to spare is padded at the bottom rather than stretched.
    """
    ax.set_yticks(ypos)
    ax.set_yticklabels([run_label(k) for k in keys] if labels else [], fontsize=size)
    if labels:
        for lab, key in zip(ax.get_yticklabels(), keys):
            if key in BOLD_ROWS:
                lab.set_fontweight("bold")
    ax.set_ylim(PANEL_SPAN + ROW_PAD_BOTTOM, -ROW_PAD_TOP)
    ax.xaxis.grid(True, color=GRID, lw=0.4)
    ax.set_axisbelow(True)


def band(fig_h, y_top, h):
    """Top and bottom of an axes band in figure fractions, given inches from the page top."""
    return 1.0 - y_top / fig_h, 1.0 - (y_top + h) / fig_h


def blank_row(ax, y, frac=0.17, log=False):
    """A measurement that does not exist, drawn as an open stub so the row keeps its label.

    A dashed rule from the left edge of the value axis
    closed by an upright tick, so the row keeps its label and the gap is visible on the page.
    """
    lo, hi = ax.get_xlim()
    x1 = lo * (hi / lo) ** frac if log else lo + frac * (hi - lo)
    ax.plot([lo, x1], [y, y], color=NAC, lw=0.7, ls=(0, (1.6, 1.4)), zorder=3, clip_on=False)
    ax.plot([x1], [y], "|", color=NAC, ms=4.0, mew=0.7, zorder=3, clip_on=False)


def fits(ax, renderer, x0, x1, y, text, size, margin=5):
    """Whether text of this size fits inside the segment [x0, x1]."""
    t = ax.text((x0 + x1) / 2, y, text, ha="center", va="center", fontsize=size)
    width_px = t.get_window_extent(renderer).width
    seg_px = ax.transData.transform((x1, y))[0] - ax.transData.transform((x0, y))[0]
    t.remove()
    return width_px + margin <= seg_px


def inside_right(ax, renderer, x0, x1, y, text, size, pad, colour, after=None):
    """House convention: a number sits inside its own segment, right-aligned against its end.

    Only a segment measured too short to hold the text puts the number immediately outside that
    end instead, still reading left to right. `after` is the right edge of the number already
    placed in this row: a number that has spilled out of its own segment shortens the next one's
    room, and the next number then goes outside too rather than on top of it.
    """
    start = x0 if after is None else max(x0, after)
    if fits(ax, renderer, start, x1, y, text, size):
        return ax.text(x1 - pad, y, text, ha="right", va="center", fontsize=size, color=colour)
    return ax.text(max(x1, start) + pad, y, text, ha="left", va="center", fontsize=size, color=INK)


def right_edge(ax, renderer, t):
    """Right edge of a drawn text, in data coordinates."""
    bb = t.get_window_extent(renderer)
    return ax.transData.inverted().transform((bb.x1, bb.y0))[0]


def two_tier_rows(ax, renderer, rows, groups, ypos, size=5.8):
    """One bar per tool: the high-quality total, with its near-complete count dark inside it.

    Both counts are printed, each right-aligned inside its own segment: the near-complete count
    against the end of the dark segment and the high-quality total against the end of the light
    one, so no row can be read as a single number. Where a row's two counts coincide the bar is
    wholly dark and carries that one count.

    The best value of each tier is marked in bold over the whole panel, because every row drawn in
    a panel is one measurement of one comparison: the row groups only order the rows, this tool
    first and then the competing tools. A key with no cell gets an open stub instead of a bar.
    """
    cells = [rows[k] for group in groups for k in group if rows.get(k)]
    best_hq = max(c[0] for c in cells)
    best_nc = max(c[1] for c in cells)
    keys = [k for group in groups for k in group]
    lo = ax.get_xlim()[0]
    pad = (ax.get_xlim()[1] - lo) * 0.010
    for y, key in zip(ypos, keys):
        if not rows.get(key):
            blank_row(ax, y)
            continue
        hq, nc = rows[key][0], rows[key][1]
        dark, light = colours(arm_of(key))
        # both segments start at the panel's left edge, which the axis break says is not zero
        ax.barh(y, nc - lo, left=lo, color=dark, height=BAR_H)
        if hq > nc:
            ax.barh(y, hq - nc, color=light, left=nc, height=BAR_H)
        t = inside_right(ax, renderer, lo, nc, y, "%d" % nc, size, pad, "white")
        if nc == best_nc:
            t.set_fontweight("bold")
        if hq == nc:
            continue  # one run, one count: the whole bar is near-complete
        t = inside_right(
            ax, renderer, nc, hq, y, "%d" % hq, size, pad, INK, after=right_edge(ax, renderer, t)
        )
        if hq == best_hq:
            t.set_fontweight("bold")


def truncated_axis(ax, lowest, highest):
    """Scale a count axis to its own panel and mark that it does not start at zero.

    The lower limit is one tick step below the smallest value drawn in the panel, the smallest
    near-complete count included: step 10 where the panel spans 60 counts or more and 5 below
    that, floored to a multiple of the step after 10% of the span is taken off the smallest
    value. The ticks start clear of that edge so the break glyph has the corner to itself.
    """
    rng = highest - lowest
    step = 10.0 if rng >= 60 else 5.0
    lo = max(0.0, math.floor((lowest - 0.10 * rng) / step) * step)
    hi = highest + 0.14 * (highest - lo)
    ax.set_xlim(lo, hi)
    ticks = [t for t in ax.get_xticks() if lo + 0.07 * (hi - lo) < t <= highest]
    ax.set_xticks(ticks)
    ax.set_xticklabels(["%d" % t for t in ticks])
    if lo > 0:
        axis_break(ax)
    return lo


def axis_break(ax):
    """Two slashes through the left end of the value axis, the usual broken-axis glyph."""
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


# ---------------------------------------------------------------------------------------------
# Rows
# ---------------------------------------------------------------------------------------------
# One row order, used by every panel of the figure: the MetaWrap2 rows as a block at the top,
# then the competing tools, always in the same places. An arm a panel cannot measure keeps its
# row and its label and is drawn as an open stub, so a row means the same arm in every panel and
# a reader can read across them. Because the order is fixed it is not a ranking: the best value
# of each tier is marked in bold instead, and the legend says where the ranking matters.
ROW_GROUPS = [["cov"], ["mw1", "binette", "magscot", "unitem", "dastool"]]
ROW_KEYS = [key for group in ROW_GROUPS for key in group]


def dataset_panel(ax, renderer, ds, ylabels):
    """One real dataset: clean MAGs of each tool, CheckM2 and GUNC joined per bin.

    The refiner has no run over these bin sets and is the panel's open stub; every other row is
    that tool's own main arm of this comparison.
    """
    rows = {
        arm: (COUNTS[ds][REAL_RUN[arm]][:2] if REAL_RUN[arm] in COUNTS[ds] else None)
        for arm in ROW_KEYS
        if arm in REAL_RUN
    }
    drawn = [v for v in rows.values() if v is not None]
    ypos = row_positions(ROW_GROUPS)
    truncated_axis(ax, min(v[1] for v in drawn), max(v[0] for v in drawn))
    two_tier_rows(ax, renderer, rows, ROW_GROUPS, ypos)
    row_axis(ax, ROW_KEYS, ypos, ylabels)
    ax.set_title(DATASET_LABELS[ds], loc="left", pad=3)
    ax.set_xlabel("clean MAGs (CheckM2 with GUNC)", labelpad=1)


def gold_panel(ax, renderer, ds, ylabels):
    """One cohort: distinct genomes each arm recovered, one AMBER run against one gold standard.

    Which rows are stubs is the cohort's own, read from its block of the gold-standard table.
    Every arm is scored on all four cohorts, so these four panels draw six bars each. Each row
    sits in the same place of the fixed order, so a reader reads down a row across the four
    panels.
    """
    rows = {key: (hq, nc) for key, hq, nc in GOLD_ROWS[ds]}
    # every key of the cohort's block is a row of the fixed order, and what is left is its stubs
    assert set(rows) | set(gold_stubs(ds)) == set(ROW_KEYS), ds
    ypos = row_positions(ROW_GROUPS)
    truncated_axis(ax, min(v[1] for v in rows.values()), max(v[0] for v in rows.values()))
    two_tier_rows(ax, renderer, rows, ROW_GROUPS, ypos)
    row_axis(ax, ROW_KEYS, ypos, ylabels)
    ax.set_title(CAMI_LABELS[ds], loc="left", pad=3)
    ax.set_xlabel("distinct genomes (AMBER)", labelpad=1)


def arm_rows(ax, ylabels):
    """Row geometry of a per-arm panel: its rows, and the key drawn on each."""
    ypos = row_positions(ROW_GROUPS)
    row_axis(ax, ROW_KEYS, ypos, ylabels)
    return ypos, ROW_KEYS


def cost_panel(ax, table, fmt, xlim, ticks, xlabel, title, ylabels, memory=False):
    """One cost quantity of the consolidation step, one point per dataset and arm.

    Open markers are the cells of COST_LOWER_BOUND, lower bounds rather than gaps. The refiner's
    row is an open stub, having no run over these bin sets to cost.
    """
    ax.set_xscale("log")
    ax.set_xlim(*xlim)
    ypos, keys = arm_rows(ax, ylabels)
    trans = ax.get_yaxis_transform()
    for y, arm in zip(ypos, keys):
        if arm not in table:  # no per-dataset cost of the consolidation step for it
            blank_row(ax, y, log=True)
            if memory:
                ax.plot(
                    [0.955, 0.995],
                    [y] * 2,
                    transform=trans,
                    color=NAC,
                    lw=0.7,
                    ls=(0, (1.6, 1.4)),
                    clip_on=False,
                    zorder=3,
                )
                ax.plot(
                    [0.955],
                    [y],
                    "|",
                    transform=trans,
                    color=NAC,
                    ms=4.0,
                    mew=0.7,
                    clip_on=False,
                    zorder=3,
                )
            continue
        dark, light = colours(arm)
        vals = table[arm]
        cold = [v for v, ds in zip(vals, DATASETS) if (arm, ds) not in COST_LOWER_BOUND]
        bound = [v for v, ds in zip(vals, DATASETS) if (arm, ds) in COST_LOWER_BOUND]
        ax.plot(
            [min(vals), max(vals)], [y, y], color=light, lw=3.0, solid_capstyle="round", zorder=1
        )
        ax.scatter(cold, [y] * len(cold), s=14, color=dark, zorder=3, lw=0)
        ax.scatter(
            bound, [y] * len(bound), s=14, facecolors="white", edgecolors=dark, lw=0.7, zorder=4
        )
        ax.text(
            max(vals) * 1.25,
            y,
            fmt % (min(vals), max(vals)),
            ha="left",
            va="center",
            fontsize=6.0,
            color=INK if arm == "mw2" else NOTE,
        )
        if memory:
            ax.text(
                0.995,
                y,
                "%.1f-%.1f" % (min(PEAK_GB[arm]), max(PEAK_GB[arm])),
                ha="right",
                va="center",
                fontsize=6.0,
                color=INK if arm == "mw2" else NOTE,
                clip_on=False,
                transform=trans,
            )
    if memory:
        ax.text(
            0.995,
            min(ypos) - 0.90,
            "peak memory (GB)",
            ha="right",
            va="bottom",
            fontsize=6.0,
            color=NOTE,
            clip_on=False,
            transform=trans,
        )
    ax.set_xticks(ticks)
    ax.set_xticklabels([("%g" % t) for t in ticks])
    ax.set_xlabel(xlabel, labelpad=1)
    ax.set_title(title, loc="left", pad=3)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    # Vertical plan, in inches from the top of the page, so that the page is as tall as its
    # content needs and no further. Four rows of panels, every panel the same height, each with
    # its letter and its own short title.
    y_schem = TOP_H + TITLE_H
    y_ab = y_schem + SCHEM_H + SCHEM_GAP_H + TITLE_H
    y_cd = y_ab + PANEL_H + XLABEL_H + ROW_GAP_H + TITLE_H
    y_ef = y_cd + PANEL_H + XLABEL_H + ROW_GAP_H + TITLE_H
    y_gi = y_ef + PANEL_H + XLABEL_H + ROW_GAP_H + TITLE_H
    fig_h = y_gi + PANEL_H + XLABEL_H + BOTTOM_H

    fig = plt.figure(figsize=(FIG_W, fig_h))
    gutter = LABEL_W + GUTTER_PAD
    count_w = ((RIGHT - LEFT) * FIG_W - gutter) / 2.0

    def count_grid(y_top):
        """One row of the count grid: two panels, the gutter holding the right one's labels."""
        top, bottom = band(fig_h, y_top, PANEL_H)
        return fig.add_gridspec(
            1, 2, left=LEFT, right=RIGHT, top=top, bottom=bottom, wspace=gutter / count_w
        )

    top_s, bottom_s = band(fig_h, y_gi, PANEL_H)
    # The two cost panels sit on the same two columns as a-f, so every panel of the figure
    # lines up vertically; the peak-memory column rides inside the right-hand panel.
    summary = fig.add_gridspec(
        1,
        2,
        left=LEFT,
        right=RIGHT,
        top=top_s,
        bottom=bottom_s,
        wspace=(LABEL_W + GUTTER_PAD) / (((RIGHT - LEFT) * FIG_W - (LABEL_W + GUTTER_PAD)) / 2.0),
    )
    renderer = fig.canvas.get_renderer()

    top_a, bottom_a = band(fig_h, y_schem, SCHEM_H)
    gs_a = fig.add_gridspec(1, 1, left=SCHEM_LEFT, right=RIGHT, top=top_a, bottom=bottom_a)
    ax_a = fig.add_subplot(gs_a[0, 0])
    panel_algorithm(ax_a)
    ax_a_letter = ax_a  # placed after the count panels, so it can use their letter x

    letter_x = {}
    grid = count_grid(y_ab)
    for i, ds in enumerate(REAL):
        ax = fig.add_subplot(grid[0, i])
        dataset_panel(ax, renderer, ds, ylabels=True)
        letter_x[i] = panel_letter(ax, "bc"[i])

    for row, y_top in enumerate((y_cd, y_ef)):
        grid = count_grid(y_top)
        for col in range(2):
            i = 2 * row + col
            ax = fig.add_subplot(grid[0, col])
            gold_panel(ax, renderer, CAMI[i], ylabels=True)
            panel_letter(ax, "defg"[i])

    ax_g = fig.add_subplot(summary[0, 0])
    cost_panel(
        ax_g,
        WALL_HOURS,
        "%.2f-%.2f",
        (0.04, 40),
        [0.1, 1, 10],
        "wall-clock hours (log scale)",
        "Wall clock",
        ylabels=True,
    )
    panel_letter(ax_g, "h", x=letter_x[0])
    ax_h = fig.add_subplot(summary[0, 1])
    cost_panel(
        ax_h,
        CPU_HOURS,
        "%.1f-%.1f",
        (0.6, 320),
        [1, 10, 100],
        "CPU-hours (log scale)",
        "CPU-hours",
        ylabels=True,
    )
    panel_letter(ax_h, "i")
    # The schematic spans the page, so its letter sits at the page margin rather than at
    # the x the count panels use, which is set by their row labels.
    panel_letter(ax_a_letter, "a", x=letter_x[0])

    out = os.path.join(here, "..", "..", "docs", "figures", "figure_3.png")
    save_png(fig, out)
    plt.close(fig)
    print("wrote", os.path.normpath(out))


def save_png(fig, path):
    """300 dpi PNG, reduced to a 256-colour palette so the file stays small. Without Pillow the
    figure is written straight out, at the same resolution. Fixed metadata so repeated runs give
    identical files."""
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
