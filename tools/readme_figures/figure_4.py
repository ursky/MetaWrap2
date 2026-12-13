"""Figure 4: co-assembly grouping, MetaWrap2 against MAGNETO and Bin Chicken.

Five panels and two cohorts, read as a grid: the columns are the two real cohorts and the first
two rows are the two ways the comparison is held fixed. Column 1 is 50 human gut metagenomes,
column 2 is 36 Baltic Sea water samples. The two cohorts have different absolute counts and never
share an axis; the two columns of a row hold the same question on different data.

  Row 1 (a, b).  Dereplicated clean MAGs at a matched number of co-assembly groups, which is the
  number of assemblies a user pays for. Every arm of a point's group count was run at that group
  count, so the comparison measures which samples were pooled and not how many groups there were.

  Row 2 (c, d).  The same counts at a matched memory budget. Each tool's own step is the best it
  reaches at or below a budget, so "who leads at this budget" has an answer at every budget and
  not only at the group counts of row 1. At a matched group count the MetaWrap2 partitions pool more
  samples per group and so cost more assembly memory; holding memory fixed removes that
  difference.

  Row 3 (f, g).  What making the decision costs: 6.1 to 15.1 times less memory than the distance
  step that decides MAGNETO's groups on the same input, and 18.5 to 66.6 times less than Bin
  Chicken's profiling run.

Two cohorts measured here are not drawn. The designed 20-sample cohort is a tie at every matched
group count, 120 against 121 at 2 groups, 109 against 109 at 8 and 76 against 76 at 16, every
margin inside the run-to-run spread, so it supports nothing in row 1. CAMI3 toy measures cost and
correctness rather than ranking groupings.

Two measured properties of this benchmark govern how the comparison panels are drawn:

  * Four independent pipeline runs of one identical partition of the designed cohort returned
    127, 128, 129 and 131 distinct genomes, so a margin of four or fewer is run-to-run spread.
    Rows 1 and 2 draw that spread as a band around the MetaWrap2 series and no panel claims
    inside it.
  * Several arms are the same partition scored twice, checked group by group. No pair drawn
    against each other in this figure is one partition; the pairs that are, all on the two
    simulated cohorts, are not drawn here at all.

Each cohort is counted under its own authority and the authorities never share an axis. Both
cohorts of this figure are real and have no gold standard, so every count is dereplicated clean
high-quality MAGs from the per-bin CheckM2 and GUNC join. Bin counts before dereplication rank the
arms the other way round and are never used. Cost sits on its own axis and is never divided into
quality. A measurement that does not exist is drawn as a labelled blank.

No figure-wide key: every series is named once inside its own panel next to its own line. Colour
convention: MetaWrap2 blue, every other software brown; arms that are not software keep their own
marks, a random partition and a fixed end in grey.

The counts and costs are the measurements the grouping tables in docs/benchmarks.md carry. Run
this file to regenerate docs/figures/figure_4.png, at 300 dpi and reduced to a 256-colour palette
so the file stays small.
"""

import io
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------------------------
# Data.
#
# Rows 1 and 2 use the two real cohorts only, both scored the same way: dereplicated clean MAGs,
# the per-bin AND of CheckM2 >= 70% completeness and <= 10% contamination with a GUNC pass. Cost is
# the measured peak resident memory of the largest co-assembly of the arm.
#
# Row 1 draws only arms that returned the group count they were asked for, so each point is a
# matched comparison. Row 2 draws every arm of the cohort with both a quality value and a peak
# memory value.
# ---------------------------------------------------------------------------------------------

NOISE_FLOOR = 4  # 127, 128, 129, 131 distinct genomes over four runs of one partition.

# ---- Panels a and b, matched group count -----------------------------------------------------
# A series is (group count, clean MAGs, the text that labels the point, the label offset in points,
# horizontal alignment, vertical alignment). A series is named once, at the group count where its
# own points are furthest from the others.
#
# a, 50 MetaHIT gut metagenomes, at 2, 4, 8 and 16 groups.
#   MetaWrap2   86, 81, 94, 73
#   MAGNETO     82, 71, 67, 60
#   random      83, 43, 36, 22
#   Bin Chicken no arm on this cohort is matched: asked for 2, 4, 8 and 16 groups it returned
#               30, 26, 35 and 40, so it has no point at any group count here. Its arms on this
#               cohort are also not a reproduction of the published tool.
# Margins over MAGNETO: +4 at 2 groups, which equals the run-to-run spread and so is a tie, then
# +10, +27 and +13. Every pair is a different partition.
GUT50_MATCHED = {
    "ours": [
        (2, 86, "", (8, 1), "left", "center"),
        (4, 81, "", (0, 7), "center", "bottom"),
        (8, 94, "", (0, 7), "center", "bottom"),
        (16, 73, "", (0, 7), "center", "bottom"),
    ],
    "magneto": [
        (2, 82, "", (-6, -8), "right", "top"),
        (4, 71, "", (0, -8), "center", "top"),
        (8, 67, "", (0, -8), "center", "top"),
        (16, 60, "", (0, -8), "center", "top"),
    ],
    "random": [
        (2, 83, "", (0, 0), "left", "top"),
        (4, 43, "", (0, 0), "center", "top"),
        (8, 36, "", (0, 0), "center", "top"),
        (16, 22, "", (0, 0), "center", "top"),
    ],
    # Drawn at the group count each run returned, so they sit past 16: asked for 2, 4, 8 and 16
    # this tool returned 30, 26, 35 and 40.
    # No arm of any other series ran at those counts, so none of these four is a comparison; they
    # are here so the tool is visible and its own choice of grouping can be read off the axis.
    "binchicken": [
        (26, 52, "", (0, 0), "center", "bottom"),
        (30, 70, "", (0, 8), "center", "bottom"),
        (35, 46, "", (0, 0), "center", "top"),
        (40, 32, "", (0, 0), "center", "top"),
    ],
    "stubs": [],
    # MAGNETO's silhouette picks 18 groups here, which is the donor count. Bin Chicken's default
    # group size of 2 over 50 samples lands near 25 groups, and the nearest arm measured is the
    # 26-group one; like every Bin Chicken arm of this cohort it is outside SingleM's read-length
    # regime and its realised count includes this benchmark's own singleton padding.
    # MetaWrap2's automatic group count on this cohort is k = 13 at 77 clean MAGs, which is below
    # every forced k of its own series, 86 at 2, 89 at 5, 85 at 10 and 81 at 18. The ring is drawn
    # because it is what a user gets by default. No competitor ran at 13 groups, so it is not a
    # matched comparison with anything.
    "defaults": [
        (13, 77, "ours", "", (0, 0), "center"),
        (18, 58, "magneto", "", (0, 0), "center"),
        (26, 52, "binchicken", "", (0, 0), "center"),
    ],
    "ceiling": (91, "", 1.5, "left", "bottom"),
    # The other fixed end, one assembly per sample, which is the worst case and the
    # count every method also coincides at: 50 groups over 50 samples.
    "single": (50, 22, "", "left"),
    "note": "",
}
# b, 36 Baltic Sea water samples, at 2, 4, 8 and 16 groups.
#   MetaWrap2   150 (this partition reproduces MAGNETO's exactly at 2 groups), 149, 140, 138
#   MAGNETO     148, 137, 110, 97
#   random      137, 94, 62, 45
#   Bin Chicken the only two matched arms of this cohort: asked for 8 groups it returned 9 and
#               77 MAGs, asked for 16 it returned 18 and 66, and each point is drawn at the count
#               it returned. Asked for 2 and 4 it returned 19 groups with 120 MAGs and 12 groups
#               with 128, neither matched, so neither carries a point here; both are drawn
#               against memory in d.
# Margins over MAGNETO: +2 at 2 groups, inside the spread and so a tie, then +12, +30 and +41.
# Margins over an arbitrary partition at the same group count: +13, +55, +78 and +93. Margins
# over Bin Chicken in the two arms where its count is matched: +63 at 8 groups and +72 at 16.
# Every one of those is between different partitions and above the noise floor.
#
# The sweep also measures the shape of each series. Over 2 to
# 16 groups MetaWrap2 holds 150, 149, 140 and 138 while MAGNETO falls 148, 137, 110, 97 and an
# arbitrary partition falls 137, 94, 62, 45. The MetaWrap2 yield is nearly flat in the number
# of assemblies a user pays for, 8% off its own best over a factor of 8 in group count, against
# 34% for MAGNETO and 67% for the control; that is the property the grouper exists to provide
# and what the panel's own subtitle reports. The same ordering holds on the gut cohort less
# cleanly, 86, 81, 94 and 73 against 82, 71, 67, 60 and 83, 43, 36, 22, non-monotonic because
# that cohort's 8-group arm is its best.
WATER36_MATCHED = {
    # The 2-group column holds all three series inside 13 MAGs, 150, 148 and 137, and the pooled
    # ceiling rule sits only 12 MAGs above the highest of them, so no number fits above a marker
    # there. All three are printed to the left of the shared x position instead, in a stack whose
    # vertical order is the order of the three markers it labels, each in its own series colour.
    # The 148 is printed because the 2-group column is the one column of this panel where this
    # work does not lead, so the tie is stated on the page.
    "ours": [
        (2, 150, "", (8, 2), "left", "center"),
        (4, 149, "", (6, 1), "left", "bottom"),
        (8, 140, "", (0, -10), "center", "top"),
        (16, 138, "", (0, 7), "center", "bottom"),
    ],
    "magneto": [
        (2, 148, "", (-6, -14), "right", "center"),
        (4, 137, "", (0, -8), "center", "top"),
        (8, 110, "", (0, -8), "center", "top"),
        (16, 97, "", (0, 7), "center", "bottom"),
    ],
    "random": [
        (2, 137, "", (0, 0), "right", "center"),
        (4, 94, "", (0, 0), "center", "top"),
        (8, 62, "", (0, 0), "center", "top"),
        (16, 45, "", (0, 0), "right", "center"),
    ],
    # All four of this cohort's runs, each at the count it returned. Two of them, 9 and 18, are
    # the counts the grid records as matched to a block, so they are the only two that pair with
    # another series; 12 and 19 are its own choices and pair with nothing.
    "binchicken": [
        (9, 77, "", (0, 0), "left", "bottom"),
        (12, 128, "", (-7, 0), "right", "center"),
        (18, 66, "", (0, 0), "left", "top"),
        (19, 120, "", (0, 0), "left", "bottom"),
    ],
    "stubs": [],
    "defaults": [
        (10, 144, "ours", "", (0, 0), "center"),
        (2, 148, "magneto", "", (0, 0), "center"),
        (18, 66, "binchicken", "", (0, 0), "center"),
    ],
    "ceiling": (162, "", 24.0, "right", "bottom"),
    "single": (36, 56, "", "right"),
    "note": "",
}


def panel_key(ax, keys, *, loc="lower right"):
    """A small legend in the panel's corner, so no series needs an inline label.

    `keys` names what the panel draws, in the fixed order of the figure: MetaWrap2, MAGNETO,
    Bin Chicken, the random control, and the two fixed ends that belong to no method.
    """
    from matplotlib.lines import Line2D

    spec = {
        "ours": ("MetaWrap2 2.1.6", BLUE, "o", BLUE, "-"),
        "ours_default": ("MetaWrap2 2.1.6, shipped default", BLUE, "o", BLUE, "-"),
        "ours_variant": ("MetaWrap2, other configuration", BLUE, "o", "none", "none"),
        "magneto": ("MAGNETO", OTHER, "s", OTHER, "-"),
        "binchicken": ("Bin Chicken", OTHER, "P", OTHER_LIGHT, (0, (3.2, 2.0))),
        "random": ("random partition", GREY, "o", "none", "-"),
        "pooled": ("all samples pooled", GREY, "s", BAND, "none"),
        "single": ("one per sample", GREY, "^", BAND, "none"),
        "donor": ("metadata partition, by donor", GREY, "D", "#ffffff", "none"),
        "default": ("ringed: that tool's own default", INK, "o", "none", "none"),
    }
    handles = []
    for k in keys:
        label, edge, marker, fill, ls = spec[k]
        handles.append(
            Line2D(
                [],
                [],
                color=edge,
                lw=0.9 if ls != "none" else 0.0,
                ls=ls,
                marker=marker,
                mfc=fill,
                mec=edge,
                mew=0.8,
                ms=3.8,
                label=label,
            )
        )
    leg = ax.legend(
        handles=handles,
        loc=loc,
        fontsize=4.9,
        frameon=True,
        framealpha=0.94,
        borderpad=0.34,
        labelspacing=0.26,
        handlelength=1.5,
        handletextpad=0.42,
        borderaxespad=0.3,
    )
    leg.get_frame().set_linewidth(0.4)
    leg.get_frame().set_edgecolor(GRID)
    leg.set_zorder(8)


# ---- Panels a and b, how the grouping is decided -------------------------------------------
# a is a schematic and carries no measurement: it is the mechanism the whole feature rests on.
# b is measured: the fraction of a cohort's rare organisms that appear in three or more samples at
# t_low = 5 and t_pool = 10, against the shipped threshold of 0.05. The outcome column is the
# matched-group-count gain of the union search over linkage at the same group count: +19 clean MAGs
# on the gut cohort, +14 and +36 on the water cohort at its two group counts, and -30 distinct
# genomes on CAMI3 toy, which is the cohort below the threshold.
# Three CAMI2 cohorts are excluded from this benchmark by a different screen, having almost nothing
# rescuable to measure (1 of 268 genomes on gastrointestinal, 5 of 799 on oral, 0 of 610 on skin),
# so they are not drawn here and the threshold is not claimed to predict their outcome.
T_LOW, T_POOL = 5.0, 10.0
#: (label, per-sample coverage of one organism in each of three samples, pooled coverage)
RESCUE = ("one organism, three samples", [3.1, 2.6, 3.4], 9.1)
#: (cohort label, n samples, rare fraction in >=3 samples, what the search did)
REGIME = [
    ("designed cohort, 20", 0.4855, "search: the designed optimum is found"),
    ("50 gut metagenomes", 0.2222, "search: +19 clean MAGs"),
    ("36 water samples", 0.0815, "search: +14 and +36 clean MAGs"),
    ("CAMI3 toy, 20", 0.0337, "do not search: searching costs 30 genomes"),
]


def _box(ax, x, y, w, h, text, *, fill="#eef3fa", edge=None, fs=5.0, weight="normal"):
    from matplotlib.patches import FancyBboxPatch

    edge = edge or BLUE
    ax.add_patch(
        FancyBboxPatch(
            (x, y),
            w,
            h,
            boxstyle="round,pad=0.006,rounding_size=0.012",
            linewidth=0.7,
            edgecolor=edge,
            facecolor=fill,
            zorder=3,
        )
    )
    ax.text(
        x + w / 2.0,
        y + h / 2.0,
        text,
        ha="center",
        va="center",
        fontsize=fs,
        color=INK,
        linespacing=1.32,
        zorder=4,
        fontweight=weight,
    )


def _arrow(ax, x0, y0, x1, y1, *, text=None, tx=0.0, ty=0.0, colour=None):
    colour = colour or GREY
    ax.annotate(
        "",
        xy=(x1, y1),
        xytext=(x0, y0),
        arrowprops={
            "arrowstyle": "-|>",
            "color": colour,
            "lw": 0.7,
            "shrinkA": 1.0,
            "shrinkB": 1.0,
            "mutation_scale": 6,
        },
        zorder=3,
    )
    if text:
        ax.text(
            (x0 + x1) / 2.0 + tx,
            (y0 + y1) / 2.0 + ty,
            text,
            ha="center",
            va="center",
            fontsize=4.7,
            color=colour,
            linespacing=1.25,
            zorder=4,
            style="italic",
        )


def _curve(ax, x0, y0, x1, y1, *, rad=0.22, colour=None, text=None, tx=0.0, ty=0.0):
    from matplotlib.patches import FancyArrowPatch

    colour = colour or GREY
    ax.add_patch(
        FancyArrowPatch(
            (x0, y0),
            (x1, y1),
            arrowstyle="-|>",
            mutation_scale=7,
            lw=0.8,
            color=colour,
            shrinkA=2.0,
            shrinkB=2.0,
            connectionstyle="arc3,rad=%.3f" % rad,
            zorder=5,
        )
    )
    if text:
        ax.text(
            (x0 + x1) / 2.0 + tx,
            (y0 + y1) / 2.0 + ty,
            text,
            fontsize=4.8,
            color=colour,
            ha="center",
            va="center",
            style="italic",
            zorder=6,
        )


def _chip(ax, x, y, w, h, *, fill, edge, lines=0):
    from matplotlib.patches import FancyBboxPatch

    ax.add_patch(
        FancyBboxPatch(
            (x, y),
            w,
            h,
            boxstyle="round,pad=0.002,rounding_size=0.006",
            lw=0.5,
            edgecolor=edge,
            facecolor=fill,
            zorder=3,
        )
    )
    for i in range(lines):
        yy = y + h * (i + 1) / (lines + 1.0)
        ax.plot([x + w * 0.16, x + w * 0.84], [yy, yy], color=edge, lw=0.35, alpha=0.8, zorder=4)


def panel_flow(ax):
    """What the grouper does, left to right. Schematic: no value in this panel is measured."""
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.text(
        0.0,
        1.03,
        "How the co-assembly groups are chosen",
        fontsize=6.8,
        fontweight="bold",
        color=INK,
        ha="left",
        va="bottom",
    )
    ax.text(
        0.0,
        0.985,
        "one sketching pass over the reads, a test, then a partition. No assembly "
        "runs until the groups are fixed.",
        fontsize=5.6,
        color=NOTE,
        ha="left",
        va="bottom",
    )

    def stage(x, n, title):
        ax.text(
            x,
            0.905,
            "%d  %s" % (n, title),
            fontsize=5.4,
            color=INK,
            ha="left",
            va="top",
            fontweight="bold",
        )

    # 1. the cohort.
    stage(0.0, 1, "sketch each sample")
    for i in range(5):
        _chip(ax, 0.008, 0.66 - i * 0.125, 0.082, 0.098, fill="#ffffff", edge=GREY, lines=3)
    ax.text(0.049, 0.035, "n samples of reads", fontsize=5.0, color=NOTE, ha="center", va="bottom")
    _curve(
        ax, 0.098, 0.46, 0.165, 0.46, rad=-0.30, colour=BLUE, text="k = 21\nscale 1000", ty=0.125
    )

    # 2. the depth table, with both axes named and ticked.
    stage(0.165, 2, "one table of depths")
    shades = [
        [2, 0, 1, 0, 3, 1, 0, 2],
        [0, 1, 2, 0, 2, 0, 1, 1],
        [1, 0, 0, 2, 1, 2, 0, 0],
        [0, 2, 1, 0, 3, 0, 2, 1],
        [2, 1, 0, 1, 2, 1, 0, 0],
    ]
    palette = ["#f2f4f7", "#cfd9e6", "#9db5d2", "#5d86b8"]
    x0, y0, cw, ch = 0.196, 0.655, 0.0185, 0.069
    for r, row in enumerate(shades):
        for c, v in enumerate(row):
            ax.add_patch(
                plt.Rectangle(
                    (x0 + c * cw, y0 - r * ch),
                    cw * 0.88,
                    ch * 0.86,
                    facecolor=palette[v],
                    edgecolor="none",
                    zorder=3,
                )
            )
    for c in range(8):
        ax.add_patch(
            plt.Rectangle(
                (x0 + c * cw, y0 - 5 * ch - 0.026),
                cw * 0.88,
                ch * 0.86,
                facecolor=BLUE,
                edgecolor="none",
                alpha=0.85,
                zorder=3,
            )
        )
    ax.plot([x0 - 0.006, x0 - 0.006], [y0 - 4 * ch, y0 + ch * 0.86], color=GREY, lw=0.5)
    ax.plot([x0, x0 + 8 * cw], [y0 + ch * 0.86 + 0.012] * 2, color=GREY, lw=0.5)
    ax.text(
        x0 + 4 * cw,
        y0 + ch * 0.86 + 0.026,
        "k-mer hashes, 1 to ~10^6",
        fontsize=4.7,
        color=NOTE,
        ha="center",
        va="bottom",
    )
    ax.text(
        x0 - 0.013,
        y0 - 1.8 * ch,
        "samples, 1 to n",
        fontsize=4.7,
        color=NOTE,
        ha="center",
        va="center",
        rotation=90,
    )
    ax.text(
        x0 + 8 * cw + 0.005,
        y0 - 5 * ch - 0.026 + ch * 0.43,
        "all samples\npooled",
        fontsize=4.7,
        color=BLUE,
        ha="left",
        va="center",
        linespacing=1.25,
    )
    ax.text(
        x0 + 4 * cw, 0.10, "darker = deeper", fontsize=5.0, color=NOTE, ha="center", va="bottom"
    )
    _curve(ax, 0.356, 0.46, 0.418, 0.46, rad=-0.30, colour=BLUE, text="one\nstatistic", ty=0.125)

    # 3. the test.
    stage(0.418, 3, "is pooling worth it?")
    ax.add_patch(
        plt.Rectangle(
            (0.424, 0.455), 0.145, 0.05, facecolor="#f2f4f7", edgecolor=GREY, lw=0.4, zorder=3
        )
    )
    ax.add_patch(
        plt.Rectangle(
            (0.424, 0.455), 0.145 * 0.46, 0.05, facecolor=OTHER, edgecolor="none", zorder=4
        )
    )
    ax.plot([0.424 + 0.145 * 0.10] * 2, [0.441, 0.519], color=INK, lw=0.8, zorder=5)
    ax.text(0.424 + 0.145 * 0.10, 0.531, "5%", fontsize=4.8, color=INK, ha="center", va="bottom")
    ax.text(
        0.424,
        0.425,
        "content too thin to assemble\nin any one sample, but\nshared by three " "or more",
        fontsize=4.8,
        color=NOTE,
        ha="left",
        va="top",
        linespacing=1.35,
    )
    ax.text(
        0.424,
        0.70,
        "over 5%: pooling can recover\ngenomes that no single\nsample can",
        fontsize=4.9,
        color=INK,
        ha="left",
        va="top",
        linespacing=1.35,
    )
    ax.text(
        0.424,
        0.22,
        "under 5%: there is nothing\nto recover, and searching\nloses genomes",
        fontsize=4.9,
        color=OTHER,
        ha="left",
        va="top",
        linespacing=1.35,
    )
    _curve(ax, 0.575, 0.50, 0.655, 0.735, rad=-0.22, colour=BLUE, text="over", tx=-0.016, ty=0.055)
    _curve(
        ax, 0.575, 0.46, 0.655, 0.235, rad=0.22, colour=OTHER, text="under", tx=-0.018, ty=-0.055
    )

    # 4. the two ways a partition is produced, each drawn as what it does.
    stage(0.655, 4, "choose the partition")
    ax.text(
        0.655,
        0.855,
        "over 5%: score candidate partitions, keep the best",
        fontsize=4.8,
        color=INK,
        ha="left",
        va="top",
    )
    for row, (cy, score, keep) in enumerate(((0.715, 0.92, True), (0.600, 0.61, False))):
        groups = ((3, 2), (1, 4))[row]
        gx = 0.662
        for members in groups:
            ax.add_patch(
                plt.Rectangle(
                    (gx, cy),
                    0.012 + members * 0.0205,
                    0.072,
                    facecolor="#eef3fa" if keep else "#f3f4f6",
                    edgecolor=BLUE if keep else GREY,
                    lw=0.6,
                    zorder=2,
                )
            )
            for m in range(members):
                _chip(
                    ax,
                    gx + 0.006 + m * 0.0205,
                    cy + 0.009,
                    0.0155,
                    0.054,
                    fill="#ffffff",
                    edge=GREY,
                    lines=2,
                )
            gx += 0.022 + members * 0.0205
        bx = 0.845
        ax.add_patch(
            plt.Rectangle(
                (bx, cy + 0.020),
                0.095 * score,
                0.030,
                facecolor=BLUE if keep else NAC,
                edgecolor="none",
                zorder=3,
            )
        )
        ax.add_patch(
            plt.Rectangle(
                (bx, cy + 0.020), 0.095, 0.030, facecolor="none", edgecolor=GREY, lw=0.4, zorder=3
            )
        )
        ax.text(
            bx + 0.100,
            cy + 0.035,
            "kept" if keep else "",
            fontsize=4.8,
            color=BLUE,
            ha="left",
            va="center",
            fontweight="bold",
        )
    ax.text(
        0.845,
        0.690,
        "k-mers only a group can assemble",
        fontsize=4.6,
        color=NOTE,
        ha="left",
        va="top",
    )
    ax.text(
        0.655,
        0.560,
        "annealing and hill climbing, under a cap on group size",
        fontsize=4.6,
        color=NOTE,
        ha="left",
        va="top",
        style="italic",
    )

    ax.text(
        0.655,
        0.405,
        "under 5%: cut a balanced linkage tree at the knee",
        fontsize=4.8,
        color=OTHER,
        ha="left",
        va="top",
    )
    # A small dendrogram with the cut drawn across it.
    leaves = [0.672 + i * 0.0265 for i in range(6)]
    for lx in leaves:
        ax.plot([lx, lx], [0.185, 0.245], color=GREY, lw=0.6)
    for a, b, top in ((0, 1, 0.275), (2, 3, 0.275), (4, 5, 0.275)):
        ax.plot(
            [leaves[a], leaves[a], leaves[b], leaves[b]],
            [0.245, top, top, 0.245],
            color=GREY,
            lw=0.6,
        )
    ax.plot(
        [
            (leaves[0] + leaves[1]) / 2,
            (leaves[0] + leaves[1]) / 2,
            (leaves[2] + leaves[3]) / 2,
            (leaves[2] + leaves[3]) / 2,
        ],
        [0.275, 0.325, 0.325, 0.275],
        color=GREY,
        lw=0.6,
    )
    ax.plot(
        [
            (leaves[0] + leaves[3]) / 2,
            (leaves[0] + leaves[3]) / 2,
            (leaves[4] + leaves[5]) / 2,
            (leaves[4] + leaves[5]) / 2,
        ],
        [0.325, 0.360, 0.360, 0.275],
        color=GREY,
        lw=0.6,
    )
    ax.plot([0.660, 0.838], [0.300, 0.300], color=OTHER, lw=0.8, ls=(0, (2.6, 1.8)), zorder=5)
    ax.text(0.842, 0.300, "cut here", fontsize=4.7, color=OTHER, ha="left", va="center")
    ax.text(
        0.655,
        0.165,
        "the groups it gets are the branches below the cut",
        fontsize=4.6,
        color=NOTE,
        ha="left",
        va="top",
        style="italic",
    )

    _box(
        ax,
        0.655,
        0.020,
        0.300,
        0.075,
        "5  one co-assembly per group",
        fill="#eef3fa",
        edge=BLUE,
        weight="bold",
        fs=5.2,
    )


# ---- Panels d and e, quality against measured peak memory ------------------------------------
# Every arm of the cohort with both a quality value and a peak memory value, as (arm, class, peak
# RSS GB, clean MAGs). Classes: "mw2" MetaWrap2, "magneto" MAGNETO, "bc" Bin Chicken, "random" the
# random control, "ref" a metadata partition, "end" the per-sample end, "pooled" the
# all-samples-pooled end.
#
# c, the gut cohort. Bin Chicken's five arms here are pale marks: 21 of the 50 samples are 44 bp
# and yielded zero SingleM marker windows each, so these arms substitute SingleM on per-sample
# assemblies and measure a read-length precondition rather than the tool. Two of them, 43 MAGs at
# 3.14 GB and 32 at 4.58 GB, sit below the smallest peak any MetaWrap2 arm reached here, and a
# third reaches 46 at 7.65 GB against MetaWrap2's 42 at 6.09 GB, a margin of 4 which is the
# run-to-run spread itself. That band is the one part of this panel where MetaWrap2 does not lead,
# and it is shaded as untested.
GUT50_ARMS = [
    ("single", "end", 1.80, 22),
    ("grid_random_k16", "random", 3.87, 22),
    ("binchicken_k5", "bc", 3.14, 43),
    ("grid_binchicken_asm_k16", "bc", 4.58, 32),
    ("random_k10_s3", "random", 5.01, 37),
    ("random_k10_s2", "random", 5.11, 31),
    ("random_k10_s1", "random", 5.18, 37),
    ("method_k10", "mw2", 6.09, 42),
    ("grid_random_k8", "random", 7.26, 36),
    ("grid_binchicken_asm_k8", "bc", 7.65, 46),
    ("jaccard_k10", "mw2", 8.41, 63),
    ("grid_magneto_k16", "magneto", 8.41, 60),
    ("metadata_donor", "ref", 8.41, 60),
    ("magneto_silhouette", "magneto", 8.42, 58),
    ("magneto_k10", "magneto", 8.46, 57),
    ("ward_cosine_k10", "mw2", 8.47, 67),
    ("random_k5_s3", "random", 8.75, 50),
    ("random_k5_s2", "random", 9.24, 52),
    ("random_k5_s1", "random", 9.62, 50),
    ("method_k5", "mw2", 10.54, 72),
    ("unionopt_greedy_k5", "mw2", 11.88, 73),
    ("grid_binchicken_asm_k4", "bc", 12.42, 52),
    ("grid_magneto_k8", "magneto", 12.56, 67),
    ("grid_random_k4", "random", 12.74, 43),
    # The shipped default's own automatic arm, the ringed point of panel b: 13 groups, 77 clean
    # MAGs at 14.54 GB. It was missing from this panel while panel b drew it, which left the
    # shipped default with no arm below 19.32 GB here and put the cheapest filled mark on an arm
    # of the earlier objective instead.
    ("mw2_default_autok", "mw2", 14.54, 77),
    ("grid_magneto_k4", "magneto", 14.71, 71),
    ("ward_cosine_k5", "mw2", 16.10, 70),
    ("magneto_k5", "magneto", 17.53, 73),
    ("grid_binchicken_asm_k2", "bc", 19.19, 70),
    ("anneal_k5", "mw2", 19.32, 89),
    ("random_k2_s2", "random", 20.86, 82),
    ("random_k2_s3", "random", 20.89, 71),
    ("method_k2", "mw2", 20.92, 78),
    ("random_k2_s1", "random", 21.11, 86),
    ("grid_random_k2", "random", 22.04, 83),
    ("mw2_default_k5", "mw2", 22.81, 89),
    ("grid_mw2_k16", "mw2", 23.84, 73),
    ("mw2_default_k18", "mw2", 24.31, 81),
    ("grid_mw2_k4", "mw2", 24.43, 81),
    ("grid_mw2_k8", "mw2", 24.43, 94),
    ("mw2_default_k10", "mw2", 24.45, 85),
    ("grid_mw2_k2", "mw2", 24.47, 86),
    ("magneto_k2", "magneto", 28.10, 82),
    ("ward_cosine_k2", "mw2", 29.77, 82),
    ("mw2_default_k2", "mw2", 32.49, 86),
]
# The one-assembly-per-sample end has no peak memory of its own in the per-arm table and takes the
# 1.80 GB measured for it per cohort. The all-pooled arm has 91 MAGs and no cost measurement, so
# this cohort's quality ceiling is drawn as a rule and not a point.
GUT50_FLOOR = 6.09  # GB, the smallest peak memory of any MetaWrap2 arm here.
# The pairings annotated in c.
GUT50_PAIRS = []

# d, the water cohort. Bin Chicken is a fair measurement on this cohort, its read length being
# within SingleM's regime, so its arms are filled marks here.
WATER36_ARMS = [
    ("single", "end", 7.86, 56),
    ("mw2_default_cap2", "mw2", 11.68, 71),
    ("grid_random_k16", "random", 11.98, 45),
    ("binchicken_n2", "bc", 12.53, 66),
    ("grid_random_k8", "random", 16.06, 62),
    ("random_k7_s1", "random", 17.01, 76),
    ("random_k7_s3", "random", 17.85, 70),
    ("random_k7_s2", "random", 18.61, 70),
    ("mw2_default_cap4", "mw2", 19.23, 86),
    ("binchicken_n4_full", "bc", 19.38, 75),
    ("binchicken_n4", "bc", 19.40, 77),
    ("grid_binchicken_k8", "bc", 19.40, 77),
    ("grid_magneto_k16", "magneto", 22.53, 97),
    ("grid_random_k4", "random", 23.90, 94),
    ("random_k4_s1", "random", 24.18, 110),
    ("random_k4_s3", "random", 24.67, 103),
    ("autok_cap20", "mw2", 25.34, 106),
    ("ward_cosine_k7", "mw2", 25.72, 84),
    ("unionopt_cosine_k7", "mw2", 26.43, 134),
    ("anneal_cosine_k7", "mw2", 27.04, 127),
    ("random_k4_s2", "random", 27.86, 106),
    ("unionopt_jaccard_k7", "mw2", 29.06, 132),
    ("grid_binchicken_k4", "bc", 29.82, 128),
    ("ward_jaccard_k7", "mw2", 30.60, 111),
    ("magneto_bc_k7", "magneto", 30.81, 118),
    ("grid_magneto_k8", "magneto", 30.81, 110),
    ("magneto_k4", "magneto", 32.26, 123),
    ("magneto_k7", "magneto", 32.26, 104),
    ("anneal_jaccard_k7", "mw2", 32.42, 129),
    ("unionopt_jaccard_k4", "mw2", 34.40, 132),
    ("ward_jaccard_k4", "mw2", 34.40, 135),
    ("anneal_jaccard_k4", "mw2", 36.95, 133),
    ("ward_cosine_k4", "mw2", 37.62, 113),
    ("random_k2_s2", "random", 38.85, 131),
    ("grid_random_k2", "random", 39.16, 137),
    ("random_k2_s1", "random", 40.28, 135),
    ("anneal_cosine_k4", "mw2", 42.19, 141),
    ("unionopt_cosine_k4", "mw2", 42.21, 144),
    ("magneto_bc_k4", "magneto", 43.93, 137),
    ("grid_binchicken_k2", "bc", 46.20, 120),
    ("mw2_default_k7", "mw2", 47.29, 147),
    ("anneal_cosine_k2", "mw2", 47.45, 150),
    ("mw2_default_k4", "mw2", 47.47, 149),
    ("grid_mw2_k8", "mw2", 49.93, 140),
    ("magneto_silhouette", "magneto", 50.28, 147),
    ("magneto_bc_silhouette", "magneto", 51.33, 148),
    ("grid_mw2_k16", "mw2", 54.08, 138),
    ("autok", "mw2", 54.12, 144),
    ("mw2_default_k12", "mw2", 54.12, 143),
    ("coassembly_all", "pooled", 73.08, 162),
]
# MetaWrap2's 16-group arm is 138 MAGs at 54.08 GB, its most expensive arm on this cohort. It does
# not change the MetaWrap2 step, 138 being below the 150 the step already holds from 47.45 GB, and
# it does not close the band between 22.5 and 25.3 GB in which MAGNETO's own 16-group arm leads.
# Every point of that band is measured: in it a coarser partition is the cheaper way to buy a MAG.
#
# Why MetaWrap2 trails below about 25 GB on this cohort, which is what the note on MAGNETO's point
# in that band records: every MetaWrap2 arm under 25.34 GB here is a memory-capped arm, at 11.68,
# 19.23 and 25.34 GB, a ceiling on the size of a group rather than the shipped grouper run freely,
# while every uncapped MetaWrap2 arm costs 25.3 GB or more. So below that budget the panel compares
# a capped MetaWrap2 configuration against uncapped arms of the other methods and of the control,
# and the capped arms lose: MAGNETO's 16-group arm by 11, and four random partitions at 4 and 7
# groups by 5 to 24. That is a measurement of what a memory ceiling costs and not of which
# grouping is better. The points are drawn because the panel's axis is the measured peak and those
# are their measured peaks.
# Two Bin Chicken arms are separate runs of the same group size with different CPU-hours and
# different bin counts, 229.59 h over 645 bins and 235.44 h over 664 bins, that both reach 77 clean
# MAGs at a peak of 19.40 GB, so their two marks coincide.
WATER36_PAIRS = []

# ---- Panels f and g, what deciding the groups costs, per cohort -------------------------------
# The grouping step alone: sketching or profiling the reads and choosing the partition, with no
# assembly, no binning and no scoring in it. A random partition costs nothing to decide and is not
# a row. Every cell of both panels is one execution measured three ways, its anonymous memory, its
# `/usr/bin/time -v` MaxRSS and its cgroup `memory.peak` beside its own CPU and wall clock, so no
# cell pairs a CPU figure from one run with a memory figure from another. Pairing two runs that way
# is what put two cells of these panels wrong.
#
# Memory is the maximum anonymous memory charged to the whole process tree, sampled every 0.5 s from
# cgroup v2 `memory.stat`. Two instruments were tried first and neither is usable here.
# `/usr/bin/time -v` MaxRSS is cache-free but counts only reaped children, and simka forks
# `simkaCount` and `simkaMerge`, so it reads 41 to 57 times low on that tool. cgroup `memory.peak`
# spans the tree but charges the kernel's page cache of whatever was read, and is not reproducible:
# the identical simka command gave 37.18 GB on one cohort and 102.04 on another against working sets
# of 13.50 and 13.64, and one `group_samples` command run twice eight minutes apart gave 49.70 GB
# cold and 1.02 GB warm while `time -v` gave 0.898 and 0.895. Anonymous memory excludes cache and
# spans the tree, which is what these three tools need; none of them mmaps its working set.
#
# Each value below is one execution measured three ways:
#
#   gut cohort      MetaWrap2 0.803 anon / 0.894 time -v   MAGNETO 13.500  Bin Chicken 59.506
#   water cohort    MetaWrap2 2.247 anon / 2.207 time -v   MAGNETO 13.635  Bin Chicken 41.618
#   designed cohort MetaWrap2 0.667 anon / 0.937 time -v   MAGNETO 19.005  not run
#
# MetaWrap2 takes max(anon, `time -v`) because 0.5 s sampling can undershoot a brief spike and
# `time -v` is the tighter bound on a tool that forks no long-lived helper. That choice makes the
# MetaWrap2 margin smaller.
#
# Moving off `memory.peak` changed the two competitors in opposite directions. MAGNETO falls by
# 2.75x and 7.48x, because most of its earlier figure was cache. Bin Chicken rises by 11 to 18x,
# because its anonymous memory is within 1 to 5% of its cgroup peak and the `time -v` values of
# 3.2 and 5.2 GB missed almost all of it. Bin Chicken is therefore the most memory-hungry of the
# three on both cohorts, 4.4x over MAGNETO on the gut cohort and 3.1x on the water cohort, which
# is the other way round from what the earlier instrument showed.
#
# The margin this figure claims is 6.1x to 20.3x over MAGNETO and 18.5x to 66.6x over Bin Chicken
# in memory, and 4.6x to 5.1x over MAGNETO and 9.0x to 10.8x over Bin Chicken in CPU. The 108x
# margin this figure once carried was built from two instruments.
#
# The designed 20-sample cohort carries a memory comparison now, 0.94 GB here against simka's
# 19.00, which is the largest memory margin of the three cohorts and the smallest CPU one. The
# 108.59 GB that cohort once carried for simka was a `memory.peak` reading, and the same command
# re-run gave 202.03 GB on that instrument, so no cell of these panels is taken from it. Anonymous
# memory puts simka's working set at 13.5 to 19.5 GB across every cohort, flat in the cohort, which
# is what a distance step over sketches should be.
#
# Each cell is the k = 2 execution of its cohort, so the panels no longer carry how the decision
# cost depends on the group count. It barely does, and docs/benchmarks.md has the k series.
#
# Bin Chicken's value on each cohort is that cohort's first run, the one that profiles its own
# samples, because profiling is paid once and a further group count then costs seconds. On the water
# cohort every later run reuses the first run's SingleM output. Cost does not track sample count
# here, 7.75 CPU-hours over 36 samples against 5.00 over 50. Three earlier figures for this tool
# are not used: 5.38 and 8.16 CPU-hours from runs that carry no anonymous-memory reading, and
# 5.29, which matches no table.
#
# Bin Chicken's 273 GB uncapped run is not drawn. That series is monotone by `time -v`, 3.21 GB at
# n=2, 3.35 at n=4 and 273.47 at n=7, and the runs that look like a collapse at larger n differ by
# two flags, `--max-coassembly-size 100` and a different thread count; with that cap memory stays
# under 0.65 GB from n=5 to n=18. So 273 GB is the cost of an uncapped candidate search, C(36,7)
# being about 8.3 M groups, and not this cohort's decision cost.
#
# (row label, CPU-hours or (lo, hi), peak memory GB or (lo, hi), class)
DECISION_GUT = [
    ("MetaWrap2 2.1.8", 0.4638, 0.894, "mw2"),
    ("MAGNETO 1.3", 2.1547, 13.50, "magneto"),
    ("Bin Chicken 0.12.6", 4.9985, 59.51, "bc"),
]
DECISION_WATER = [
    ("MetaWrap2 2.1.8", 0.8658, 2.247, "mw2"),
    ("MAGNETO 1.3", 4.4263, 13.64, "magneto"),
    ("Bin Chicken 0.12.6", 7.7510, 41.62, "bc"),
]
DECISION_SIM20 = (
    "designed cohort: 0.83 CPU-h and 0.94 GB here against MAGNETO's 2.58 and "
    "19.00 GB, a margin of 20.3x in memory and 3.1x in CPU; Bin Chicken was not "
    "run on that cohort and has no cell there"
)

# ---------------------------------------------------------------------------------------------
# Style. Colour convention, as in figure_3.py: MetaWrap2 blue, every other software brown. Arms
# that are not software keep their own marks, a random partition and a fixed end in grey; the
# run-to-run spread is the band shade.
# ---------------------------------------------------------------------------------------------
BLUE, BLUE_LIGHT = "#2b6cb0", "#90cdf4"
OTHER, OTHER_LIGHT = "#8a7a66", "#e4ddd3"
GREY, GREY_LIGHT = "#4a5568", "#cbd5e0"
INK, NOTE, GRID = "#1a202c", "#4a5568", "#e2e8f0"
BAND = "#dde6f2"
NAC = "#a0aec0"  # a measurement that does not exist

# A MetaWrap2 arm is drawn filled when it is the shipped default ("mw2") and open when it is
# another configuration of this work ("mw2_var"), because the step is the best of either and the
# two are not the same claim. is_shipped_default below names which is which.
FILL = {
    "mw2": BLUE,
    "mw2_var": "none",
    "magneto": OTHER,
    "bc": OTHER_LIGHT,
    "ref": "#ffffff",
    "random": "none",
    "end": GREY_LIGHT,
    "pooled": BAND,
}
EDGE = {
    "mw2": BLUE,
    "mw2_var": BLUE,
    "magneto": OTHER,
    "bc": OTHER,
    "ref": GREY,
    "random": GREY,
    "end": GREY,
    "pooled": GREY,
}
MARK = {
    "mw2": "o",
    "mw2_var": "o",
    "magneto": "s",
    "bc": "P",
    "random": "o",
    "ref": "D",
    "end": "^",
    "pooled": "s",
}
MSIZE = {
    "mw2": 3.8,
    "mw2_var": 3.8,
    "magneto": 3.8,
    "bc": 4.4,
    "random": 3.4,
    "ref": 3.6,
    "end": 4.6,
    "pooled": 4.6,
}
SERIES = {
    "ours": (BLUE, "o", 4.2),
    "magneto": (OTHER, "s", 4.0),
    "random": (GREY, "o", 3.6),
    "binchicken": (OTHER, "P", 5.0),
}
SERIES_NAME = {"ours": "MetaWrap2", "magneto": "MAGNETO", "binchicken": "Bin Chicken"}
SERIES_FILL = {"ours": BLUE, "magneto": OTHER, "random": "none", "binchicken": OTHER_LIGHT}

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 7,
        "axes.titlesize": 6.8,
        "axes.labelsize": 6.6,
        "xtick.labelsize": 6.0,
        "ytick.labelsize": 6.0,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.2,
        "ytick.major.size": 2.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
    }
)

# ---------------------------------------------------------------------------------------------
# Layout. 7.09 in wide is 180 mm. Positions are given in inches from the top left corner and
# converted once, so a row can be moved without recomputing every fraction. No strip is reserved
# for a key.
# ---------------------------------------------------------------------------------------------
FIG_W, FIG_H = 7.09, 9.38
COL = {"left": (0.66, 3.34), "right": (4.26, 6.94), "flow": (0.42, 6.94)}
ROW = {
    "method": (0.42, 2.46),
    "matched_k": (3.04, 4.62),
    "memory": (5.38, 6.96),
    "cost": (7.74, 9.04),
}


def axes_at(fig, x0, x1, top, bottom):
    """An axes placed in inches from the top left corner of the page."""
    return fig.add_axes(
        [x0 / FIG_W, 1.0 - bottom / FIG_H, (x1 - x0) / FIG_W, (bottom - top) / FIG_H]
    )


def titles(ax, title, tag):
    """A short bold title naming what the panel shows, and the panel's own takeaway under it."""
    ax.set_title(title, loc="left", pad=8.5, fontsize=6.8, fontweight="bold")
    ax.text(
        0.0, 1.015, tag, transform=ax.transAxes, fontsize=5.8, color=NOTE, ha="left", va="bottom"
    )


def ceiling_rule(ax, spec, *, at_one=False):
    """The cohort's quality ceiling, all of its samples pooled into one assembly.

    Drawn as a rule across the panel, because it is the level every grouping is trying to reach,
    and in the matched-group-count panels also as a point at one group, which is its group count.
    One group admits one partition, so the point belongs to no method's series and carries the
    shared mark rather than a series colour.
    """
    value, label, xpos, ha, va = spec
    ax.axhline(value, color=GREY, lw=0.7, ls=(0, (3, 2.4)), zorder=2)
    ax.annotate(
        label,
        xy=(xpos, value),
        xytext=(0, 2 if va == "bottom" else -2),
        textcoords="offset points",
        fontsize=5.2,
        color=GREY,
        ha=ha,
        va=va,
    )
    if at_one:
        ax.plot([1], [value], "s", mfc=BAND, mec=GREY, mew=0.8, ms=4.6, ls="none", zorder=5)


def single_end(ax, spec):
    """One assembly per sample: the other end of the axis and the worst case of the cohort.

    Like the pooled end it is one partition that every method coincides at, so it carries the
    shared mark and every series line runs into it.
    """
    k, value, label, side = spec
    ax.plot([k], [value], "^", mfc=BAND, mec=GREY, mew=0.8, ms=5.0, ls="none", zorder=5)
    dx = 7 if side == "left" else -7
    ax.annotate(
        label,
        xy=(k, value),
        xytext=(dx, 0),
        textcoords="offset points",
        fontsize=5.0,
        color=GREY,
        ha=side,
        va="center",
        linespacing=1.25,
        zorder=6,
    )


# ---------------------------------------------------------------------------------------------
# Panels a and b, matched group count. One point per arm that returned the group count it was
# asked for, the run-to-run spread drawn as a band around the MetaWrap2 series so that a margin
# inside it reads as a tie.
# ---------------------------------------------------------------------------------------------
def panel_matched_k(
    ax,
    data,
    *,
    title,
    tag,
    ylim,
    yticks,
    xhi=26.0,
    xticks=(1, 2, 4, 8, 16),
    unmatched_from=None,
    unmatched_to=None,
):
    # x = 1 is a group count like any
    # other and the pooled arm is drawn there, so the axis has to reach it.
    xlo = 0.82
    ax.set_xscale("log")
    ax.set_xlim(xlo, xhi)
    ax.set_ylim(*ylim)
    ours = data["ours"]
    pooled = data["ceiling"][0]
    # One group admits one partition, so at x = 1 every method is the same co-assembly and the
    # same count. Each series therefore starts from that shared point, drawn once in the shared
    # mark rather than three times in three colours, and the band carries over with it.
    single_k, single_v = data["single"][0], data["single"][1]
    band_x = [1] + [p[0] for p in ours] + [single_k]
    band_y = [pooled] + [p[1] for p in ours] + [single_v]
    ax.fill_between(
        band_x,
        [v - NOISE_FLOOR for v in band_y],
        [v + NOISE_FLOOR for v in band_y],
        color=BAND,
        lw=0,
        zorder=1,
    )
    if unmatched_from is not None:
        # Every arm is drawn at the group count it returned, so equal x is the whole of what makes
        # two points comparable. Past this line only unmatched arms exist: no series here was
        # asked for a count above 16, so a marker in the shaded band is one tool's own choice of
        # grouping and not a cell another tool also ran.
        ax.axvspan(unmatched_from, unmatched_to or xhi, color="#f4f4f6", lw=0, zorder=0)
        ax.annotate(
            "only counts no\nother arm ran",
            xy=(unmatched_from * 1.05, ylim[1]),
            xytext=(2, -3),
            textcoords="offset points",
            fontsize=4.6,
            color=NAC,
            ha="left",
            va="top",
            style="italic",
            linespacing=1.3,
            zorder=2,
        )
    ceiling_rule(ax, data["ceiling"], at_one=True)
    single_end(ax, data["single"])
    for key in ("ours", "magneto", "random"):
        points = data[key]
        if not points:
            continue
        colour, marker, size = SERIES[key]
        ax.plot(
            [1] + [p[0] for p in points] + [single_k],
            [pooled] + [p[1] for p in points] + [single_v],
            "-",
            color=colour,
            lw=1.0,
            alpha=0.9,
            zorder=3,
        )
        ax.plot(
            [p[0] for p in points],
            [p[1] for p in points],
            marker,
            mfc=SERIES_FILL[key],
            mec=colour,
            mew=0.8,
            ms=size,
            ls="none",
            zorder=5,
        )
    bc = sorted(data["binchicken"], key=lambda r: r[0])
    if bc:
        ax.plot(
            [1] + [r[0] for r in bc] + [single_k],
            [pooled] + [r[1] for r in bc] + [single_v],
            color=OTHER,
            lw=0.9,
            ls=(0, (3.2, 2.0)),
            alpha=0.9,
            zorder=2,
        )
    for k, v, text, (dx, dy), ha, va in data["binchicken"]:
        ax.plot(
            [k],
            [v],
            SERIES["binchicken"][1],
            mfc=SERIES_FILL["binchicken"],
            mec=OTHER,
            mew=0.8,
            ms=SERIES["binchicken"][2],
            ls="none",
            zorder=5,
        )
        ax.annotate(
            text,
            xy=(k, v),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=5.1,
            color=OTHER,
            ha=ha,
            va=va,
            zorder=6,
        )
    for key in ("ours", "magneto", "random"):
        for k, v, text, (dx, dy), ha, va in data[key]:
            if not text:
                continue
            # A label set well away from its own marker, because the series are too close
            # together to label in place, carries a thin leader in its own series colour so the
            # mapping from number to marker cannot be guessed wrong.
            leader = (
                {
                    "arrowstyle": "-",
                    "color": SERIES[key][0],
                    "lw": 0.4,
                    "shrinkA": 1.0,
                    "shrinkB": 2.5,
                }
                if abs(dy) >= 12
                else None
            )
            ax.annotate(
                text,
                xy=(k, v),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=5.1,
                color=SERIES[key][0],
                ha=ha,
                va=va,
                zorder=6,
                fontweight="bold" if "  " in text else "normal",
                arrowprops=leader,
            )
    # Each tool's own default, ringed and named. A default that is not one of the matched points
    # is drawn here as well, because it is what a user gets without choosing a group count.
    for k, v, key, text, (dx, dy), ha in data.get("defaults", []):
        colour, marker, size = SERIES[key]
        ax.plot(
            [k],
            [v],
            marker,
            mfc=SERIES_FILL[key],
            mec=colour,
            mew=0.8,
            ms=size,
            ls="none",
            zorder=5,
        )
        ax.plot([k], [v], "o", mfc="none", mec=colour, mew=0.9, ms=size + 4.2, ls="none", zorder=6)
        if text:
            ax.annotate(
                text,
                xy=(k, v),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=4.8,
                color=colour,
                ha=ha,
                va="center",
                linespacing=1.3,
                zorder=7,
                fontweight="bold",
            )
    for k, text, (dx, dy), ha, va in data["stubs"]:
        span = 0.11 * (ylim[1] - ylim[0])
        ax.plot([k, k], [0.0, span], color=NAC, lw=0.7, ls=(0, (1.6, 1.4)), zorder=3)
        ax.plot([k], [span], "_", color=NAC, ms=4.0, mew=0.7, zorder=3)
        ax.annotate(
            text,
            xy=(k, span),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=4.9,
            color=NAC,
            ha=ha,
            va=va,
            style="italic",
            linespacing=1.25,
        )
    ax.text(
        xlo * 1.06,
        0.022 * (ylim[1] - ylim[0]),
        data["note"],
        fontsize=4.7,
        color=NOTE,
        ha="left",
        va="bottom",
        style="italic",
        linespacing=1.3,
    )
    ax.set_xticks(list(xticks))
    ax.set_xticklabels([str(t) for t in xticks])
    ax.minorticks_off()
    ax.set_yticks(yticks)
    ax.set_xlabel("co-assembly groups, the number of assemblies run", labelpad=2)
    ax.set_ylabel(
        "dereplicated clean MAGs\n(>=70% complete, <=10% contaminated,\nGUNC pass)", labelpad=2
    )
    ax.grid(True, color=GRID, lw=0.4)
    ax.set_axisbelow(False)
    for item in ax.get_ygridlines() + ax.get_xgridlines():
        item.set_zorder(0)
    titles(ax, title, tag)


# ---------------------------------------------------------------------------------------------
# Panels c and d, quality against measured peak memory. Cost on its own axis, never divided into
# quality. Each tool's own step is the best it reaches at or below a budget.
# ---------------------------------------------------------------------------------------------
def step_of(points, cls):
    xs, ys, best = [], [], None
    for _arm, kind, gb, q in sorted(points, key=lambda p: p[2]):
        if kind != cls:
            continue
        best = q if best is None else max(best, q)
        xs.append(gb)
        ys.append(best)
    return xs, ys


#: The shipped grouper's own arms. Every other MetaWrap2 arm in the matched-memory panels is a
#: variant or an ablation of it, drawn open so that the panel does not read as the shipped default
#: reaching all of those points.
SHIPPED_DEFAULT_PREFIXES = ("mw2_default", "grid_mw2", "autok")
SHIPPED_DEFAULT_NAMED = {"anneal_k5", "anneal_cosine_k2"}


def is_shipped_default(arm):
    """True when *arm* is the shipped grouper rather than a variant or an ablation of it."""
    return arm in SHIPPED_DEFAULT_NAMED or arm.startswith(SHIPPED_DEFAULT_PREFIXES)


def draw_class(arm, cls):
    """The class a point is drawn in, which splits MetaWrap2's arms by whether they ship."""
    if cls == "mw2" and not is_shipped_default(arm):
        return "mw2_var"
    return cls


def panel_memory(
    ax,
    points,
    pairs,
    *,
    title,
    tag,
    ylim,
    yticks,
    xmax,
    xticks,
    ceiling,
    floor=None,
    step_labels=(),
    notes=(),
):
    ax.set_xlim(0, xmax)
    ax.set_ylim(*ylim)
    if floor is not None:
        ax.axvspan(0, floor, color="#f2f4f7", lw=0, zorder=0)
        ax.plot([floor, floor], list(ylim), color=NAC, lw=0.7, ls=(0, (1.6, 1.4)), zorder=1)
        ax.text(
            floor * 0.06,
            ylim[1] * 0.82,
            "no\nMetaWrap2\narm",
            fontsize=4.9,
            color=NAC,
            ha="left",
            va="top",
            linespacing=1.2,
        )
    ceiling_rule(ax, ceiling)
    for cls, colour in (("magneto", OTHER), ("mw2", BLUE)):
        xs, ys = step_of(points, cls)
        if xs:
            ax.step(
                list(xs) + [xmax],
                list(ys) + [ys[-1]],
                where="post",
                color=colour,
                lw=1.0,
                alpha=0.9,
                zorder=3,
            )
    for _arm, cls, gb, q in points:
        cls = draw_class(_arm, cls)
        ax.plot(
            [gb],
            [q],
            MARK[cls],
            mfc=FILL[cls],
            mec=EDGE[cls],
            mew=0.7,
            ms=MSIZE[cls],
            ls="none",
            zorder=5,
        )
    # A matched-memory pairing: the two points are joined by a plain rule, which works
    # whether they are far apart or almost on top of each other, and the margin is a note on a
    # leader to the middle of that rule.
    for (cx, cy), (ox, oy), text, (dx, dy) in pairs:
        ax.plot([cx, ox], [cy, oy], "-", color=INK, lw=0.7, zorder=6)
        ax.annotate(
            text,
            xy=((cx + ox) / 2.0, (cy + oy) / 2.0),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=5.1,
            color=INK,
            ha="center",
            va="center",
            linespacing=1.25,
            zorder=7,
            arrowprops={"arrowstyle": "-", "color": INK, "lw": 0.5, "shrinkA": 1.0, "shrinkB": 1.5},
        )
    for text, x, y, (dx, dy), colour, ha in step_labels:
        ax.annotate(
            text,
            xy=(x, y),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=5.1,
            color=colour,
            ha=ha,
            va="center",
            fontweight="bold",
            zorder=7,
        )
    # A note on one arm, on a leader, where the panel needs a sentence rather than a value.
    for text, x, y, (dx, dy), ha in notes:
        ax.annotate(
            text,
            xy=(x, y),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=5.0,
            color=NOTE,
            ha=ha,
            va="center",
            linespacing=1.25,
            zorder=7,
            arrowprops={
                "arrowstyle": "-",
                "color": NOTE,
                "lw": 0.5,
                "shrinkA": 1.0,
                "shrinkB": 3.0,
            },
        )
    ax.set_xticks(xticks)
    ax.set_yticks(yticks)
    ax.set_xlabel("peak memory of the largest co-assembly (GB)", labelpad=2)
    ax.set_ylabel(
        "dereplicated clean MAGs\n(>=70% complete, <=10% contaminated,\nGUNC pass)", labelpad=2
    )
    ax.grid(True, color=GRID, lw=0.4)
    ax.set_axisbelow(True)
    titles(ax, title, tag)


# ---------------------------------------------------------------------------------------------
# Panel e, the cost of the grouping decision itself
# ---------------------------------------------------------------------------------------------
def fits(ax, renderer, x0, x1, y, text, size, margin=5):
    t = ax.text(x1, y, text, ha="right", va="center", fontsize=size)
    width_px = t.get_window_extent(renderer).width
    seg_px = ax.transData.transform((x1, y))[0] - ax.transData.transform((x0, y))[0]
    t.remove()
    return width_px + margin <= seg_px


# (dark, light, filled). Every row of f and g is the same scope, one grouping step, so the open
# mark that means a partial scope in the cost panels of figure_2.py and figure_3.py has nothing to
# mark here and all three rows are filled. Bin Chicken was open until now with no meaning behind
# it.
ARM_CLASS = {
    "mw2": (BLUE, BLUE_LIGHT, True),
    "magneto": (OTHER, OTHER_LIGHT, True),
    "bc": (OTHER, OTHER_LIGHT, True),
}


#: The memory column, in axes fractions past the right spine: where it starts and how wide a bar
#: can get. A bar's length is the log of its value over MEM_SPAN_GB, so 1 GB and 100 GB differ by
#: two thirds of the column. The column is kept narrow enough that the longest value label of f
#: ends clear of g's row labels, which it ran into at 0.24.
MEM_X0, MEM_W = 1.03, 0.20
MEM_SPAN_GB = (0.3, 300.0)


def _mem_frac(gb):
    """Bar length for *gb* as a fraction of the column, on a logarithmic scale."""
    lo, hi = MEM_SPAN_GB
    gb = min(max(float(gb), lo), hi)
    return (math.log10(gb) - math.log10(lo)) / (math.log10(hi) - math.log10(lo))


def _decision_panel(ax, rows, *, title, note=None, mem_note="MetaWrap2 by time -v"):
    """What the grouping step cost on one cohort: CPU-hours drawn, peak memory as a column.

    One row per tool, a mark per measured run, and a labelled blank where the step was not timed
    on that cohort. The same marks as the cost panels of Figures 2 and 3.
    """
    ax.set_xscale("log")
    ax.set_xlim(0.33, 40)
    for y, (label, cpu, mem, cls) in enumerate(rows):
        dark, light, filled = ARM_CLASS[cls]
        if cpu is None:
            ax.annotate(
                "not timed on this cohort",
                xy=(0.37, y),
                xytext=(0, 0),
                textcoords="offset points",
                fontsize=4.8,
                color=NAC,
                ha="left",
                va="center",
                style="italic",
            )
        else:
            # A tuple is a range over the group counts this tool was asked for; a scalar is a
            # tool that chose its own k and has one run.
            vals = list(cpu) if isinstance(cpu, tuple) else [cpu]
            if len(vals) > 1:
                ax.plot(
                    [min(vals), max(vals)],
                    [y, y],
                    color=light,
                    lw=2.6,
                    solid_capstyle="round",
                    zorder=2,
                )
            for v in vals:
                if filled:
                    ax.scatter([v], [y], s=15, color=dark, zorder=4, lw=0)
                else:
                    ax.scatter(
                        [v], [y], s=15, facecolors="white", edgecolors=dark, lw=0.7, zorder=4
                    )
            text = "%.2f" % vals[0] if len(vals) == 1 else "%.2f-%.2f" % (min(vals), max(vals))
            ax.annotate(
                text,
                xy=(max(vals), y),
                xytext=(5, 0),
                textcoords="offset points",
                fontsize=5.0,
                color=dark,
                ha="left",
                va="center",
            )
        # Peak memory as a bar as well as a number. Two orders of magnitude separate the tools
        # here, 0.85 GB against 100, which a column of digits hides; the bar is drawn on a
        # logarithmic length, with the value beside it.
        if mem is None:
            ax.text(
                MEM_X0,
                y,
                "-",
                transform=ax.get_yaxis_transform(),
                fontsize=5.0,
                color=NAC,
                ha="left",
                va="center",
            )
        else:
            lo_gb, hi_gb = (mem, mem) if not isinstance(mem, tuple) else (min(mem), max(mem))
            width = MEM_W * _mem_frac(hi_gb)
            ax.barh(
                y,
                width,
                left=MEM_X0,
                height=0.42,
                color=light,
                edgecolor=dark,
                lw=0.4,
                transform=ax.get_yaxis_transform(),
                clip_on=False,
                zorder=3,
            )
            label = "%.2f" % lo_gb if lo_gb == hi_gb else "%.2f-%.2f" % (lo_gb, hi_gb)
            ax.text(
                MEM_X0 + width + 0.012,
                y,
                label,
                transform=ax.get_yaxis_transform(),
                fontsize=5.0,
                color=dark,
                ha="left",
                va="center",
                clip_on=False,
            )
    ax.text(
        MEM_X0,
        -0.95,
        "peak memory, GB",
        transform=ax.get_yaxis_transform(),
        fontsize=4.8,
        color=NOTE,
        ha="left",
        va="center",
    )
    # One instrument across the column, named on the figure: the running maximum of the anonymous
    # memory charged to the whole process tree, from cgroup `memory.stat`. MetaWrap2's rows take
    # the larger of that and their own `time -v`, which is the conservative choice on a tool that
    # forks no long-lived helper and makes its margin smaller.
    ax.text(
        MEM_X0,
        len(rows) + 0.45,
        mem_note,
        transform=ax.get_yaxis_transform(),
        fontsize=4.4,
        color=NAC,
        ha="left",
        va="center",
    )
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in rows], fontsize=5.2)
    ax.set_ylim(len(rows) + 0.75, -1.3)
    ax.set_xticks([0.5, 1, 2, 5, 10, 20])
    ax.set_xticklabels(["0.5", "1", "2", "5", "10", "20"])
    ax.minorticks_off()
    ax.set_xlabel("CPU-hours of the grouping step (log scale)", fontsize=5.8, labelpad=2)
    ax.tick_params(labelsize=5.2, length=2.0, pad=1.5)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(axis="x", color=GRID, lw=0.4, zorder=0)
    ax.set_axisbelow(True)
    ax.set_title(title, loc="left", fontsize=6.6, fontweight="bold", pad=7)
    if note:
        ax.annotate(
            note,
            xy=(0.0, 1.0),
            xycoords="axes fraction",
            xytext=(0, -2),
            textcoords="offset points",
            fontsize=4.6,
            color=NOTE,
            ha="left",
            va="top",
            annotation_clip=False,
        )


def panel_cost(ax, renderer=None):
    """The grouping decision on the gut cohort, the cohort of panel b."""
    _decision_panel(
        ax,
        DECISION_GUT,
        title="Deciding the groups: 50 gut metagenomes",
        mem_note="max anonymous memory",
    )
    # Two things the panel cannot carry in a mark. The designed cohort has no panel of its own, so
    # its comparison is stated here on the same instrument as the bars above, with the tool that
    # was never run on it named as having no cell. The second sentence says which Bin Chicken run
    # each cell above is, so that a reader does not take it for a run at every group count.
    ax.text(
        0.012,
        2.30,
        "designed 20-sample cohort, one execution each: 0.83 CPU-h and 0.94 GB here\n"
        "against MAGNETO's 2.58 and 19.00 GB. Bin Chicken was not run there and has no\n"
        "cell. Each Bin Chicken cell above is that cohort's first run, which profiles its\n"
        "samples; a further group count then costs seconds.",
        transform=ax.get_yaxis_transform(),
        fontsize=4.7,
        color=NOTE,
        ha="left",
        va="top",
        linespacing=1.45,
    )


def panel_runtime(ax):
    """The grouping decision on the water cohort, the cohort of panel c."""
    _decision_panel(
        ax,
        DECISION_WATER,
        title="Deciding the groups: 36 water samples",
        mem_note="max anonymous memory",
    )


def panel_letter(fig, ax, letter, dx=-0.056, dy=0.020):
    fig.text(
        ax.get_position().x0 + dx,
        ax.get_position().y1 + dy,
        letter,
        fontsize=9,
        fontweight="bold",
        ha="left",
        va="bottom",
    )


def main():
    out = Path(__file__).resolve().parent.parent.parent / "docs" / "figures"
    fig = plt.figure(figsize=(FIG_W, FIG_H))

    # The first row explains the method the rest of the figure measures: why pooling can rescue a
    # genome at all, and the one statistic that decides whether to search for a grouping.
    ax_m1 = axes_at(fig, *COL["flow"], *ROW["method"])
    panel_flow(ax_m1)

    ax_a = axes_at(fig, *COL["left"], *ROW["matched_k"])
    # The axis runs to 46 on this cohort so Bin Chicken's four runs can be drawn at the counts
    # they returned, 26 to 40, instead of being described in a note. Past 20 nothing else ran.
    panel_matched_k(
        ax_a,
        GUT50_MATCHED,
        title="50 gut metagenomes, matched group count",
        tag="",
        ylim=(0, 106),
        yticks=[0, 25, 50, 75, 100],
        xhi=62.0,
        xticks=(1, 2, 4, 8, 16, 32, 50),
    )

    panel_key(
        ax_a,
        ("ours", "magneto", "binchicken", "random", "pooled", "single", "default"),
        loc="lower left",
    )

    ax_b = axes_at(fig, *COL["right"], *ROW["matched_k"])
    panel_matched_k(
        ax_b,
        WATER36_MATCHED,
        title="36 water samples, matched group count",
        tag="",
        ylim=(0, 178),
        yticks=[0, 50, 100, 150],
        xhi=50.0,
        xticks=(1, 2, 4, 8, 16, 36),
    )

    panel_key(
        ax_b,
        ("ours", "magneto", "binchicken", "random", "pooled", "single", "default"),
        loc="lower left",
    )

    ax_c = axes_at(fig, *COL["left"], *ROW["memory"])
    panel_memory(
        ax_c,
        GUT50_ARMS,
        GUT50_PAIRS,
        title="50 gut metagenomes, matched memory",
        tag="",
        ylim=(0, 106),
        yticks=[0, 25, 50, 75, 100],
        xmax=36,
        xticks=[0, 10, 20, 30],
        ceiling=(91, "all 50 pooled, 91", 6.8, "left", "top"),
        floor=GUT50_FLOOR,
        # Bin Chicken is drawn here but carries no step, its arms on this cohort being
        # outside SingleM's read-length regime, so the label names the marks and says why.
        step_labels=(),
    )

    panel_key(
        ax_c,
        ("ours_default", "ours_variant", "magneto", "binchicken", "random", "donor", "single"),
        loc="lower right",
    )

    ax_d = axes_at(fig, *COL["right"], *ROW["memory"])
    panel_memory(
        ax_d,
        WATER36_ARMS,
        WATER36_PAIRS,
        title="36 water samples, matched memory",
        # Both halves of what this panel measures, because the sub-25 GB region shows
        # four control points above the MetaWrap2 step and the subtitle is read before
        # any note: without the second clause a reader can take the panel to show a
        # random partition beating MetaWrap2 at low memory, which it does not measure.
        tag="below 25.3 GB only memory-capped MetaWrap2 arms ran",
        ylim=(0, 178),
        yticks=[0, 50, 100, 150],
        xmax=78,
        xticks=[0, 20, 40, 60],
        ceiling=(162, "all 36 pooled, 162", 1.6, "left", "bottom"),
        step_labels=(),
        # The explanation of this band is in the legend; the subtitle carries the claim
        # and the panel carries only data and its key.
        notes=(),
    )

    panel_key(
        ax_d,
        ("ours_default", "ours_variant", "magneto", "binchicken", "random", "pooled", "single"),
        loc="lower right",
    )

    ax_e = axes_at(fig, 1.08, 3.02, *ROW["cost"])
    panel_cost(ax_e)
    ax_g = axes_at(fig, 4.30, 6.08, *ROW["cost"])
    panel_runtime(ax_g)

    panel_letter(fig, ax_m1, "a", dx=-0.030)
    for ax, letter in ((ax_a, "b"), (ax_b, "c"), (ax_c, "d"), (ax_d, "e")):
        panel_letter(fig, ax, letter)
    panel_letter(fig, ax_e, "f", dx=-0.095)
    panel_letter(fig, ax_g, "g", dx=-0.125)

    save_png(fig, out / "figure_4.png")
    plt.close(fig)
    print("wrote", out / "figure_4.png")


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
