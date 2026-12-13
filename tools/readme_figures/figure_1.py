"""Figure 1: what MetaWrap2 is and what it does.

Three panels, none of them measured. a, across the full width, the genome-recovery path from reads
to a non-redundant genome catalogue and on to the analyses it feeds, keyed by three fills (white
for data, light blue for a step, ochre for the two steps whose method is new in MetaWrap2) and
carrying how a study is run on that path: one sample sheet drives the track, every step that has
run leaves a record, and --resume re-enters at the first step whose record cannot be verified. The
ochre marks the method rather than the step name, since `bin_refinement` is a MetaWrap1 module and
what is new is how it consolidates. b and c sit side by side
below it: b, how bin consolidation builds each candidate bin as an explicit selection over the same
row of contigs and then chooses among them; c, what the recovered genomes are used for, as the
catalogue, the kinds of question it answers, and the modules and tools behind each question.

Module names, tool names and flag names are taken from this repository: README.md (the module
table, the quick start and the presets), docs/modules.md (every module's options and defaults),
docs/usage.md (run against cohort, the default steps, Slurm, the resource budget),
docs/installation.md (the conda environment groups) and docs/provenance.md (the per-run record).
The figure carries no benchmark numbers; the measured figures are figure_2.py to figure_5.py.

Run this file to regenerate docs/figures/figure_1.png.
"""

import io
import itertools
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

# ---------------------------------------------------------------------------------------------
# Style
# ---------------------------------------------------------------------------------------------
BLUE, BLUE_LIGHT = "#2b6cb0", "#90cdf4"
GREY, GREY_LIGHT = "#4a5568", "#cbd5e0"
INK, NOTE = "#1a202c", "#718096"
SPINE_FILL = "#ebf4fb"
GENOME_FILL = "#bee3f8"
GREY_FILL = "#f4f5f7"
ACCENT, ACCENT_FILL = "#b7791f", "#fdf3dc"

KINDS = {
    # kind: (facecolor, edgecolor, linewidth, linestyle). Three fills carry meaning and each one
    # is in panel a's key: white for the data a run reads and writes, light blue for a step, and
    # ochre for the two steps whose method is new in MetaWrap2. Nothing else is coloured.
    "input": ("white", GREY, 0.7, "-"),
    "core": (SPINE_FILL, BLUE, 0.7, "-"),
    "genome": (SPINE_FILL, BLUE, 0.7, "-"),
    "new": (ACCENT_FILL, ACCENT, 1.1, "-"),
    "output": (SPINE_FILL, BLUE, 0.7, "-"),
    "down": (SPINE_FILL, BLUE, 0.7, "-"),
    "record": ("white", GREY_LIGHT, 0.7, "-"),
    "blank": ("white", GREY_LIGHT, 0.6, (0, (2, 1.6))),
}

W, H = 7.09, 6.84  # figure size in inches; the axes uses inches as its data units
X0, X1 = 0.08, 7.01  # left and right text margins
CX1 = 2.84  # right edge of the panel b column
DX0 = 3.06  # left edge of the panel c column

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 7,
        "pdf.fonttype": 42,
    }
)

# ---------------------------------------------------------------------------------------------
# Panel a: the genome-recovery path, and how a study is run along it. Module roles from README.md's
# module table and docs/modules.md; the binner list from README.md and docs/modules.md (binning);
# the record contents from docs/provenance.md; --resume from docs/usage.md.
#
# Row 1 holds the steps that have run and row 2 the steps that have not, so --resume re-enters at
# bin_refinement, the first step with no verified record. reads and the genome catalogue are data,
# not steps, and carry no record. There is no coverage box: a cross-sample depth table is part of
# binning, which says so in its own subtext.
# ---------------------------------------------------------------------------------------------
PATH_ROW_1 = [
    ("reads", "one or more\nshotgun samples", "input"),
    ("read_qc", "fastp or Trim Galore,\nhost read removal", "core"),
    ("group_samples", "which samples share\nan assembly, under\na memory ceiling", "new"),
    ("assembly", "MEGAHIT or\nmetaSPAdes; metaFlye\nfor long reads", "core"),
    (
        "binning",
        "on a cross-sample\ndepth table: metaBAT2,\nMaxBin2, CONCOCT,\nSemiBin2, VAMB, COMEBin",
        "core",
    ),
]
PATH_ROW_2 = [
    ("bin_refinement", "consolidates the bin\nsets; GUNC chimera\ncheck, MIMAG tiers", "new"),
    ("dereplicate", "collapses bins into\none genome per\norganism, with skani", "core"),
    ("genome catalogue", "non-redundant\ngenomes", "input"),
    ("quant_bins", "abundance of every\ngenome in every\nsample", "core"),
    ("downstream", "taxonomy, function,\nresistance and more:\nall of panel c", "core"),
]
A_TITLE = "Genome recovery, from reads to a genome catalogue, every step recorded"

# ---------------------------------------------------------------------------------------------
# Panel b: consolidation (docs/modules.md, bin_refinement, --consolidator metawrap2). The blocks
# are the contigs of one region of one assembly, 0-indexed. Every bin, input or candidate, is the
# set of blocks it claims, and every bin is drawn over the same blocks.
# ---------------------------------------------------------------------------------------------
N_BLOCKS = 8
INPUT_BINS = [
    ("binsA", [0, 1, 2, 3, 4]),
    ("binsB", [2, 3, 4, 5]),
    ("binsC", [4, 5, 6, 7]),
]
INPUT_NOTE = "the contigs of one region of one assembly"
CANDIDATE_BINS = [
    ("intersection", "in all three", [4]),
    ("union", "in any of them", [0, 1, 2, 3, 4, 5, 6, 7]),
    ("difference", "in binsA only", [0, 1]),
]
CONSOLIDATION_STEPS = [
    ("score", "CheckM2 on every candidate bin"),
    # The shipped rule, from src/metawrap2/consolidation.py: a candidate is admitted while at most
    # a fifth of its bases are already covered by a bin kept before it (--max-covered, default
    # 0.20). Kept bins may therefore share a contig, which "no contig in two bins" denied.
    ("select", "best score first, unless a fifth of its bases are already kept"),
    ("chimera check", "GUNC on every kept bin, and a MIMAG tier"),
]

# ---------------------------------------------------------------------------------------------
# Panel c: what the genomes are used for. The catalogue feeds every kind of question, each question
# carries its modules, and each module carries the tools it wraps. Modules and tools from
# README.md's module table and docs/modules.md. The two columns are a layout only: the questions
# are not ordered and do not run in sequence.
# ---------------------------------------------------------------------------------------------
QUESTIONS_LEFT = [
    (
        "Taxonomy",
        [
            ("classify_bins", "MEGABLAST and taxator-tk, or GTDB-Tk"),
            ("kraken2", "Kraken2, with Bracken"),
            ("phylogeny", "IQ-TREE, or FastTree"),
        ],
    ),
    (
        "Function",
        [
            ("annotate", "Pyrodigal, KOfam, Pfam, eggNOG, dbCAN"),
            ("pathways", "KEGG modules, BRITE, Krona"),
            ("quantify_function", "from the per-genome tables"),
            ("catalogue", "MMseqs2 linclust, salmon"),
        ],
    ),
    (
        "Comparison",
        [
            ("diff_abundance", "ANCOM-BC"),
            ("appraise", "SingleM"),
            ("nonpareil", "Nonpareil model fit"),
            ("blobology", "minimap2 depth and GC"),
        ],
    ),
]
QUESTIONS_RIGHT = [
    (
        "Abundance",
        [
            ("quant_bins", "sylph, salmon or CoverM"),
            ("coverage", "minimap2, or fairy sketches"),
        ],
    ),
    (
        "Resistance",
        [
            ("amr", "AMRFinderPlus, RGI, argNorm"),
        ],
    ),
    (
        "Beyond bins",
        [
            ("viruses", "geNomad, CheckV, CCTyper"),
            ("strains", "inStrain, TRACS"),
            ("pangenome", "PPanGGOLiN"),
        ],
    ),
    (
        "Reporting",
        [
            ("report", "one PDF, plus mag_table.tsv"),
            ("score", "CheckM2, GUNC, MIMAG"),
        ],
    ),
]


# ---------------------------------------------------------------------------------------------
# Drawing helpers. The axes covers the whole figure and its data units are inches.
# ---------------------------------------------------------------------------------------------
def rbox(ax, x, y, w, h, kind, rounding=0.05, zorder=2):
    """Rounded box centred at (x, y)."""
    fill, edge, lw, ls = KINDS[kind]
    ax.add_patch(
        FancyBboxPatch(
            (x - w / 2, y - h / 2),
            w,
            h,
            zorder=zorder,
            boxstyle="round,pad=0,rounding_size=%.3f" % rounding,
            facecolor=fill,
            edgecolor=edge,
            linewidth=lw,
            linestyle=ls,
        )
    )


def module_box(ax, x, y, w, h, name, role, kind, name_size=6.6, role_size=5.2, spacing=1.28):
    """Rounded box with the module name in bold and its role in small type below, both centred."""
    rbox(ax, x, y, w, h, kind)
    name_h = name_size * 1.18 / 72.0
    role_h = len(role.split("\n")) * role_size * spacing / 72.0
    top = y + (name_h + role_h) / 2
    ax.text(
        x,
        top,
        name,
        ha="center",
        va="top",
        fontsize=name_size,
        fontweight="bold",
        color=INK,
        zorder=3,
    )
    ax.text(
        x,
        top - name_h - 0.010,
        role,
        ha="center",
        va="top",
        fontsize=role_size,
        color=INK,
        linespacing=spacing,
        zorder=3,
    )


def label_box(ax, x, y, w, h, text, kind, size=6.4, rounding=0.04):
    """Rounded box with one bold line centred in it."""
    rbox(ax, x, y, w, h, kind, rounding=rounding)
    ax.text(
        x, y, text, ha="center", va="center", fontsize=size, fontweight="bold", color=INK, zorder=3
    )


def arrow(ax, x0, y0, x1, y1, color=GREY, lw=0.8, scale=6.5, ls="-"):
    ax.add_patch(
        FancyArrowPatch(
            (x0, y0),
            (x1, y1),
            arrowstyle="-|>",
            color=color,
            lw=lw,
            linestyle=ls,
            shrinkA=0,
            shrinkB=0,
            mutation_scale=scale,
            zorder=4,
        )
    )


def line(ax, xs, ys, color=GREY, lw=0.8, ls="-"):
    ax.plot(xs, ys, color=color, lw=lw, linestyle=ls, solid_capstyle="butt", zorder=3)


def note(ax, x, y, s, size=5.3, color=NOTE, ha="left", va="top", spacing=1.3):
    ax.text(x, y, s, ha=ha, va=va, fontsize=size, color=color, linespacing=spacing, zorder=3)


def header(ax, x, y, letter, title, rule_y, rule_x1=X1):
    """Panel letter, its title, and the hairline rule under it."""
    ax.text(x, y, letter, ha="left", va="top", fontsize=9, fontweight="bold", color=INK)
    ax.text(x + 0.155, y - 0.012, title, ha="left", va="top", fontsize=7.2, color=INK)
    line(ax, [x, rule_x1], [rule_y, rule_y], color=GREY_LIGHT, lw=0.6)


def sheet(ax, x0, y0, w, h, n_rules):
    """A small page icon with ruled lines, for a sample sheet or a step's record."""
    ax.add_patch(
        Rectangle((x0, y0), w, h, facecolor="white", edgecolor=GREY, linewidth=0.7, zorder=2)
    )
    for i in range(n_rules):
        y = y0 + h * (i + 1) / (n_rules + 1)
        line(ax, [x0 + 0.05 * w + 0.01, x0 + w - 0.05 * w - 0.01], [y, y], color=GREY_LIGHT, lw=0.6)


# ---------------------------------------------------------------------------------------------
# Panel a geometry: two rows of five module boxes, a record under every box that is a step, the
# sample sheet to the left of the first box, and --resume returning below the track.
# ---------------------------------------------------------------------------------------------
A_RULE = 6.64
GRID_X0, A_GAP = 0.62, 0.175
BOX_W = (X1 - GRID_X0 - 4 * A_GAP) / 5
BOX_H = 0.58
XS = [GRID_X0 + BOX_W / 2 + i * (BOX_W + A_GAP) for i in range(5)]
Y_ROW1, Y_REC1 = 6.29, 5.83
Y_MID = 5.62
Y_ROW2, Y_REC2 = 5.23, 4.77
Y_RESUME = 4.55  # the return runs just under the records it checks, above the notes
REC_W, REC_H = 0.32, 0.20
X_WRAP = XS[-1] - 0.42  # the row 1 to row 2 wrap leaves the last box clear of its record
X_BACK = XS[-1] + 0.42  # the --resume path leaves the end of the track on the other side
X_REENTER = 0.30  # and comes back up outside the left edge of the track
DASH = (0, (3.5, 2))


def record_mark(ax, x, y, done):
    """A ruled-page record under a step that has run, or a dashed empty outline under one that
    has not."""
    if done:
        sheet(ax, x - REC_W / 2, y - REC_H / 2, REC_W, REC_H, 3)
    else:
        rbox(ax, x, y, REC_W, REC_H, "blank", rounding=0.03)


def panel_a(ax):
    """The recovery path, with the provenance a run leaves on it."""
    header(ax, X0, 6.79, "a", A_TITLE, A_RULE)
    # The key covers every fill used anywhere in the figure: data, step, new method.
    for x_sw, kind, label, colour in (
        (4.42, "input", "data", GREY),
        (5.23, "core", "a step", BLUE),
        (6.20, "new", "new method", ACCENT),
    ):
        rbox(ax, x_sw, 6.73, 0.16, 0.10, kind, rounding=0.03)
        note(ax, x_sw + 0.13, 6.76, label, size=5.8, color=colour)

    # one sample sheet drives the whole track
    sheet(ax, 0.10, Y_ROW1 - 0.17, 0.36, 0.34, 4)
    note(ax, 0.28, Y_ROW1 - 0.22, "one sample\nsheet", size=5.3, ha="center")
    arrow(ax, 0.49, Y_ROW1, GRID_X0 - 0.015, Y_ROW1)

    # the two rows, each box with its record below it
    for modules, y_box, y_rec, done in (
        (PATH_ROW_1, Y_ROW1, Y_REC1, True),
        (PATH_ROW_2, Y_ROW2, Y_REC2, False),
    ):
        for x, (name, role, kind) in zip(XS, modules):
            module_box(ax, x, y_box, BOX_W, BOX_H, name, role, kind)
            if kind != "input":  # reads and the genome catalogue are data, not steps
                line(
                    ax,
                    [x, x],
                    [y_box - BOX_H / 2, y_rec + REC_H / 2],
                    color=GREY_LIGHT,
                    lw=0.6,
                    ls=(0, (1.5, 1.5)),
                )
                record_mark(ax, x, y_rec, done)
        for xa, xb in itertools.pairwise(XS):
            arrow(ax, xa + BOX_W / 2 + 0.012, y_box, xb - BOX_W / 2 - 0.012, y_box)

    # wrap from the end of row 1 back to the start of row 2, below row 1's records
    line(ax, [X_WRAP, X_WRAP], [Y_ROW1 - BOX_H / 2, Y_MID])
    line(ax, [XS[0], X_WRAP], [Y_MID, Y_MID])
    arrow(ax, XS[0], Y_MID, XS[0], Y_ROW2 + BOX_H / 2 + 0.012)

    # --resume: out at the end of the track, back under the record row and in again at the first
    # step with no record. Dashed throughout and travelling right to left, so it reads as a return.
    line(ax, [X_BACK, X_BACK], [Y_ROW2 - BOX_H / 2, Y_RESUME], ls=DASH)
    line(ax, [X_REENTER, X_BACK], [Y_RESUME, Y_RESUME], ls=DASH)
    line(ax, [X_REENTER, X_REENTER], [Y_RESUME, Y_ROW2], ls=DASH)
    arrow(ax, X_REENTER, Y_ROW2, XS[0] - BOX_W / 2 - 0.015, Y_ROW2, ls=DASH)
    note(ax, X_BACK - 0.09, Y_RESUME - 0.035, "--resume", size=5.6, color=GREY, ha="right")


# ---------------------------------------------------------------------------------------------
# Panel b geometry. One column of content from BX to CX1: the block strip, the candidates and the
# three full-width boxes all span it, and every vertical arrow sits on its midline. Row labels sit
# in the gutter to the left. One spacing rule: GAP_S within a group of rows, GAP_L between groups
# and either side of every arrow.
# ---------------------------------------------------------------------------------------------
BX, BGAP, BH = 0.78, 0.042, 0.105
BW = (CX1 - BX - (N_BLOCKS - 1) * BGAP) / N_BLOCKS
STRIP_MID = BX + (CX1 - BX) / 2
GAP_S, GAP_L, ARROW_LEN = 0.09, 0.19, 0.10
PROC_H = 0.27
B_RULE = 3.94


def block_row(ax, y, claimed, fill, edge, lw=0.7):
    """One row of the strip: the claimed blocks filled, the rest left as faint outlines."""
    claimed = set(claimed)
    for i in range(N_BLOCKS):
        x = BX + i * (BW + BGAP)
        if i in claimed:
            ax.add_patch(
                Rectangle(
                    (x, y - BH / 2), BW, BH, facecolor=fill, edgecolor=edge, linewidth=lw, zorder=3
                )
            )
        else:
            ax.add_patch(
                Rectangle(
                    (x, y - BH / 2),
                    BW,
                    BH,
                    facecolor="white",
                    edgecolor=GREY_LIGHT,
                    linewidth=0.4,
                    linestyle=(0, (1.2, 1.2)),
                    zorder=2,
                )
            )


def panel_b(ax):
    """Consolidation: candidates as explicit selections over the same contigs, then the choice."""
    header(ax, X0, 4.08, "b", "How bin consolidation works", B_RULE, rule_x1=CX1)
    note(ax, X0, B_RULE - 0.05, INPUT_NOTE, size=5.0)

    # y is the bottom edge of whatever was drawn last, so every gap below is explicit
    y = 3.755

    # the contigs themselves
    block_row(ax, y - BH / 2, range(N_BLOCKS), GREY_LIGHT, GREY, lw=0.6)
    ax.text(
        BX - 0.06,
        y - BH / 2,
        "contigs",
        ha="right",
        va="center",
        fontsize=5.5,
        fontweight="bold",
        color=INK,
        zorder=3,
    )
    y -= BH

    # the input bins, each one a selection over those contigs
    y -= GAP_L
    for i, (name, claimed) in enumerate(INPUT_BINS):
        y -= GAP_S if i else 0
        block_row(ax, y - BH / 2, claimed, BLUE_LIGHT, BLUE)
        ax.text(
            BX - 0.06,
            y - BH / 2,
            name,
            ha="right",
            va="center",
            fontsize=5.5,
            fontweight="bold",
            color=BLUE,
            zorder=3,
        )
        y -= BH

    # the candidates, each one a selection over the same contigs
    y -= GAP_L
    arrow(ax, STRIP_MID, y, STRIP_MID, y - ARROW_LEN)
    y -= ARROW_LEN + GAP_L
    for i, (name, gloss, claimed) in enumerate(CANDIDATE_BINS):
        y -= GAP_S if i else 0
        block_row(ax, y - BH / 2, claimed, ACCENT_FILL, ACCENT, lw=0.9)
        ax.text(
            BX - 0.06,
            y - BH / 2 + 0.012,
            name,
            ha="right",
            va="bottom",
            fontsize=5.2,
            fontweight="bold",
            color=ACCENT,
            zorder=3,
        )
        note(ax, BX - 0.06, y - BH / 2 - 0.012, gloss, size=4.7, ha="right", va="top")
        y -= BH

    # what happens to the candidates
    y -= GAP_L
    arrow(ax, STRIP_MID, y, STRIP_MID, y - ARROW_LEN)
    y -= ARROW_LEN + GAP_L
    for i, (name, role) in enumerate(CONSOLIDATION_STEPS):
        if i:
            line(ax, [STRIP_MID, STRIP_MID], [y, y - GAP_S], color=GREY_LIGHT, lw=0.6)
            y -= GAP_S
        module_box(
            ax,
            STRIP_MID,
            y - PROC_H / 2,
            CX1 - BX,
            PROC_H,
            name,
            role,
            "core",
            name_size=6.1,
            role_size=5.0,
            spacing=1.22,
        )
        y -= PROC_H


# ---------------------------------------------------------------------------------------------
# Panel c geometry. The catalogue across the top of the panel, then two columns of cards. Each card
# is one kind of question: a label, then its modules, each with the tools it wraps underneath.
# ---------------------------------------------------------------------------------------------
COL_GAP = 0.11
COL_W = (X1 - DX0 - COL_GAP) / 2
COL_X = (DX0, DX0 + COL_W + COL_GAP)
CAT_H, HEAD_DROP = 0.20, 0.085
MOD_PITCH, TOOL_DROP, TOOL_H = 0.190, 0.092, 0.088
NAME_SIZE, TOOL_SIZE = 6.0, 5.4
Y_CARDS, Y_CARDS_END = 3.56, 0.20


def card_h(n_modules):
    """Height of one question card: its label, then one name and one tool line per module."""
    return CAT_H + HEAD_DROP + (n_modules - 1) * MOD_PITCH + TOOL_DROP + TOOL_H


def question_column(ax, x, groups):
    """One column of question cards from Y_CARDS to Y_CARDS_END, so both columns end level."""
    heights = [card_h(len(modules)) for _, modules in groups]
    gap = (Y_CARDS - Y_CARDS_END - sum(heights)) / (len(groups) - 1)
    y = Y_CARDS
    for (title, modules), h in zip(groups, heights):
        label_box(ax, x + COL_W / 2, y - CAT_H / 2, COL_W, CAT_H, title, "core", size=6.2)
        y_mod = y - CAT_H - HEAD_DROP
        for name, tools in modules:
            ax.text(
                x + 0.13,
                y_mod,
                name,
                ha="left",
                va="top",
                fontsize=NAME_SIZE,
                fontweight="bold",
                color=INK,
                zorder=3,
            )
            note(ax, x + 0.13, y_mod - TOOL_DROP, tools, size=TOOL_SIZE)
            y_mod -= MOD_PITCH
        line(ax, [x + 0.05, x + 0.05], [y - CAT_H, y - h], color=GREY_LIGHT, lw=0.6)
        y -= h + gap


def panel_c(ax):
    """What the genomes are used for: the catalogue, its questions, their modules and tools."""
    header(ax, DX0, 4.08, "c", "What the recovered genomes are used for", B_RULE)

    y_cat = B_RULE - 0.17
    rbox(ax, (DX0 + X1) / 2, y_cat, X1 - DX0, 0.24, "input", rounding=0.045)
    ax.text(
        (DX0 + X1) / 2,
        y_cat,
        "genome catalogue",
        ha="center",
        va="center",
        fontsize=6.4,
        fontweight="bold",
        color=INK,
        zorder=3,
    )
    for x in COL_X:
        arrow(ax, x + COL_W / 2, y_cat - 0.12, x + COL_W / 2, Y_CARDS + 0.035, scale=5.5)

    question_column(ax, COL_X[0], QUESTIONS_LEFT)
    question_column(ax, COL_X[1], QUESTIONS_RIGHT)


# ---------------------------------------------------------------------------------------------
def build_figure():
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.axis("off")
    for panel in (panel_a, panel_b, panel_c):
        panel(ax)
    return fig


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out = os.path.join(here, "..", "..", "docs", "figures", "figure_1.png")
    fig = build_figure()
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
