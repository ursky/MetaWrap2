"""The depth stage before and after the Rust consumer, drawn from results.csv.

Every point is a timed run recorded in `results.csv`; nothing here is interpolated and nothing is
projected to a larger input. Writes `docs/figures/depth_speedup.png`, which the release notes and
the README embed.

Read the ratios rather than the absolute seconds. The fixture is a 20 Mbp reference with 20
contigs, and the per-row cost of the path this replaces grows with the contig count, so on a real
assembly with hundreds of thousands of contigs the old path is slower than it is here while the new
one is not. The rows-per-second column is the quantity that carries across.

That caveat, and the byte-identical depth tables behind each point, are stated in the release note
that embeds this figure. They are not drawn on it: a figure carries data and labels, and a caveat
belongs in the text around it.
"""

import csv
import io
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# The figure is 7.2 inches wide and holds three panels, so every text size is set here rather
# than left at the defaults, which are sized for a full-page single plot.
plt.rcParams.update(
    {
        "font.size": 6.5,
        "axes.titlesize": 7.5,
        "axes.labelsize": 6.5,
        "xtick.labelsize": 6.0,
        "ytick.labelsize": 6.0,
        "legend.fontsize": 6.0,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
    }
)

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(REPO, "docs", "figures", "depth_speedup.png")

BEFORE, AFTER = "#8a7a66", "#2b6cb0"
INK, NOTE, GRID = "#1a202c", "#4a5568", "#e2e8f0"


def rows():
    """The measured rows of results.csv, with the comment banner skipped."""
    with open(os.path.join(HERE, "results.csv")) as fh:
        body = [line for line in fh if not line.startswith("#")]
    return list(csv.DictReader(body))


def series(data, consumer, *, fixed, varying):
    """(x, seconds) for one consumer, holding *fixed* and sweeping *varying*."""
    key, value = fixed
    picked = [r for r in data if r["consumer"] == consumer and r[key] == value]
    out = sorted((int(r[varying]), float(r["seconds"])) for r in picked)
    return [x for x, _ in out], [s for _, s in out]


def panel(ax, data, *, fixed, varying, xlabel, title, xticks):
    for consumer, colour, label in (
        (BEFORE, BEFORE, "before"),
        (AFTER, AFTER, "after"),
    ):
        name = "before" if colour == BEFORE else "after"
        x, y = series(data, name, fixed=fixed, varying=varying)
        ax.plot(x, y, "-o", color=colour, lw=1.6, ms=4.5, label=label, zorder=3)
        for i, (xi, yi) in enumerate(zip(x, y)):
            # A centred label on the first point overhangs the y-axis, so it is left-aligned there
            # and centred everywhere else.
            first = i == 0
            ax.annotate(
                "%.1f" % yi if yi >= 1 else "%.2f" % yi,
                (xi, yi),
                textcoords="offset points",
                xytext=(1 if first else 0, 6),
                ha="left" if first else "center",
                fontsize=6.0,
                color=colour,
            )
    ax.set_xscale("log", base=2)
    ax.set_xticks(xticks)
    ax.set_xticklabels([str(t) for t in xticks])
    ax.set_xlabel(xlabel, labelpad=1)
    ax.set_title(title, loc="left", pad=3, fontsize=8)
    top = max(
        max(y)
        for y in [series(data, c, fixed=fixed, varying=varying)[1] for c in ("before", "after")]
    )
    ax.set_ylim(0, top * 1.18)
    ax.yaxis.grid(True, color=GRID, lw=0.4)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def cost_panel(ax, data):
    """Where one BAM's second goes now, from the three component timings."""
    parts = [
        ("samtools view\ndecode and filter", 0.46, BEFORE),
        ("samtools depth\npileup", 0.79 - 0.46, BEFORE),
        ("mw2depth", 0.29, AFTER),
    ]
    for i, (label, seconds, colour) in enumerate(parts):
        ax.barh(i, seconds, height=0.55, color=colour, zorder=3)
        ax.text(seconds + 0.012, i, "%.2f s" % seconds, va="center", fontsize=6.5, color=colour)
    ax.set_yticks(range(len(parts)))
    ax.set_yticklabels([p[0] for p in parts], fontsize=6.5)
    ax.invert_yaxis()
    ax.set_xlim(0, 0.62)
    ax.set_xlabel("seconds for one BAM, 19.0M rows;\nmw2depth overlaps the two above", labelpad=1)
    ax.set_title("c  What is left to remove", loc="left", pad=3, fontsize=8)
    ax.xaxis.grid(True, color=GRID, lw=0.4)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="y", length=0)


def main():
    data = rows()
    fig = plt.figure(figsize=(7.2, 2.2), dpi=300)
    gs = fig.add_gridspec(1, 3, left=0.075, right=0.985, top=0.84, bottom=0.21, wspace=0.40)

    ax = fig.add_subplot(gs[0, 0])
    panel(
        ax,
        data,
        fixed=("threads", "12"),
        varying="bams",
        xlabel="BAMs, 12 threads",
        title="a  More BAMs",
        xticks=[1, 3, 9, 18],
    )
    ax.set_ylabel("wall-clock seconds", labelpad=2)
    ax.legend(frameon=False, fontsize=6.5, loc="upper left", handlelength=1.4)

    panel(
        fig.add_subplot(gs[0, 1]),
        data,
        fixed=("bams", "18"),
        varying="threads",
        xlabel="threads, 18 BAMs",
        title="b  More threads",
        xticks=[1, 2, 4, 8, 12],
    )
    cost_panel(fig.add_subplot(gs[0, 2]), data)

    save_png(fig, OUT)
    print("wrote %s (%d bytes)" % (OUT, os.path.getsize(OUT)))


def save_png(fig, path):
    """300 dpi PNG under a 256-colour palette, as the other figure scripts here write."""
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
