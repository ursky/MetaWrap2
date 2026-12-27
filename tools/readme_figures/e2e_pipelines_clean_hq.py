"""Clean MAGs per end-to-end pipeline, at MetaWrap2 2.1.8.

No page embeds this figure any more; docs/benchmarks.md and the README show figure_2.png instead.
Seven arms (two MetaWrap2 presets and five other pipelines) from reads to a final bin set on six
datasets, every arm assembling the same reads with MEGAHIT as one co-assembly and otherwise running at its own defaults, every output bin set
rescored with one CheckM2 1.1.0 and GUNC 1.1.1 pass and counted per bin. A clean MAG is >=70%
complete, <=10% contaminated and a GUNC pass; the near-complete subset is >=90% / <=5%.

The counts are the 2.1.8 measurements; the MetaWrap2 rows of docs/benchmarks.md are a later run.
Run this file to regenerate docs/figures/e2e_pipelines_clean_hq.png.
"""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

#: (clean high-quality MAGs, the clean near-complete MAGs among them) per arm per dataset.
COUNTS = {
    "MetaWrap2 `deep`": {
        "Hadza": (244, 98),
        "faecal transplant": (119, 64),
        "CAMI3 toy": (118, 87),
        "CAMI2 gastro.": (78, 48),
        "CAMI2 oral": (88, 48),
        "CAMI2 skin": (70, 37),
    },
    "MetaWrap2 `default`": {
        "Hadza": (180, 57),
        "faecal transplant": (85, 38),
        "CAMI3 toy": (103, 74),
        "CAMI2 gastro.": (80, 43),
        "CAMI2 oral": (81, 44),
        "CAMI2 skin": (68, 37),
    },
    "MetaWrap1": {
        "Hadza": (236, 77),
        "faecal transplant": (88, 45),
        "CAMI3 toy": (82, 51),
        "CAMI2 gastro.": (65, 40),
        "CAMI2 oral": (75, 51),
        "CAMI2 skin": (50, 27),
    },
    "VEBA 2.5.3": {
        "Hadza": (226, 99),
        "faecal transplant": (105, 58),
        "CAMI3 toy": (108, 82),
        "CAMI2 gastro.": (78, 52),
        "CAMI2 oral": (84, 52),
        "CAMI2 skin": (60, 43),
    },
    "nf-core/mag 5.5.0": {
        "Hadza": (153, 63),
        "faecal transplant": (88, 46),
        "CAMI3 toy": (96, 75),
        "CAMI2 gastro.": (68, 46),
        "CAMI2 oral": (64, 44),
        "CAMI2 skin": (60, 34),
    },
    "Aviary 0.14.0": {
        "Hadza": (195, 72),
        "faecal transplant": (100, 53),
        "CAMI3 toy": (111, 71),
        "CAMI2 gastro.": (73, 46),
        "CAMI2 oral": (74, 45),
        "CAMI2 skin": (56, 34),
    },
    "ATLAS 19.0.1": {
        "Hadza": (74, 36),
        "faecal transplant": (35, 16),
        "CAMI3 toy": (49, 32),
        "CAMI2 gastro.": (40, 33),
        "CAMI2 oral": (32, 21),
        "CAMI2 skin": (29, 18),
    },
}

ARMS = list(COUNTS)
DATASETS = ["Hadza", "faecal transplant", "CAMI3 toy", "CAMI2 gastro.", "CAMI2 oral", "CAMI2 skin"]

BLUE, BLUE_DARK = "#4d94d1", "#1f5c99"
GREY, GREY_DARK = "#b9ac9c", "#7d7265"
INK, NOTE, GRID = "#1a1a1a", "#6b6b6b", "#d8d8d8"


def colours(arm):
    return (BLUE, BLUE_DARK) if arm.startswith("MetaWrap2") else (GREY, GREY_DARK)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out = os.path.join(here, "..", "..", "docs", "figures", "e2e_pipelines_clean_hq.png")

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 8,
            "axes.titlesize": 9,
            "axes.labelsize": 8,
            "xtick.labelsize": 7.5,
            "ytick.labelsize": 8,
        }
    )
    fig, axes = plt.subplots(2, 3, figsize=(12.0, 6.4))
    bar_h = 0.72

    for ax, ds in zip(axes.flat, DATASETS):
        ys = range(len(ARMS))
        top = max(COUNTS[a][ds][0] for a in ARMS)
        for y, arm in enumerate(ARMS):
            hq, nc = COUNTS[arm][ds]
            light, dark = colours(arm)
            ax.barh(y, hq, height=bar_h, color=light, edgecolor="none", zorder=2)
            ax.barh(y, nc, height=bar_h, color=dark, edgecolor="none", zorder=3)
            best = hq == top
            ax.text(
                hq + top * 0.015,
                y,
                "%d" % hq,
                va="center",
                ha="left",
                fontsize=7.5,
                color=INK,
                fontweight="bold" if best else "normal",
                zorder=4,
            )
            if nc > top * 0.12:
                ax.text(
                    nc - top * 0.015,
                    y,
                    "%d" % nc,
                    va="center",
                    ha="right",
                    fontsize=7,
                    color="white",
                    zorder=4,
                )
        ax.set_yticks(list(ys))
        ax.set_yticklabels([a.replace("`", "") for a in ARMS])
        ax.invert_yaxis()
        ax.set_xlim(0, top * 1.18)
        ax.set_title(ds, loc="left", pad=4)
        ax.xaxis.grid(True, color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.tick_params(axis="y", length=0)

    for ax in axes[1]:
        ax.set_xlabel("clean MAGs (CheckM2 with GUNC)")

    fig.text(
        0.005,
        0.012,
        "Bar: clean MAGs at ≥70% complete, ≤10% contaminated, GUNC pass. "
        "Dark inset: the ≥90% / ≤5% subset. Bold marks the highest total in each panel. "
        "MetaWrap2 2.1.8; every arm assembled the same reads as one MEGAHIT co-assembly.",
        fontsize=6.8,
        color=NOTE,
    )
    fig.tight_layout(rect=(0, 0.035, 1, 1))
    fig.savefig(out, dpi=300, metadata={"Software": None})
    plt.close(fig)
    print("wrote", os.path.normpath(out))


if __name__ == "__main__":
    main()
