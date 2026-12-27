#!/usr/bin/env python
# USAGE:
# ./script MIN_COMPLETION MAX_CONTAMINATION file1.stats file2.stats file3.stats
# Writes binning_results.png in the current directory.

import os
import sys
from typing import List, Tuple

import matplotlib.pyplot as plt

plt.switch_backend("agg")

# Floats, so -c 72.5 -x 5.5 draws the bins bin_refinement kept rather than those at 72 and 5.
max_contamination = float(sys.argv[2])
min_completion = float(sys.argv[1])


def _ticks(start: float, stop: float, step: float) -> List[float]:
    """Tick positions from *start* up to *stop* (exclusive), *step* apart; floats allowed."""
    out = []
    value = start
    while value < stop:
        out.append(value)
        value += step
    return out


def _percent(value: float) -> str:
    return "%g%%" % value


####################################################################################################################################
############################################         MAKE THE COMPLETION PLOT           ############################################
####################################################################################################################################
print("Loading completion info....")


def _bin_set_label(path):
    """Bin-set name from a .stats.tsv path: basename with the suffix removed.

    Also used for the colour assignment below, so both must give the same label. ".stats.tsv" is
    removed as one suffix, so "binsA.stats.tsv" gives "binsA".
    """
    base = os.path.basename(path)
    for suffix in (".stats.tsv", ".stats"):
        if base.endswith(suffix):
            return base[: -len(suffix)]
    return os.path.splitext(base)[0]


def _label_step(span: float, count: int) -> float:
    """How far apart the bin-set labels sit down (or up) a panel's y axis.

    Float division, and 0 when there are no bin sets. Two integer floor divisions put every label
    on one line at the common thresholds: a run with six bin sets and -x 10 gave 10 // 6 // 2 == 0,
    so the whole legend stacked at the bottom of the contamination panel, and -c 90 did the same at
    the top of the completion panel. With no .stats.tsv files at all the first division raised
    ZeroDivisionError after the binning had already succeeded.
    """
    if count <= 0:
        return 0.0
    return span / float(count) / 2.0


data = {}
max_x = 0
# loop over all bin .stats files
for file_name in sys.argv[3:]:
    print(file_name)
    bin_set = _bin_set_label(file_name)
    data[bin_set] = []
    with open(file_name) as fh:
        lines = fh.readlines()
    for line in lines:
        # skip header
        if "compl" in line:
            continue

        # skip bins that are too contaminated or very incomplete
        if float(line.split("\t")[2]) > max_contamination:
            continue
        if float(line.split("\t")[1]) < min_completion:
            continue

        # save the completion value of each bin into a list
        data[bin_set].append(float(line.split("\t")[1]))
    max_x = max(max_x, len(data[bin_set]))
    print("%s: %d bins within the thresholds" % (bin_set, len(data[bin_set])))

# sort the completion data sets
for values in data.values():
    values.sort(reverse=True)

print("Plotting completion data...")
# Plot styling.
# set some color schemes
tableau20 = [
    (214, 39, 40),
    (31, 119, 180),
    (255, 127, 14),
    (44, 160, 44),
    (255, 152, 150),
    (148, 103, 189),
    (197, 176, 213),
    (140, 86, 75),
    (196, 156, 148),
    (227, 119, 194),
    (247, 182, 210),
    (127, 127, 127),
    (199, 199, 199),
    (188, 189, 34),
    (219, 219, 141),
    (23, 190, 207),
    (158, 218, 229),
]

# Convert the published 0-255 palette to the 0-1 floats matplotlib expects.
palette: List[Tuple[float, float, float]] = [
    (r / 255.0, g / 255.0, b / 255.0) for r, g, b in tableau20
]
plot_colors = {}
# Stats files start at argv[3] (argv[1] and [2] are thresholds). The palette is cycled so any
# number of bin sets can be plotted.
for i, label in enumerate(sys.argv[3:]):
    plot_colors[_bin_set_label(label)] = palette[i % len(palette)]


# set figure size
plt.figure(figsize=(16, 8))
plt.style.use("ggplot")

# Remove the top, right and left frame lines.
ax = plt.subplot(121)
ax.spines["top"].set_visible(False)
ax.spines["bottom"].set_linewidth(0.5)
ax.spines["bottom"].set_color("black")
ax.spines["right"].set_visible(False)
ax.spines["left"].set_visible(False)
# ax.set_facecolor('white')
ax.set_facecolor("white")

# Ensure that the axis ticks only show up on the bottom and left of the plot.
ax.get_xaxis().tick_bottom()
ax.get_yaxis().tick_left()

# Limit the range of the plot to only where the data is. max_x was accumulated as the files were
# read.
plt.ylim(min_completion, 105)
plt.xlim(0, max_x)

# Tick label size.
plt.yticks(
    _ticks(min_completion, 105, 10),
    [_percent(x) for x in _ticks(min_completion, 105, 10)],
    fontsize=14,
)
plt.xticks(fontsize=14)

# Grid lines.
for y in _ticks(min_completion, 105, 10):
    plt.axhline(y=y, linestyle="--", lw=0.5, color="black", alpha=0.3)
for x in range(0, 1000, 20):
    plt.axvline(x=x, linestyle="--", lw=0.5, color="black", alpha=0.3)

# Hide tick marks; the grid lines replace them.
plt.tick_params(
    axis="both",
    which="both",
    bottom=False,
    top=False,
    labelbottom=True,
    left=False,
    right=False,
    labelleft=True,
)


# PLOTTING THE DATA

# prepare labels
labels = list(data)

# plot the data and labels
y_increment = _label_step(100 - min_completion, len(labels))
y_pos = 100 - y_increment

for bin_set in labels:
    # bin set colour
    c = plot_colors[bin_set]

    # plot the data
    plt.plot(data[bin_set], lw=2.5, color=c)

    # add bin set label to plot; an empty bin set has no curve, so its label goes at x = 0
    x_pos = 0
    for x_pos, y in enumerate(data[bin_set]):
        if y < y_pos:
            break
    plt.text(x_pos, y_pos, bin_set, fontsize=18, color=c)
    y_pos -= y_increment

# add plot and axis titles and adjust edges
plt.title("Bin completion ranking", fontsize=26)
plt.xlabel("Descending completion rank", fontsize=16)
plt.ylabel("Estimated bin completion", fontsize=16)


####################################################################################################################################
############################################         MAKE THE CONTAMINATION PLOT        ############################################
####################################################################################################################################
print("Loading contamination info...")

data = {}
# loop over all bin .stats files
for file_name in sys.argv[3:]:
    bin_set = _bin_set_label(file_name)
    data[bin_set] = []
    with open(file_name) as fh:
        lines = fh.readlines()
    for line in lines:
        # skip header
        if "compl" in line:
            continue

        # skip bins that are too incomplete or way too contaminated
        if float(line.split("\t")[1]) < min_completion:
            continue
        if float(line.split("\t")[2]) > max_contamination:
            continue

        # save the contamination value of each bin into a list
        data[bin_set].append(float(line.split("\t")[2]))

# sort the contamination data sets
for bin_set in data:
    data[bin_set].sort(reverse=False)

print("Plotting the contamination data...")
# Plot styling.
# Remove the top, right and left frame lines.
ax = plt.subplot(122)
ax.spines["top"].set_visible(False)
ax.spines["bottom"].set_linewidth(0.5)
ax.spines["bottom"].set_color("black")
ax.spines["right"].set_visible(False)
ax.spines["left"].set_visible(False)
# ax.set_facecolor('white')
ax.set_facecolor("white")

# Ensure that the axis ticks only show up on the bottom and left of the plot.
ax.get_xaxis().tick_bottom()
ax.get_yaxis().tick_left()

# Limit the range of the plot to only where the data is.
# plt.gca().invert_yaxis()
plt.ylim(0, max_contamination + 1)
# ax.set_yscale('log')
max_x = 0
for k in data:
    max_x = max(max_x, len(data[k]))
plt.xlim(0, max_x)

# Tick label size.
plt.yticks(
    _ticks(0, max_contamination + 1, 1),
    [_percent(x) for x in _ticks(0, max_contamination + 1, 1)],
    fontsize=14,
)
plt.xticks(fontsize=14)

# Grid lines.
for y in _ticks(0, max_contamination + 1, 1):
    plt.axhline(y=y, linestyle="--", lw=0.5, color="black", alpha=0.3)
for x in range(0, 1000, 20):
    plt.axvline(x=x, linestyle="--", lw=0.5, color="black", alpha=0.3)


# Hide tick marks; the grid lines replace them.
plt.tick_params(
    axis="both",
    which="both",
    bottom=False,
    top=False,
    labelbottom=True,
    left=False,
    right=False,
    labelleft=True,
)


# PLOTTING THE DATA
# prepare labels
labels = list(data)

# plot the data and labels
y_increment = _label_step(max_contamination, len(labels))
y_pos = y_increment

for bin_set in labels:
    # bin set colour
    c = plot_colors[bin_set]

    # plot the data
    plt.plot(data[bin_set], lw=2.5, color=c)

    # add bin set label to plot; an empty bin set has no curve, so its label goes at x = 0
    x_pos = 0
    for x_pos, y in enumerate(data[bin_set]):
        if y > y_pos:
            break
    plt.text(x_pos, y_pos, bin_set, fontsize=18, color=c)
    y_pos += y_increment


# add plot and axis titles and adjust the edges
plt.title("Bin contamination ranking", fontsize=26)
plt.xlabel("Ascending contamination rank", fontsize=16)
# The axis is linear: the set_yscale("log") call above is commented out, and the label used to say
# "log scale", so contamination read off the figure was wrong by a power of ten.
plt.ylabel("Estimated bin contamination", fontsize=16)
plt.gcf().subplots_adjust(right=0.9)

# save figure
print("Saving figure binning_results.png ...")
plt.tight_layout(w_pad=10)
plt.subplots_adjust(top=0.92, right=0.90, left=0.08)
plt.savefig("binning_results.png", format="png", dpi=300)
# plt.show()
