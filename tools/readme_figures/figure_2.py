"""Figure 2: end-to-end pipelines from the same reads, with the two scorers in separate panels.

One bar is one run, and every pipeline here ran once at its own defaults, so no row is a second
reading of another row's bins. MetaWrap2 contributes four rows: its two binning presets, `deep` and
`default`, and each of them again with the candidate k-mer read filter in front of the assembler.
Every MetaWrap2 row is consolidated with the refiner of release 2.1.8, which is the consolidator
`bin_refinement` runs by default.

Each bar carries both of its run's totals. Its length is the high-quality count, >=70% complete
and <=10% contaminated, and the near-complete count among those same bins, >=90% / <=5%, is drawn
dark inside it, so the subset and the total are read from one bar. Both numbers are printed, the
subset in white inside the dark fill and the total in ink at the end of the light, each falling
just outside its segment when the segment is too narrow to hold it, by measurement. Every count is
per bin, from that bin's own rows; no total is ever a count multiplied by a pass fraction.

a-b, the two real metagenomes, clean MAGs scored by CheckM2 1.1.0 and GUNC 1.1.1 joined per bin.
The four simulated cohorts have a CAMI gold standard, so they carry no estimator panel at all:
where truth exists, only the truth-based count is drawn. c-f, those four cohorts scored by AMBER
against the gold standard, on their own axes in their own panels. No panel mixes the two scorers,
and the two are never summed or averaged. g, h, what each run cost per dataset, wall-clock hours
and CPU-hours, beside the quality panels and never divided into them. Three scopes are drawn as
three marks: a filled point is a whole pipeline, an open circle the consolidation step alone, and
an open diamond the filter, the co-assembly, the binning and the consolidation of one run. The read
quality control every arm shares is held out of all three. The competitor pipelines ran
concurrently on one large shared server, so a wall-clock ratio between two rows is not a speed-up.

The two unfiltered MetaWrap2 rows are 2.1.8 consolidations of an earlier pipeline run: the read QC,
the assembly and the binning were reused and only the consolidation was re-run, which is why their
cost cells in g and h cover the consolidation step alone. The two filtered rows were filtered,
assembled, binned and consolidated in one pass on the four simulated cohorts, so their cost cells
cover those four steps and are ten to twenty times the cells of the row above. Every other row is a
whole pipeline at its own defaults. No arm was dereplicated.

The same rows are drawn in the same order in every panel, so a pipeline sits at one height
throughout and a cell with no measurement keeps its row: it reads "not measured" in grey italic and
never as a zero. The two presets are not a controlled preset comparison, because they do not share
one binning pass; see the note on MW2_DEFAULT below. The filtered deep row and the unfiltered deep
row are not one training budget either: on the four simulated cohorts the filtered row's learned
binners trained on a GPU and the unfiltered row's on a CPU, so the gap between the two there is the
filter and the training together.

Counts and costs are the measurements the tables in docs/benchmarks.md carry. Run this file to
regenerate docs/figures/figure_2.png.
"""

import io
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------------------------
# Datasets
# ---------------------------------------------------------------------------------------------
DATASETS = ["hadza", "fmt", "cami3_toy", "cami2_gi", "cami2_oral", "cami2_skin"]
# A panel's title names its dataset and nothing else. How many samples each dataset has (1, 3, 20,
# 10, 10 and 10 in this order) and what scored it are in the legend.
DATASET_TITLES = {
    "hadza": "Hadza gut (1 sample)",
    "fmt": "Faecal transplant (3 samples)",
    "cami3_toy": "CAMI3 toy (20 samples)",
    "cami2_gi": "CAMI2 gastrointestinal (10 samples)",
    "cami2_oral": "CAMI2 oral (10 samples)",
    "cami2_skin": "CAMI2 skin (10 samples)",
}
# The four cohorts with a CAMI gold standard. The two real metagenomes have none, so they get no
# truth panel at all: those cells do not apply rather than waiting to be measured. A cohort with a
# gold standard carries no estimator panel either, so the four CAMI cohorts appear only in c-f and
# the estimator panels a-b hold the two real metagenomes.
CAMI = ["cami3_toy", "cami2_gi", "cami2_oral", "cami2_skin"]
REAL = ["hadza", "fmt"]

# ---------------------------------------------------------------------------------------------
# Rows: one row per run, in one order used by every panel, seven of them measured and one empty.
# ---------------------------------------------------------------------------------------------
# The four MetaWrap2 rows are two binning presets, `deep` and `default`, each with and without the
# read filter. Their labels say "preset" in full, because `default` also names a consolidator
# setting and three different consolidators have been the `bin_refinement` default across these
# releases. The release and the consolidator are the same on all four rows, the refiner of 2.1.8,
# so they are stated in the docstring and the README caption rather than in four labels wide enough
# to clip the panel letters.
#
# MetaWrap2's refiner, run end to end on these datasets, is not a row here. The counts that exist
# for that method re-consolidate bin sets fixed in advance rather than running a pipeline from
# reads, cover the two real datasets only, and bin their simulated arms from the gold-standard
# assembly instead of their own, so no cell of them belongs on these axes. figure_3.py draws that
# method against the consolidators it is comparable with.
ROWS = [
    "mw2_deep_7010",
    "mw2_deep_filtered",
    "mw2_default",
    "mw2_default_filtered",
    "mw1_e2e",
    "veba",
    "nfcore",
    "aviary",
    "atlas",
]
# mw2_deep_7010 keeps the target in its key because its source columns are that table's 70/10 rows,
# but no row now needs disambiguating by target, so the label names the preset alone.
ROW_LABELS = {
    "mw2_deep_7010": "MetaWrap2 deep preset",
    "mw2_deep_filtered": "MetaWrap2 deep + filter",
    "mw2_default": "MetaWrap2 default preset",
    "mw2_default_filtered": "MetaWrap2 default + filter",
    "mw1_e2e": "MetaWrap1",
    "veba": "VEBA",
    "nfcore": "nf-core/mag",
    "aviary": "Aviary",
    "atlas": "metagenome-ATLAS",
}
MW2_ROWS = ("mw2_deep_7010", "mw2_deep_filtered", "mw2_default", "mw2_default_filtered")
# Three rows depart from the set this comparison holds constant: the deep row's assembly and
# binning are its original run's with only the consolidation re-run, the default row trained a
# learned binner on a GPU, and MetaWrap1 ran its own Trim Galore read QC where every other row
# ran fastp. Each is named in the legend by its arm. No mark is put on a row label for it: a
# footnote symbol beside a tool's name reads as part of the name.

# The >=70% / <=10% runs, one per pipeline: (clean HQ MAGs, the clean near-complete MAGs among
# them, bins, bins failing GUNC). The near-complete count is a subset of the high-quality one,
# every bin of it counted by joining that bin's own CheckM2 and GUNC rows at >=90% / <=5%, never a
# total multiplied by a pass fraction. The deep row's six bin sets were re-consolidated at 2.1.8
# and rescored. Every measured arm assembled
# the same reads with MEGAHIT as one co-assembly and ran otherwise at its own defaults, and every
# output was rescored with CheckM2 1.1.0 and GUNC 1.1.1 joined per bin. MetaWrap2 deep ran
# metaBAT2, SemiBin2 and COMEBin, the `deep` preset's binner set. A GUNC failure is a bin whose own
# row says fail; 11 Aviary bins (6 hadza, 2 fmt, 1 cami2_oral, 2 cami2_skin) carry no verdict and
# are in the denominator of the share printed in g but not among the failures. nf-core/mag has no
# hadza run, so that cell is a gap and not a zero. The four CAMI cohorts keep no estimator panel,
# so their counts here are read only through the AMBER panels.
HQ_RUNS = {
    "hadza": {
        "mw2_deep_7010": (244, 98, 598, 78),
        "veba": (226, 99, 362, 49),
        "nfcore": (153, 63, 212, 24),
        "aviary": (195, 72, 995, 390),
        "atlas": (74, 36, 119, 28),
    },
    "fmt": {
        "mw2_deep_7010": (119, 64, 231, 64),
        "veba": (105, 58, 149, 24),
        "nfcore": (88, 46, 122, 24),
        "aviary": (100, 53, 311, 125),
        "atlas": (35, 16, 70, 27),
    },
    "cami3_toy": {
        "mw2_deep_7010": (118, 87, 450, 87),
        "veba": (108, 82, 145, 25),
        "nfcore": (96, 75, 135, 29),
        "aviary": (111, 71, 317, 66),
        "atlas": (49, 32, 80, 26),
    },
    "cami2_gi": {
        "mw2_deep_7010": (78, 48, 144, 40),
        "veba": (78, 52, 98, 12),
        "nfcore": (68, 46, 89, 12),
        "aviary": (73, 46, 138, 29),
        "atlas": (40, 33, 49, 6),
    },
    "cami2_oral": {
        "mw2_deep_7010": (88, 48, 164, 41),
        "veba": (84, 52, 102, 8),
        "nfcore": (64, 44, 89, 13),
        "aviary": (74, 45, 157, 43),
        "atlas": (32, 21, 48, 12),
    },
    "cami2_skin": {
        "mw2_deep_7010": (70, 37, 177, 72),
        "veba": (60, 43, 97, 22),
        "nfcore": (60, 34, 82, 15),
        "aviary": (56, 34, 155, 47),
        "atlas": (29, 18, 41, 9),
    },
}

# Runs of these same six bin sets at a >=90% / <=5% target are not drawn. Every pipeline here has
# one row per preset, so a second row for a second target of one arm would be the only place in the
# figure where one bin set was read twice.

# The `default` preset rows: one MEGAHIT co-assembly per dataset and one binning pass, with the
# learned binners trained on a GPU. MetaWrap2 deep in this figure trained SemiBin2 and COMEBin on a
# CPU and COMEBin stopped early near epoch 113. A learned binner trained on a GPU and the same
# binner trained on a CPU do not return the same bins, and whether that difference exceeds
# run-to-run variation is not established, so these two rows are not on one training budget and are
# not a preset comparison.
# Measured at 2.1.8, replacing the 2.1.2 cells this row carried, which were a floor rather than a
# measurement of the shipping default: 2.1.2's bin_refinement default is the MetaWrap1
# consolidation method and 2.1.8's is the refiner. Same reads, same MEGAHIT co-assembly and same
# scoring as every other row; what changed is the consolidator. The effect is large and runs both
# ways: the refiner admits candidates on sequence novelty with no quality gate, so the arm returns
# two to four times the bins, and the clean count can fall while the truth-scored count rises.
MW2_DEFAULT = {
    "hadza": (180, 57, 485, 80),
    "fmt": (85, 38, 191, 61),
    "cami3_toy": (103, 74, 286, 100),
    "cami2_gi": (80, 43, 152, 42),
    "cami2_oral": (81, 44, 163, 45),
    "cami2_skin": (68, 37, 173, 70),
}

# The shipping default run again with the candidate k-mer read filter in front of the assembler,
# every other setting of the row above held: 2.1.8, same reads, same MEGAHIT co-assembly settings,
# same central CheckM2 and GUNC scoring, same per-bin counting rule. Against the unfiltered default
# row this is +18 clean HQ and +28 clean NC on the Hadza sample and +6 and +13 on the
# faecal-transplant series, both above this benchmark's +-4 noise floor, so filtering helps the
# default preset on both real datasets. It does not reach the unfiltered deep row (244 and 119).
# Two departures travel with this row and are the reason it carries no cost cell. Its filtered
# reads and co-assembly are the read-filtering benchmark's own `mw2norm_a10` arm, taken by sha256
# rather than re-filtered, because the filter build measured there lacked the flag; and its binning
# and refinement ran on a different machine from every other row here. The counts are unaffected by
# either: the bin set reproduced the source arm's 472 bins with identical CheckM2 completeness and
# contamination on every bin, the only movement being GUNC's own CSS on 10 of 472 bins by at most
# 0.04, which flips no pass and moves no count. The cost of those two runs is not comparable at
# all, and the filter and assembly terms were never measured there, so both cost panels carry a gap
# for them rather than a partial sum. The four simulated cohorts were filtered, assembled, binned
# and consolidated in one campaign that timed every step, so they do carry cost cells; see the cost
# block below. Those four cohorts have a gold standard, so their counts are in the AMBER block.
MW2_DEFAULT_FILTERED = {"hadza": (198, 85, 472, 91), "fmt": (91, 51, 191, 62)}

# The deep preset with the same filter in front of the assembler, same provenance and the same two
# departures as the row above on these two datasets, so its real-dataset cost cells are absent for
# the same reason. The two datasets disagree on the high-quality tier, so no general claim is made
# from them:
#   fmt   127 / 81 against 119 / 64 unfiltered:  +8 clean HQ, +17 clean NC, 12 fewer bins
#   hadza 235 / 115 against 244 / 98 unfiltered: -9 clean HQ, +17 clean NC, 9 fewer bins
# -9 is outside this comparison's +-4 floor, so the Hadza deep arm is a real loss on clean HQ while
# gaining as much near-complete as the other. The arm also returns 97 bins failing GUNC against the
# unfiltered row's 78, and a chimera admitted at >=70% / <=10% costs a high-quality bin while never
# having been a candidate at >=90% / <=5%, which is the shape that moves the two tiers in opposite
# directions. No mechanism is established.
# Across all four filtered arms on the real datasets the near-complete tier gains every time, +28,
# +17, +13 and +17, and the high-quality tier gains on three and loses on one. The filter is
# therefore not claimed to improve the deep preset. This row's four simulated cohorts are a
# separate campaign of the same arm definition and are in the AMBER block below; those four
# trained their learned binners on a GPU.
MW2_DEEP_FILTERED = {"fmt": (127, 81, 219, 43), "hadza": (235, 115, 589, 97)}

# The MetaWrap1 arm (clean HQ, clean NC, bins). It has no CPU-hour record, so it has no cost cell
# in g or h; that is an absent measurement and not a zero. This arm ran its own Trim Galore read QC
# where every other arm ran fastp, a departure marked on the row.
MW1_E2E = {
    "hadza": (236, 77, 273, None),
    "fmt": (88, 45, 104, None),
    "cami3_toy": (82, 51, 106, None),
    "cami2_gi": (65, 40, 76, None),
    "cami2_oral": (75, 51, 90, None),
    "cami2_skin": (50, 27, 65, None),
}

# MetaWrap2's refiner has no table here. The counts that exist for that method are a
# re-consolidation of bin sets fixed in advance, on the two real datasets only, taken after
# dereplicating that method's own output where no arm drawn here was dereplicated, and scored
# separately; its simulated arms were binned from the gold-standard assembly rather than their own.
# None of that is an end-to-end run of the six datasets, so none of it belongs on these axes.
# figure_3.py draws it against the consolidators it is comparable with.

# The deep arm's four truth cells are the genome-relative pair of its re-consolidation, and which
# of the two denominators this column uses was settled by measurement: the
# arm reported both, genome-relative 91/60, 77/51, 75/45 and 63/38 against assembly-relative
# 101/77, 91/63, 96/70 and 82/58, a gap of 10 to 19 bins, while the published counts of every other
# row are a single column whose denominator this repository does not record. Two competing arms were
# then re-scored both ways on one cohort: genome-relative reproduces VEBA's published 70 and 47 and
# metagenome-ATLAS's 35 and 21 exactly, and assembly-relative misses both. So this column is
# genome-relative, and a cell of it may never be read against an assembly-relative count.
# Truth-based counts per run, (high-quality bins, the near-complete bins among them), scored by
# AMBER 2.0.7 against a per-arm contig-to-genome map built by aligning that arm's assembly to
# CAMI's pooled gold standard. Each arm's two tiers come from that arm's one run and are not a
# second run at a second target. These are a second scorer of the same bins, never a correction of
# the CheckM2 counts in a-b.
#
# The two filtered rows carry these four cohorts from eight runs at 2.1.8 with the filter at
# alpha = 1.0 and the learned binners trained on a GPU, filtered, assembled, binned and
# consolidated in one campaign. Each arm's gold standard was built from that arm's own assembly
# against CAMI's pooled gold standard, the same per-arm map every other cell here uses, and the
# scored count equals the delivered bin count on all eight runs, so no cell is a count over a short
# denominator. The filtered default row is the same arm as the unfiltered default row above it with
# the filter added and the same training budget, so that pair is clean. The filtered deep row
# trained on a GPU where the unfiltered deep row trained on a CPU, so the gap between those two,
# +17, +12, +27 and +20 high-quality bins, is the filter and the training together and neither
# alone.
AMBER = {
    "cami3_toy": {
        "mw2_deep_7010": (91, 60),
        "mw2_deep_filtered": (108, 82),
        "mw2_default": (99, 62),
        "mw2_default_filtered": (101, 61),
        "mw1_e2e": (66, 25),
        "veba": (81, 48),
        "nfcore": (84, 54),
        "aviary": (90, 53),
        "atlas": (45, 20),
    },
    "cami2_gi": {
        "mw2_deep_7010": (77, 51),
        "mw2_deep_filtered": (89, 73),
        "mw2_default": (91, 65),
        "mw2_default_filtered": (92, 68),
        "mw1_e2e": (55, 27),
        "veba": (70, 47),
        "nfcore": (66, 40),
        "aviary": (67, 42),
        "atlas": (35, 21),
    },
    "cami2_oral": {
        "mw2_deep_7010": (75, 45),
        "mw2_deep_filtered": (102, 74),
        "mw2_default": (97, 66),
        "mw2_default_filtered": (93, 67),
        "mw1_e2e": (64, 37),
        "veba": (69, 36),
        "nfcore": (61, 41),
        "aviary": (58, 32),
        "atlas": (33, 16),
    },
    "cami2_skin": {
        "mw2_deep_7010": (63, 38),
        "mw2_deep_filtered": (83, 58),
        "mw2_default": (82, 53),
        "mw2_default_filtered": (81, 44),
        "mw1_e2e": (45, 14),
        "veba": (50, 32),
        "nfcore": (52, 23),
        "aviary": (48, 27),
        "atlas": (30, 10),
    },
}

# Costs. Two quantities, wall-clock hours and CPU-hours, and three scopes drawn as three marks: a
# filled point is a whole pipeline from reads to bins, an open circle is the consolidation step of
# one, and an open diamond is the filter, the co-assembly, the binning and the consolidation of
# one. The read quality control every arm shares is held out of all three. The README caption names
# each mark.
#
# Whole-pipeline CPU-hours are summed over a run's stages and attempts. A lower-bound mark means
# work that was done but carries no CPU record, or a run that had not finished. nf-core/mag's hadza
# cell counts each unique (hash, name) once, 1,591.65 CPU-hours; summing resumed task records
# instead double-counts cached work.
#
# The MetaWrap2 rows are steps, not pipelines, because the read QC and the MEGAHIT co-assembly are
# held constant across every arm of this figure and were reused rather than re-run:
#   deep (§)     the 2.1.8 re-consolidation of its own three binner outputs, measured by the run
#                that produced the counts in a-f. Consolidation alone.
#   default      its consolidation at 2.1.8, from the same run's per-step records. Both MetaWrap2
#                rows are the consolidation step and nothing else, so the two are comparable with
#                each other: the deep preset's pool is built from three binners' bins and the
#                default's from two, so the deep row costs more. Their binning steps are not in
#                these cells and do not run the same way round: the deep preset adds COMEBin, and
#                the default arm's binning measured 30.2 CPU-hours on the Hadza sample against its
#                23.5 for consolidation. A row of this panel is not a preset's total.
#   the two filtered rows
#                the filter pass, the co-assembly of the kept reads, the binning and the
#                consolidation of one run, on the four simulated cohorts only. The two real
#                datasets have no cost cell on either filtered row, for the reasons in the count
#                blocks above, so each row reads four of six.
# MetaWrap1 (‡) has no cost record of its own and keeps a stub in both panels.
# Peak resident memory is measured for five of the nine rows and is in docs/benchmarks.md rather
# than in this figure, which carries the two time quantities.
# Order throughout: hadza, fmt, cami3_toy, cami2_gi, cami2_oral, cami2_skin.
STEP_SCOPE = {"mw2_deep_7010", "mw2_default", "mw1_e2e"}
#: Rows measured from the filter pass through consolidation, with the shared read quality control
#: left out. Neither of the other two scopes fits them, so they take a third mark, an open diamond:
#: open because the row is not a whole pipeline, and a diamond rather than a circle because it is
#: four steps where the two unfiltered MetaWrap2 rows are the consolidation step alone. A cell of
#: one of these rows is ten to twenty times a cell of the row above it, so the two are not a
#: filtered-against-unfiltered cost comparison.
FILTERED_SCOPE = {"mw2_deep_filtered", "mw2_default_filtered"}
#: Cells that are an estimate rather than this comparison's own measurement, drawn with the light
#: shade inside the mark. MetaWrap1's two cells are its refinement step in a separate MetaWrap1
#: run of these same two datasets, timed with the same instrument every other cell here uses: 16.7
#: CPU-hours over 1.3 wall hours on the Hadza sample and 15.7 over 1.8 on the faecal-transplant
#: series. That arm is MetaWrap1 on the same reads with three binners into its own consolidation,
#: but on its own assembly, and it returned 186 and 87 bins where the row drawn here returned 273
#: and 104, so these cells are the right order of magnitude for this row and are not its own
#: measurement. The MetaWrap1 arm of this comparison was never timed, and the four simulated
#: cohorts have no estimate of this kind either.
ESTIMATE = {("mw1_e2e", "hadza"), ("mw1_e2e", "fmt")}
CPU_H = {
    "mw2_deep_7010": [43.04, 23.13, 30.62, 14.47, 15.19, 17.62],
    "mw2_deep_filtered": [None, None, 161.12, 124.85, 140.87, 161.05],
    "mw2_default": [23.46, 10.93, 12.93, 8.54, 7.73, 9.13],
    "mw2_default_filtered": [None, None, 99.49, 96.17, 90.14, 90.18],
    "mw1_e2e": [16.7, 15.7, None, None, None, None],
    "veba": [638.6, 158.6, 333.8, 203.8, 217.2, 196.5],
    "nfcore": [1591.65, 1422.8, 2135.2, 1459.9, 1494.2, 1642.8],
    "aviary": [432.4, 293.3, 281.4, 298.4, 264.5, 247.0],
    "atlas": [202.8, 96.0, 163.1, 132.7, 122.3, 116.4],
}
WALL_H = {
    # The MetaWrap2 rows, measured with the quality cells of the same runs. The filter pass is
    # near-serial, so it is a larger share of the filtered rows' wall clock than of their
    # CPU-hours.
    "mw2_deep_7010": [2.0008, 1.1164, 1.3575, 0.5736, 0.6473, 0.7811],
    "mw2_deep_filtered": [None, None, 13.46, 7.22, 7.95, 9.44],
    "mw2_default": [0.446, 0.364, 0.447, 0.297, 0.252, 0.287],
    "mw2_default_filtered": [None, None, 10.26, 5.70, 5.40, 5.98],
    "mw1_e2e": [1.30, 1.76, None, None, None, None],
    # The three competitor pipelines that kept per-stage cost records, summed over the stages and
    # attempts of a run in the same way its CPU-hours are summed and from the same records, so
    # these wall-clock sums are the CPU-hour cells' companion and not a second measurement. They
    # are serial sums on a shared server, contention included, so a ratio between two rows is not
    # a speed-up.
    "veba": [30.44, 10.59, 20.83, 11.65, 13.38, 12.89],
    # nf-core/mag keeps no per-stage cost record; its cost comes from its own Nextflow execution
    # traces, which hold a submit time and a duration per task but no total. Elapsed time per
    # attempt is therefore max(submit + duration) - min(submit) over that attempt's uncached
    # tasks, summed over the attempts of a dataset, which are sequential in time. The same traces
    # reproduce five of the six CPU-hour cells to the decimal (1,422.8, 2,135.2, 1,459.9, 1,494.2
    # and 1,642.8), which is what makes the wall-clock sums beside them usable. A CACHED trace row
    # re-reports the original task's realtime and %cpu, so summing resumed traces counts the same
    # work twice; each unique (hash, name) is counted once. Counted that way, 4 of the 15 Hadza
    # traces hold uncached work and their elapsed times sum to 70.38 hours over
    # 10 + 11 + 3 + 41 = 65 unique tasks, the same 65 behind the CPU-hour cell.
    "nfcore": [70.38, 50.47, 61.43, 68.72, 69.19, 74.43],
    "aviary": [23.89, 11.88, 9.74, 6.89, 5.78, 6.34],
    "atlas": [12.07, 8.08, 7.72, 5.50, 5.02, 4.97],
}
#: Cells that are lower bounds rather than measurements, drawn as a right-pointing open mark:
#: Aviary's hadza run has one aborted assembly attempt recorded with no CPU time.
LOWER_BOUND = {("aviary", "hadza")}

# ---------------------------------------------------------------------------------------------
# Style
# ---------------------------------------------------------------------------------------------
BLUE, BLUE_LIGHT = "#2b6cb0", "#90cdf4"
OTHER, OTHER_LIGHT = "#8a7a66", "#e4ddd3"
INK, NOTE, GRID = "#1a202c", "#4a5568", "#e2e8f0"
GAP_INK = "#718096"
COLOURS = {r: (BLUE, BLUE_LIGHT) if r in MW2_ROWS else (OTHER, OTHER_LIGHT) for r in ROWS}
# Bold row labels: MetaWrap2's own rows, including the one with no bar.
BOLD_ROWS = set(MW2_ROWS)
# One wording for an absent measurement, used in every panel.
GAP = "not measured"

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 7,
        "axes.titlesize": 7,
        "axes.labelsize": 6.5,
        "xtick.labelsize": 6.0,
        "ytick.labelsize": 6.0,
        "legend.fontsize": 6.0,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.0,
        "ytick.major.size": 0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
    }
)
BAR_H = 0.66
# Every panel of the figure holds the same nine rows on the same value axis geometry, so that all
# nine are the same height and one row is the same pitch everywhere. The top margin is the wider of
# the two because the cost panel draws its estimate line above its first row; the other panels are
# padded to the same span rather than drawn shorter, so no block has to stretch.
Y_TOP, Y_BOTTOM = -0.70, len(ROWS) - 0.60


def row_axis(ax):
    """The one row geometry, applied by every panel."""
    ax.set_ylim(Y_BOTTOM, Y_TOP)


def panel_letter(ax, letter, dx=0.0):
    """Letter at the left edge of the panel including its tick labels, level with the title.

    dx pulls the letter further left on a panel that carries no y tick labels, where the panel's
    own left edge is also where its title starts.
    """
    fig = ax.figure
    bb = ax.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())
    fig.text(
        bb.x0 + dx,
        ax.get_position().y1 + 0.004,
        letter,
        fontsize=8.5,
        fontweight="bold",
        ha="left",
        va="bottom",
    )


def gap_text(ax, x, y, text=GAP, size=5.4, ha="left"):
    """The one treatment for a cell with no measurement: no bar, the words in grey italic."""
    return ax.text(x, y, text, ha=ha, va="center", fontsize=size, color=GAP_INK, style="italic")


NUM = 5.6  # one size for every count printed in or beside a bar


def bar_style(row, tier):
    """Fill only.

    A run that departs from the held-constant set is marked by the dagger on its row label. The
    hatch that once marked it as well encoded the same fact, and with the figure's key removed
    nothing on the page said what it meant, so it was dropped. The legend spells the daggers out.
    """
    dark, light = COLOURS[row]
    return {"color": dark if tier == "nc" else light}


def seg_px(ax, x0, x1):
    """Width of the data interval [x0, x1] in pixels."""
    return ax.transData.transform((x1, 0))[0] - ax.transData.transform((x0, 0))[0]


def text_px(ax, renderer, text, size=NUM):
    """Width of a string in pixels, measured rather than estimated."""
    t = ax.text(0, 0, text, fontsize=size)
    width = t.get_window_extent(renderer).width
    t.remove()
    return width


def px_to_data(ax, px):
    """A pixel width expressed in this axis's data units."""
    x0 = ax.transData.transform((0, 0))[0]
    return ax.transData.inverted().transform((x0 + px, 0))[0]


def truncated_axis(ax, lowest, highest, headroom=0.16):
    """Scale a count axis to its own panel and mark that it does not start at zero.

    The same rule and the same glyph as Figure 3, so the two figures read alike. The lower limit
    is one tick step below the smallest value drawn in the panel, the smallest near-complete
    count included: step 10 where the panel spans 60 counts or more and 5 below that, floored to
    a multiple of the step after 10% of the span is taken off the smallest value. Where that
    computes to zero or less the panel keeps its zero and gets no glyph. The ticks start clear of
    the left edge so the break glyph has the corner to itself. Under truncation bar length is no
    longer proportional to the count, which the note above the panels states, and a difference of
    a few MAGs becomes visible. Both counts are printed in every bar, so no value depends on
    reading a length.

    headroom is the share of the drawn span left clear to the right of the longest bar, as a
    fraction of that span, which leaves room for a count that did not fit inside its bar.
    """
    rng = highest - lowest
    step = 10.0 if rng >= 60 else 5.0
    lo = max(0.0, math.floor((lowest - 0.10 * rng) / step) * step)
    hi = highest + headroom * (highest - lo)
    ax.set_xlim(lo, hi)
    # a truncated axis keeps its left corner clear for the break glyph; an axis that really does
    # start at zero keeps its zero tick, so the two cases cannot be confused
    first = lo + 0.04 * (hi - lo) if lo > 0 else -1.0
    ticks = [t for t in ax.get_xticks() if first < t <= highest]
    ax.set_xticks(ticks)
    ax.set_xticklabels(["%d" % t for t in ticks])
    if lo > 0:
        axis_break(ax)
    return lo


def axis_break(ax):
    """Two slashes through the left end of the value axis, the usual broken-axis glyph."""
    ax.plot(
        [0.013, 0.044],
        [0, 0],
        transform=ax.transAxes,
        color="white",
        lw=1.6,
        clip_on=False,
        zorder=11,
        solid_capstyle="butt",
    )
    for x in (0.016, 0.038):
        ax.plot(
            [x - 0.008, x + 0.008],
            [-0.055, 0.016],
            transform=ax.transAxes,
            color=INK,
            lw=0.7,
            clip_on=False,
            zorder=12,
            solid_capstyle="butt",
        )


def two_tier_bar(ax, renderer, y, hq, nc, row, lo, best_hq=False, best_nc=False):
    """One run: the high-quality total as the bar, its near-complete subset dark inside it.

    Both counts are printed, and both follow the house rule for a number inside a bar: hard
    against the inside of that segment's right-hand end, never centred. The near-complete count
    sits inside the end of the dark segment and the high-quality total inside the end of the
    light one. Either falls immediately outside its own segment's end, still reading left to
    right, when the segment is too narrow to hold it, decided by measuring the string against the
    segment rather than by any rule about which rows are small. Where the two counts are equal the
    dark segment reaches the bar's end and the total prints outside it, which is the result that
    every clean MAG that run keeps is near-complete and not a drawing fault.

    *best_hq* and *best_nc* bold that count where it is the highest of its tier in this panel,
    which is Figure 3's convention: the eye finds the leader without the row order having to be a
    ranking. A tie bolds every row that holds the leading value.

    Returns the rightmost data coordinate the bar and its two counts occupy, so a caller that
    wants to label the bar can start clear of them.
    """
    nc_weight = "bold" if best_nc else "normal"
    hq_weight = "bold" if best_hq else "normal"
    dark = COLOURS[row][0]
    # both segments start at the panel's left edge, which the axis break says is not zero: dark
    # to the near-complete count, light on from there to the high-quality total
    ax.barh(y, nc - lo, left=lo, height=BAR_H, **bar_style(row, "nc"))
    if hq > nc:
        ax.barh(y, hq - nc, left=nc, height=BAR_H, **bar_style(row, "hq"))
    # pad is the inset from a segment's own end, gap the clearance the high-quality total keeps
    # from the near-complete count, both in points at the figure's own scale: small enough that a
    # count stays inside wherever it fits, which the house rule prefers.
    pad_px, gap_px = 3.0, 5.0
    nc_px, hq_px = text_px(ax, renderer, str(nc)), text_px(ax, renderer, str(hq))
    # the near-complete subset: white on the dark fill, or just past it in the fill's own colour,
    # so it can never be mistaken for the high-quality total printed in ink. The white count gets
    # a stroke of the fill colour, which is invisible on a plain fill and kept because it costs
    # nothing and guards the contrast if a fill is ever lightened.
    if nc_px + 2 * pad_px <= seg_px(ax, lo, nc):
        ax.text(
            nc - px_to_data(ax, pad_px),
            y,
            str(nc),
            ha="right",
            va="center",
            fontsize=NUM,
            color="white",
            zorder=3,
            fontweight=nc_weight,
            path_effects=[pe.withStroke(linewidth=1.8, foreground=dark)],
        )
        free_from = nc
    else:
        # outside its own segment it sits on the light fill, where the dark fill colour alone is
        # too close to it, so the glyphs carry a white stroke
        free_from = nc + px_to_data(ax, pad_px + nc_px)
        ax.text(
            nc + px_to_data(ax, pad_px),
            y,
            str(nc),
            ha="left",
            va="center",
            fontsize=NUM,
            color=dark,
            zorder=3,
            fontweight=nc_weight,
            path_effects=[pe.withStroke(linewidth=1.8, foreground="white")],
        )
    # the high-quality total: in ink inside the light segment's end where it fits clear of the
    # near-complete count, otherwise outside the bar and clear of it there. The clearance it needs
    # from the near-complete count is the wider gap, because both numbers now sit hard against
    # the right of their own segment and the two ends are what separates them.
    if hq_px + pad_px + gap_px <= seg_px(ax, free_from, hq):
        ax.text(
            hq - px_to_data(ax, pad_px),
            y,
            str(hq),
            ha="right",
            va="center",
            fontsize=NUM,
            color=INK,
            zorder=3,
            fontweight=hq_weight,
        )
        return hq
    # free_from is the right edge of the near-complete count where that one also went
    # outside, so the total clears it by the same gap it would keep inside the bar
    x = max(hq + px_to_data(ax, pad_px), free_from + px_to_data(ax, gap_px))
    ax.text(
        x,
        y,
        str(hq),
        ha="left",
        va="center",
        fontsize=NUM,
        color=INK,
        zorder=3,
        fontweight=hq_weight,
    )
    return x + px_to_data(ax, hq_px)


def row_label(row):
    """One row's label: the run, and nothing else. Caveats belong to the legend."""
    return ROW_LABELS[row]


def row_ticks(ax):
    """The runs as y tick labels, in the figure's one row order, MetaWrap2's rows in bold.

    Every panel carries its own labels rather than borrowing a neighbour's, so that a panel can be
    read on its own and a row that a panel cannot measure is still named where it stands.
    """
    ax.set_yticks(range(len(ROWS)))
    ax.set_yticklabels([row_label(k) for k in ROWS], fontsize=5.8)
    for lab, row in zip(ax.get_yticklabels(), ROWS):
        if row in BOLD_ROWS:
            lab.set_fontweight("bold")


def checkm2_cells(ds):
    """(clean HQ, clean NC, bins, chimera failures) per row, None where there is no run.

    The near-complete count is the subset of that same run's high-quality MAGs. A chimera failure
    count of None is a cell the run's table does not carry, which is drawn as a gap.
    """
    cells = {r: None for r in ROWS}
    cells.update(HQ_RUNS[ds])
    cells["mw2_default"] = MW2_DEFAULT[ds]
    cells["mw2_deep_filtered"] = MW2_DEEP_FILTERED.get(ds)
    cells["mw2_default_filtered"] = MW2_DEFAULT_FILTERED.get(ds)
    cells["mw1_e2e"] = MW1_E2E[ds]
    return cells


def dataset_panel(ax, renderer, ds, xlabel):
    """One real dataset, one bar per run, clean MAGs by CheckM2 with GUNC joined per bin.

    The count axis is scaled to this panel alone and starts above zero where the rule says it
    helps. The chimera check is no longer here: with no zero on the panel a bar cannot grow
    leftward from one, so the share each run lets through has its own panel.

    Every one of the nine rows has a bar on both real datasets. A row that loses its run keeps its
    place and reads as the one stub this figure uses for a measurement not made.
    """
    cells = checkm2_cells(ds)
    drawn = [c for c in cells.values() if c is not None]
    lo = truncated_axis(ax, min(c[1] for c in drawn), max(c[0] for c in drawn))
    top_hq, top_nc = max(c[0] for c in drawn), max(c[1] for c in drawn)
    row_axis(ax)
    for y, row in enumerate(ROWS):
        cell = cells[row]
        if cell is None:
            gap_text(ax, lo + (ax.get_xlim()[1] - lo) * 0.04, y)
            continue
        two_tier_bar(
            ax,
            renderer,
            y,
            cell[0],
            cell[1],
            row,
            lo,
            best_hq=cell[0] == top_hq,
            best_nc=cell[1] == top_nc,
        )
    row_ticks(ax)
    ax.xaxis.grid(True, color=GRID, lw=0.4)
    ax.set_axisbelow(True)
    ax.set_title(DATASET_TITLES[ds], loc="left", pad=2.5)
    if xlabel:
        ax.set_xlabel("clean MAGs (CheckM2 with GUNC)", labelpad=1)


def amber_panel(ax, renderer, ds, xlabel):
    """One synthetic cohort, the same runs scored by AMBER against the CAMI gold standard.

    The same two-tier bar as a-b, read off this scorer's own counts. No chimera bar and no CheckM2
    mark: the chimera check is the other scorer's measurement and this panel carries one scorer.
    These four cohorts have a gold standard, so this is the only count drawn for them.

    Every one of these panels carries its own arm labels, as a and b do, so no panel is read by
    tracking a row across to a neighbour. xlabel names the unit under the bottom panel of each
    column of the grid, as a and b name it under theirs.
    """
    vals = AMBER[ds]
    # Each panel is scaled to its own data, by the same rule as a-b. Under truncation the four
    # cohorts no longer share one axis, so they can be compared across panels only by their
    # printed counts.
    drawn = [v for v in vals.values() if v is not None]
    lo = truncated_axis(ax, min(v[1] for v in drawn), max(v[0] for v in drawn))
    top_hq, top_nc = max(v[0] for v in drawn), max(v[1] for v in drawn)
    row_axis(ax)
    for y, row in enumerate(ROWS):
        cell = vals.get(row)
        if cell is None:
            gap_text(ax, lo + (ax.get_xlim()[1] - lo) * 0.04, y)
            continue
        two_tier_bar(
            ax,
            renderer,
            y,
            cell[0],
            cell[1],
            row,
            lo,
            best_hq=cell[0] == top_hq,
            best_nc=cell[1] == top_nc,
        )
    row_ticks(ax)
    ax.xaxis.grid(True, color=GRID, lw=0.4)
    ax.set_axisbelow(True)
    ax.set_title(DATASET_TITLES[ds], loc="left", pad=2.5)
    if xlabel:
        ax.set_xlabel("AMBER bins", labelpad=1)


def cost_panel(ax, table, title, xlabel, xlim, ticks, ticklabels, fmt):
    """One cost quantity per dataset for each run, one point per dataset.

    A filled point is a whole pipeline, an open circle the consolidation step of one, and an open
    diamond the filter, co-assembly, binning and consolidation of one. A right-pointing open mark
    is a lower bound, not a measurement. A row with no record keeps its place and reads as a gap,
    never as a zero.
    """
    for y, row in enumerate(ROWS):
        cells = [(v, ds) for v, ds in zip(table.get(row) or [], DATASETS) if v is not None]
        if not cells:
            gap_text(ax, xlim[0] * 1.08, y)
            continue
        vals = [v for v, _ in cells]
        dark, light = COLOURS[row]
        step = row in STEP_SCOPE
        ax.plot(
            [min(vals), max(vals)], [y, y], color=light, lw=4.0, solid_capstyle="round", zorder=1
        )
        bound = [v for v, ds in cells if (row, ds) in LOWER_BOUND]
        est = [v for v, ds in cells if (row, ds) in ESTIMATE and (row, ds) not in LOWER_BOUND]
        plain = [v for v, ds in cells if (row, ds) not in LOWER_BOUND and (row, ds) not in ESTIMATE]
        if row in FILTERED_SCOPE:
            ax.scatter(
                plain,
                [y] * len(plain),
                s=19,
                marker="D",
                facecolors="white",
                edgecolors=dark,
                linewidths=0.8,
                zorder=3,
            )
        elif step:
            ax.scatter(
                plain,
                [y] * len(plain),
                s=15,
                facecolors="white",
                edgecolors=dark,
                linewidths=0.8,
                zorder=3,
            )
        else:
            ax.scatter(plain, [y] * len(plain), s=13, color=dark, zorder=3, lw=0)
        ax.scatter(
            est, [y] * len(est), s=15, facecolors=light, edgecolors=dark, linewidths=0.8, zorder=3
        )
        ax.scatter(
            bound,
            [y] * len(bound),
            s=22,
            marker=">",
            facecolors="white",
            edgecolors=dark,
            linewidths=0.8,
            zorder=3,
        )
        label = fmt % (min(vals), max(vals))
        if len(cells) < len(DATASETS):
            label += " (%d of %d)" % (len(cells), len(DATASETS))
        ax.text(
            max(vals) * 1.24,
            y,
            label,
            ha="left",
            va="center",
            fontsize=6.0,
            color=INK if row in MW2_ROWS else NOTE,
        )
    ax.set_xscale("log")
    ax.set_xlim(*xlim)
    ax.set_xticks(ticks)
    ax.set_xticklabels(ticklabels)
    ax.xaxis.grid(True, color=GRID, lw=0.4)
    ax.set_axisbelow(True)
    row_ticks(ax)
    row_axis(ax)
    ax.set_xlabel(xlabel, labelpad=1)
    ax.set_title(title, loc="left", pad=2.5)


# ---------------------------------------------------------------------------------------------
# Layout, in figure fractions of a 7.09 inch wide page. Four rows of panels in three blocks, two
# estimator panels, four truth panels and two strips, with no banner text over any of them: a
# panel's own short title names its dataset or its quantity, its axis label names the quantity and
# the instrument, and everything else a reader needs is in the README caption.
# Every one of the eight panels is on one geometry, two columns of equal width with a label column
# of equal width in front of each, so that all four rows line up and every panel carries its own
# arm labels. Each panel is 1.537 inches tall for its nine rows, a pitch of 0.171 inch per row,
# and that is the pitch everywhere. The four truth panels are a two-by-two grid rather than one row
# of four: in a row of four each was 1.3 inches of bar width and only the leftmost could carry
# labels. Stacking all six count panels full width would read as well and would put the figure past
# 290 mm, so the two columns are what fits a page.
# ---------------------------------------------------------------------------------------------
# No key: every panel labels its own rows.
FIG_W, FIG_H = 7.09, 7.785
# The row-label column holds the widest label, "MetaWrap2 default + filter", with the panel
# letter above its left end. COL_WSPACE is set so that the gap between the two columns of panels
# holds the right-hand column's label column at the same width.
COL_LEFT, COL_RIGHT = 0.1693, 0.99
COL_WSPACE = 0.5196
CHECKM2_BLOCK = (0.9717, 0.7743)  # top and bottom of the two per-dataset panels
AMBER_BLOCK = (0.7229, 0.2893)  # top and bottom of the four truth panels
STRIP_BLOCK = (0.2379, 0.0405)  # top and bottom of the two cost strips
# The gap between the two rows of truth panels, as a fraction of one panel's height: the top row's
# tick labels and break glyph below, the bottom row's title and panel letter above.
AMBER_HSPACE = 0.1957


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    fig = plt.figure(figsize=(FIG_W, FIG_H))

    gs = fig.add_gridspec(
        1,
        2,
        left=COL_LEFT,
        right=COL_RIGHT,
        top=CHECKM2_BLOCK[0],
        bottom=CHECKM2_BLOCK[1],
        wspace=COL_WSPACE,
    )
    renderer = fig.canvas.get_renderer()
    for i, ds in enumerate(REAL):
        ax = fig.add_subplot(gs[0, i])
        dataset_panel(ax, renderer, ds, xlabel=True)
        panel_letter(ax, "ab"[i])

    # two by two, filled left to right and top to bottom. Each panel carries its own arm labels.
    gs2 = fig.add_gridspec(
        2,
        2,
        left=COL_LEFT,
        right=COL_RIGHT,
        top=AMBER_BLOCK[0],
        bottom=AMBER_BLOCK[1],
        wspace=COL_WSPACE,
        hspace=AMBER_HSPACE,
    )
    for i, ds in enumerate(CAMI):
        ax = fig.add_subplot(gs2[i // 2, i % 2])
        amber_panel(ax, renderer, ds, xlabel=i // 2 == 1)
        panel_letter(ax, "cdef"[i])

    gs3 = fig.add_gridspec(
        1,
        2,
        left=COL_LEFT,
        right=COL_RIGHT,
        top=STRIP_BLOCK[0],
        bottom=STRIP_BLOCK[1],
        wspace=COL_WSPACE,
    )
    ax = fig.add_subplot(gs3[0, 0])
    cost_panel(
        ax,
        WALL_H,
        "Wall clock",
        "wall-clock hours per dataset (log scale)",
        (0.15, 150),
        [1, 10, 100],
        ["1", "10", "100"],
        "%.1f-%.1f",
    )
    panel_letter(ax, "g")
    ax = fig.add_subplot(gs3[0, 1])
    cost_panel(
        ax,
        CPU_H,
        "CPU-hours",
        "CPU-hours per dataset (log scale)",
        (5, 9000),
        [10, 100, 1000],
        ["10", "100", "1,000"],
        "%.0f-%.0f",
    )
    panel_letter(ax, "h")

    out = os.path.join(here, "..", "..", "docs", "figures", "figure_2.png")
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
