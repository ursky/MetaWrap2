"""plot_binning_results draws a figure for the bin sets that break its label layout.

bin_refinement runs this without ``check=False``, so anything raised here fails the step after the
binning itself has succeeded.
"""

import os
import subprocess
import sys

from metawrap2.checkm import STATS_HEADER

#: The script does its work at import time from ``sys.argv``, so its helpers cannot be imported
#: and the two claims about its label layout are checked against the source instead.
SOURCE = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "src",
    "metawrap2",
    "scripts",
    "plot_binning_results.py",
)


def _source():
    with open(SOURCE) as fh:
        return fh.read()


def _stats(path, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(STATS_HEADER) + "\n")
        fh.writelines(
            "bin.%d\t%s\t%s\t0.5\troot\t10000\t2000000\n" % (i, comp, cont)
            for i, (comp, cont) in enumerate(rows)
        )
    return str(path)


def _plot(tmp_path, comp, cont, stats):
    env = dict(os.environ, MPLBACKEND="Agg")
    return subprocess.run(
        [sys.executable, "-m", "metawrap2.scripts.plot_binning_results", comp, cont, *stats],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


def test_an_empty_bin_set_does_not_stop_the_plot(tmp_path):
    # The empty set comes first, so no x_pos is left over from an earlier set.
    empty = _stats(tmp_path / "binsA.stats.tsv", [])
    full = _stats(tmp_path / "binsB.stats.tsv", [(95, 1), (80, 3), (72, 8)])
    result = _plot(tmp_path, "70", "10", [empty, full])
    assert result.returncode == 0, result.stderr[-2000:]


def test_no_stats_files_at_all_does_not_stop_the_plot(tmp_path):
    """Every bin set empty means no .stats.tsv is written, and the label spacing divided by zero."""
    result = _plot(tmp_path, "70", "10", [])
    assert result.returncode == 0, result.stderr[-2000:]
    assert os.path.isfile(tmp_path / "binning_results.png")


def test_the_labels_of_six_bin_sets_do_not_land_on_one_line(tmp_path):
    """Two integer floor divisions gave 0 at the thresholds a three-binner run uses.

    The legacy combination plan builds six bin sets plus the refined one, and -c 90 / -x 10 then
    stacked every label on the top of the completion panel and the bottom of the contamination one.
    """
    source = _source()
    assert "// N // 2" not in source
    assert "_label_step(" in source
    stats = [_stats(tmp_path / ("bins%d.stats.tsv" % i), [(95, 1), (92, 2)]) for i in range(6)]
    result = _plot(tmp_path, "90", "10", stats)
    assert result.returncode == 0, result.stderr[-2000:]


def test_the_contamination_axis_is_not_labelled_as_logarithmic():
    """set_yscale("log") is commented out, so a "log scale" label misread every value."""
    source = _source()
    assert 'plt.ylabel("Estimated bin contamination", fontsize=16)' in source
    assert "# ax.set_yscale('log')" in source


def test_the_progress_line_names_only_the_figure_it_writes(tmp_path):
    """An EPS was announced and never saved, so a user went looking for a file that is not there."""
    full = _stats(tmp_path / "binsB.stats.tsv", [(95, 1), (80, 3)])
    result = _plot(tmp_path, "70", "10", [full])
    assert result.returncode == 0, result.stderr[-2000:]
    assert ".eps" not in result.stdout
    assert os.path.isfile(tmp_path / "binning_results.png")
    assert not os.path.isfile(tmp_path / "binning_results.eps")


def test_fractional_thresholds_are_used_as_given(tmp_path):
    """-c 72.5 -x 5.5 plots the bins bin_refinement kept, not those at 72 and 5.

    bin_refinement passed int(comp) and int(cont) and the script parsed ints, so a bin at 72.2%
    completeness was drawn although it was not kept, and one at 5.2% contamination was left out.
    """
    full = _stats(tmp_path / "binsB.stats.tsv", [(95, 1), (72.2, 1), (90, 5.2), (90, 5.8)])
    result = _plot(tmp_path, "72.5", "5.5", [full])
    assert result.returncode == 0, result.stderr[-2000:]
    # (95, 1) and (90, 5.2) are within the thresholds.
    assert "binsB: 2 bins within the thresholds" in result.stdout
    assert os.path.isfile(tmp_path / "binning_results.png")


def test_bin_refinement_passes_the_thresholds_unrounded():
    with open(
        SOURCE.replace(
            os.path.join("scripts", "plot_binning_results.py"), "modules/bin_refinement.py"
        )
    ) as fh:
        source = fh.read()
    assert "comp=int(comp)" not in source and "cont=int(cont)" not in source
