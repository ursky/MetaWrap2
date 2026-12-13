"""make_heatmap's handling of the abundance tables quant_bins can hand it.

quant_bins runs this without ``check=False``, so anything raised here fails the step after the
quantification has succeeded.
"""

from __future__ import annotations

import os

import pytest

from metawrap2.scripts import make_heatmap

pytest.importorskip("pandas")
pytest.importorskip("seaborn")


def _table(tmp_path, text, name="bin_abundance_table.tsv"):
    path = tmp_path / name
    path.write_text(text)
    return str(path)


def test_a_sample_with_nothing_detected_is_left_out_rather_than_dividing_by_zero(tmp_path, capsys):
    """An all-zero column has no total to divide by, so its cells became inf and linkage refused."""
    path = _table(
        tmp_path,
        "genome\tS1\tS2\nbin.1\t10\t0\nbin.2\t20\t0\n",
    )
    frame = make_heatmap.load_data(path)
    assert list(frame.columns) == ["S1"]
    assert frame.to_numpy().max() < float("inf")
    assert "S2" in capsys.readouterr().out


def test_a_table_with_no_extension_does_not_write_a_hidden_png(tmp_path):
    """Splitting on "." gave an empty stem, so the default output was ".png" in the cwd."""
    path = _table(tmp_path, "genome\tS1\tS2\nbin.1\t10\t4\nbin.2\t20\t7\n", name="abundances")
    assert make_heatmap.main([path]) == 0
    assert os.path.isfile(str(tmp_path / "abundances.png"))
    assert not os.path.isfile(str(tmp_path / ".png"))
