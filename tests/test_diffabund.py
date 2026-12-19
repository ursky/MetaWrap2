"""Tests for differential abundance (the statistical test is scikit-bio's).

* The data is compositional, so the default is ANCOM-BC instead of a t-test: in a relative
  abundance table one feature rising forces others down.
* Too few samples, or one group, raises an error instead of returning a result.
* Every setting that changes the result (correction method, prevalence filter, pseudo-count) is
  recorded.
"""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("skbio", reason="the stats extra is optional")

from metawrap2 import diffabund


def _dataset(n_per_group=3, n_features=12, planted="K0", effect=20.0, seed=0):
    """Two groups with one feature planted at a large difference."""
    rng = np.random.default_rng(seed)
    values = {}
    groups = {}
    for i in range(2 * n_per_group):
        case = i < n_per_group
        sample = "s%d" % i
        groups[sample] = "A" if case else "B"
        row = {"K%d" % k: float(rng.integers(50, 150)) for k in range(n_features)}
        row[planted] = 100.0 * effect if not case else 100.0
        values[sample] = row
    return values, groups


# ── the test finds what is there ─────────────────────────────────────────────────────────────


def test_a_planted_difference_is_the_top_hit():
    values, groups = _dataset()
    results, _settings = diffabund.test_groups(values, groups)
    results.sort(key=lambda r: r.q_value)
    assert results[0].feature == "K0"
    assert results[0].significant
    assert results[0].log_fold_change > 0, "higher in B, which is where it was planted"
    # Too few samples raises instead of returning a result.
    with pytest.raises(ValueError, match="at least 3 samples"):
        diffabund.test_groups({"s1": {"K1": 1.0}, "s2": {"K1": 2.0}}, {"s1": "A", "s2": "B"})


def test_three_groups_report_both_contrasts_against_the_named_reference():
    """With groups A, B and C, ANCOM-BC fits B vs A and C vs A.

    Only the first term was kept, so the C contrast was dropped while the log read "A vs B vs C".
    """
    rng = np.random.default_rng(1)
    values, groups = {}, {}
    for i in range(9):
        group = "ABC"[i // 3]
        sample = "s%d" % i
        groups[sample] = group
        row = {"K%d" % k: float(rng.integers(50, 150)) for k in range(12)}
        row["K0"] = 2000.0 if group == "C" else 100.0
        values[sample] = row
    results, settings = diffabund.test_groups(values, groups)
    assert settings["reference_group"] == "A"
    assert sorted({r.contrast for r in results}) == ["B vs A", "C vs A"]
    assert len(results) == 2 * 12
    by = {(r.contrast, r.feature): r for r in results}
    assert by[("C vs A", "K0")].log_fold_change > 2.0
    assert by[("C vs A", "K0")].log2_fold_change == pytest.approx(
        by[("C vs A", "K0")].log_fold_change / np.log(2)
    )
    only, _ = diffabund.test_groups(values, groups, term="group[T.C]")
    assert {r.contrast for r in only} == {"C vs A"}


def test_the_fold_change_is_written_in_both_bases():
    result = diffabund.Result("K1", 1.0, 0.1, 0.01, 0.02, True, 1.0, "group[T.B]", "B vs A")
    row = diffabund.result_row(result, {})
    assert row["log_fold_change"] == "1"
    assert row["log2_fold_change"] == "%.6g" % (1 / np.log(2))
    assert row["contrast"] == "B vs A"


# ── the refusals ─────────────────────────────────────────────────────────────────────────────


# ── what is recorded ─────────────────────────────────────────────────────────────────────────


# ── prevalence and zeros ─────────────────────────────────────────────────────────────────────
