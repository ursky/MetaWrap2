"""Tests for the profiling harness under ``tools/consolidation_profile/``.

The harness is what the claim "the Python in consolidation.py is under a fifth of a percent of the
consolidation step" rests on, and that claim only holds if its synthetic input keeps the shape of a
real one. These tests pin the two properties the measurement depends on: the generator is
reproducible from its seed, and at the calibrated size it produces the input-bin count and the
candidates per input bin measured on the real samples
(``23_preset_end_to_end/data/consolidator_cost_2_1_8.tsv``: 1,801 to 8,225 candidates over 497 to
1,921 input bins, so 3.6 to 4.3 candidates per input bin).

Nothing here times anything, so the tests do not depend on the machine.
"""

from __future__ import annotations

import os
import subprocess
import sys

import pytest

from metawrap2 import consolidation

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HARNESS = os.path.join(REPO, "tools", "consolidation_profile")

needs_harness = pytest.mark.skipif(
    not os.path.isdir(HARNESS), reason="the profiling harness is not part of a published clone"
)


@pytest.fixture
def synthetic(monkeypatch):
    monkeypatch.syspath_prepend(HARNESS)
    import synthetic_bins

    return synthetic_bins


@needs_harness
def test_the_generator_is_reproducible_from_its_seed(synthetic):
    first = synthetic.make_bin_sets(40)
    second = synthetic.make_bin_sets(40)
    assert first[0] == second[0]
    assert first[1] == second[1]
    assert synthetic.make_bin_sets(40, seed=11)[0] != first[0]


@needs_harness
def test_the_pool_per_input_bin_matches_the_measured_runs(synthetic):
    """Three bin sets of the calibrated shape give 3.4 to 4.4 candidates per input bin.

    A generator that drifted away from this would profile the wrong thing: a pool several times
    the real one measures a cost no dataset pays, and a pool near the input-bin count measures
    almost no set algebra at all.
    """
    bins, lengths, per_set = synthetic.make_bin_sets(200)
    assert sorted(per_set) == ["binsA", "binsB", "binsC"]
    pool = consolidation.build_candidates(bins, lengths)
    assert 3.4 <= len(pool) / len(bins) <= 4.5
    kinds = consolidation.count_kinds(pool.values())
    for kind in consolidation.OPERATIONS:
        assert kinds[kind] > 0, "no %s candidates, so that set operation is never profiled" % kind


@needs_harness
def test_the_harness_runs(tmp_path):
    """The whole script, at a size small enough for a test, printing a phase table."""
    done = subprocess.run(
        [
            sys.executable,
            os.path.join(HARNESS, "profile_consolidation.py"),
            "--genomes",
            "40",
            "--phases",
            "--sweep",
            "--sweep-genomes",
            "20",
            "40",
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=False,
    )
    assert done.returncode == 0, done.stderr
    assert "build_candidates (whole call)" in done.stdout
    assert "select_coverage (the refiner, default)" in done.stdout
    assert "slope" in done.stdout
