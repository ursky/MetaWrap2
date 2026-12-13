"""Profile the Python in :mod:`metawrap2.consolidation` at the scale of a real consolidation.

Three things are measured, on synthetic bin sets of the shape described in
:mod:`synthetic_bins`:

``--phases``
    Wall time of each phase of the step's own Python: the overlap graph, clique enumeration, the
    set algebra that builds the pool, the signature hashing, both selectors, and the JSON
    round-trip ``bin_refinement`` uses to carry the pool across the CheckM call.

``--profile``
    ``cProfile`` over pool construction and over each selector, printed by cumulative time.

``--sweep``
    The same phases at several input-bin counts, with the log-log slope of each against the
    number of input bins, so the growth order can be read off.

Nothing here imports or runs CheckM2 or GUNC. Run it with the repo on the path::

    python tools/consolidation_profile/profile_consolidation.py --phases --sweep

The numbers to compare it against are the measured consolidation step costs in
``../metawrap2_paper/benchmarking_projects/23_preset_end_to_end/data/consolidator_cost_2_1_8.tsv``:
0.69 to 2.44 wall hours and 12.5 to 40.3 CPU hours per dataset.
"""

from __future__ import annotations

import argparse
import cProfile
import io
import json
import math
import pstats
import sys
import time
from typing import Dict, List, Tuple

from synthetic_bins import make_bin_sets, synthetic_scores

from metawrap2 import consolidation as cons


class Timer:
    """Named wall-clock timings in the order they were taken."""

    def __init__(self) -> None:
        self.rows: List[Tuple[str, float]] = []

    def run(self, name: str, fn, *args, **kwargs):
        start = time.perf_counter()
        value = fn(*args, **kwargs)
        self.rows.append((name, time.perf_counter() - start))
        return value

    def add(self, name: str, seconds: float) -> None:
        self.rows.append((name, seconds))

    def table(self, total_label: str = "all measured Python") -> str:
        width = max(len(n) for n, _ in self.rows)
        total = sum(s for _, s in self.rows)
        lines = ["%-*s  %9s  %6s" % (width, "phase", "seconds", "share")]
        for name, seconds in self.rows:
            lines.append("%-*s  %9.3f  %5.1f%%" % (width, name, seconds, 100.0 * seconds / total))
        lines.append("%-*s  %9.3f  %5.1f%%" % (width, total_label, total, 100.0))
        return "\n".join(lines)


def build_pool_phases(bins, lengths, timer: Timer):
    """Pool construction, split into its own phases, then the real call for a total."""
    adjacency = timer.run("overlap_graph", cons.overlap_graph, bins, lengths)
    comps = timer.run("components", cons.components, adjacency, list(bins))

    def enumerate_cliques():
        found = []
        for members in comps:
            for size in range(2, min(cons.MAX_COMBO, len(members)) + 1):
                found.extend(cons.cliques(members, adjacency, size))
        return found

    combos = timer.run("cliques (enumeration only)", enumerate_cliques)

    def set_algebra():
        made = 0
        for combo in combos:
            sets = [frozenset(bins[n]) for n in combo]
            frozenset.intersection(*sets)
            frozenset.union(*sets)
            for i in range(len(combo)):
                others = [s for j, s in enumerate(sets) if j != i]
                sets[i].difference(*others)
            made += 2 + len(combo)
        return made

    operations = timer.run("set algebra on the cliques", set_algebra)

    def hashing():
        for combo in combos:
            cons.signature(frozenset.union(*[bins[n] for n in combo]))

    timer.run("signature hashing (unions only)", hashing)
    pool = timer.run("build_candidates (whole call)", cons.build_candidates, bins, lengths)
    return pool, adjacency, comps, combos, operations


def json_round_trip(pool, lengths, timer: Timer) -> None:
    """The pool handoff bin_refinement does around the CheckM call, dump and load."""
    records = [
        {
            "file": "bins_candidates_%s/bin_%s.fa" % (c.kind, c.signature[:6]),
            "signature": c.signature,
            "kind": c.kind,
            "parents": list(c.parents),
            "contigs": sorted(c.contigs),
        }
        for c in pool.values()
    ]
    payload = {"lengths": dict(sorted(lengths.items())), "candidates": records}
    text = timer.run("pool json dump (bin_refinement)", json.dumps, payload)
    saved = timer.run("pool json load (bin_refinement)", json.loads, text)

    def rebuild():
        return {
            r["signature"]: cons.Candidate(
                r["signature"], frozenset(r["contigs"]), r["kind"], tuple(r["parents"])
            )
            for r in saved["candidates"]
        }

    timer.run("rebuild Candidates from json", rebuild)


def measure_io(pool, lengths, sample: int = 60) -> None:
    """Throughput of the FASTA work around the pool, extrapolated to the whole pool.

    The sequence I/O is the other Python in the stage: ``_build_candidate_pool`` parses every
    input bin with :func:`metawrap2.io.seqio.iter_fasta` and writes one FASTA per derived
    candidate for CheckM to read. Measured on *sample* candidates and scaled, so the measurement
    does not have to write the tens of gigabytes the real step writes.
    """
    import tempfile

    from metawrap2.io.seqio import iter_fasta

    derived = [c for c in pool.values() if c.kind != cons.ORIGINAL]
    original = [c for c in pool.values() if c.kind == cons.ORIGINAL]
    bases = {
        "derived": sum(cons.total_length(c.contigs, lengths) for c in derived),
        "original": sum(cons.total_length(c.contigs, lengths) for c in original),
    }
    taken = sorted(derived, key=lambda c: c.signature)[:sample]
    sample_bases = sum(cons.total_length(c.contigs, lengths) for c in taken)
    # One fabricated sequence per contig, so the bytes written match the real volume.
    sequences = {}
    block = "ACGT" * 1000
    for cand in taken:
        for contig in cand.contigs:
            if contig not in sequences:
                size = lengths[contig]
                sequences[contig] = (block * (size // 4000 + 1))[:size]

    with tempfile.TemporaryDirectory() as tmp:
        start = time.perf_counter()
        paths = []
        for i, cand in enumerate(taken):
            path = "%s/cand_%05d.fa" % (tmp, i)
            with open(path, "w") as fh:
                fh.writelines(">%s\n%s\n" % (c, sequences[c]) for c in sorted(cand.contigs))
            paths.append(path)
        write = time.perf_counter() - start
        start = time.perf_counter()
        for path in paths:
            for header, seq in iter_fasta(path):
                pass
        read = time.perf_counter() - start

    print(
        "candidate sequence volume: %.1f GB over %d derived candidates, plus %.1f GB of input "
        "bins read" % (bases["derived"] / 1e9, len(derived), bases["original"] / 1e9)
    )
    print(
        "measured on %d candidates (%.2f GB): write %.2f s (%.0f MB/s), iter_fasta read %.2f s "
        "(%.0f MB/s)"
        % (
            len(taken),
            sample_bases / 1e9,
            write,
            sample_bases / 1e6 / write,
            read,
            sample_bases / 1e6 / read,
        )
    )
    print(
        "extrapolated: %.0f s writing the candidate FASTAs, %.0f s parsing the input bins"
        % (
            write * bases["derived"] / sample_bases,
            read * bases["original"] / sample_bases,
        )
    )


def one_scale(n_genomes: int, with_json: bool = True) -> Dict[str, object]:
    timer = Timer()
    bins, lengths, per_set = make_bin_sets(n_genomes)
    pool, adjacency, comps, combos, operations = build_pool_phases(bins, lengths, timer)
    scores = synthetic_scores(pool)
    refiner = timer.run(
        "select_coverage (the refiner, default)", cons.select_coverage, pool, scores, lengths
    )
    strict = timer.run(
        "select (strict refiner, lookahead on)",
        cons.select,
        pool,
        scores,
        70.0,
        10.0,
        lengths=lengths,
    )
    if with_json:
        json_round_trip(pool, lengths, timer)
    return {
        "n_genomes": n_genomes,
        "bins": len(bins),
        "per_set": {k: len(v) for k, v in per_set.items()},
        "contigs": len(lengths),
        "pool": len(pool),
        "kinds": cons.count_kinds(pool.values()),
        "edges": sum(len(v) for v in adjacency.values()) // 2,
        "components": len(comps),
        "cliques": len(combos),
        "set_operations": operations,
        "refiner_chosen": len(refiner.chosen),
        "strict_chosen": len(strict.chosen),
        "timer": timer,
    }


def profile_calls(n_genomes: int, top: int = 18) -> None:
    bins, lengths, _ = make_bin_sets(n_genomes)
    pool = cons.build_candidates(bins, lengths)
    scores = synthetic_scores(pool)
    for label, call in (
        ("build_candidates", lambda: cons.build_candidates(bins, lengths)),
        ("select_coverage", lambda: cons.select_coverage(pool, scores, lengths)),
        (
            "select",
            lambda: cons.select(pool, scores, 70.0, 10.0, lengths=lengths),
        ),
    ):
        profiler = cProfile.Profile()
        profiler.enable()
        call()
        profiler.disable()
        buffer = io.StringIO()
        pstats.Stats(profiler, stream=buffer).sort_stats("cumulative").print_stats(top)
        print("\n=== cProfile: %s ===" % label)
        print(buffer.getvalue())


def slope(xs: List[float], ys: List[float]) -> float:
    """Least-squares slope in log-log space, the growth exponent."""
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys if y > 0]
    if len(ly) != len(lx):
        return float("nan")
    mx, my = sum(lx) / len(lx), sum(ly) / len(ly)
    num = sum((a - mx) * (b - my) for a, b in zip(lx, ly))
    den = sum((a - mx) ** 2 for a in lx)
    return num / den if den else float("nan")


def print_summary(result: Dict[str, object]) -> None:
    print(
        "input bins %d (%s) over %d contigs -> pool %d (%s)"
        % (
            result["bins"],
            ", ".join("%s %d" % kv for kv in sorted(result["per_set"].items())),
            result["contigs"],
            result["pool"],
            ", ".join("%d %s" % (n, k) for k, n in result["kinds"].items()),
        )
    )
    print(
        "overlap graph: %d edges, %d components, %d cliques, %d set operations"
        % (result["edges"], result["components"], result["cliques"], result["set_operations"])
    )
    print(
        "selected: %d bins by the refiner, %d by the strict refiner"
        % (result["refiner_chosen"], result["strict_chosen"])
    )
    print(result["timer"].table())


def main(argv: List[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--genomes",
        type=int,
        default=650,
        help="underlying genomes; 650 gives 1,896 input bins and a pool of 8,164, the scale of "
        "the Hadza sample",
    )
    parser.add_argument("--phases", action="store_true", help="time each phase at one scale")
    parser.add_argument(
        "--io",
        action="store_true",
        help="measure the FASTA write and parse throughput and extrapolate to the whole pool",
    )
    parser.add_argument("--profile", action="store_true", help="cProfile the three entry points")
    parser.add_argument(
        "--sweep",
        action="store_true",
        help="time the phases at several scales and report the log-log slopes",
    )
    parser.add_argument(
        "--sweep-genomes",
        type=int,
        nargs="+",
        default=[100, 200, 400, 800, 1600],
        help="genome counts for --sweep",
    )
    args = parser.parse_args(argv)
    if not (args.phases or args.profile or args.sweep or args.io):
        args.phases = True

    if args.phases:
        print("### one scale, %d genomes" % args.genomes)
        print_summary(one_scale(args.genomes))

    if args.io:
        print("\n### sequence I/O, %d genomes" % args.genomes)
        bins, lengths, _ = make_bin_sets(args.genomes)
        measure_io(cons.build_candidates(bins, lengths), lengths)

    if args.profile:
        print("\n### cProfile, %d genomes" % args.genomes)
        profile_calls(args.genomes)

    if args.sweep:
        print("\n### sweep")
        results = [one_scale(n, with_json=False) for n in args.sweep_genomes]
        names = [n for n, _ in results[0]["timer"].rows]
        bins = [float(r["bins"]) for r in results]
        header = ["input bins"] + ["%d" % r["bins"] for r in results] + ["slope"]
        rows = [header]
        for key in ("pool", "cliques", "set_operations"):
            rows.append(
                [key]
                + ["%d" % r[key] for r in results]
                + ["%.2f" % slope(bins, [float(r[key]) for r in results])]
            )
        for i, name in enumerate(names):
            seconds = [r["timer"].rows[i][1] for r in results]
            rows.append([name] + ["%.3f" % s for s in seconds] + ["%.2f" % slope(bins, seconds)])
        widths = [max(len(r[c]) for r in rows) for c in range(len(rows[0]))]
        for row in rows:
            print("  ".join("%-*s" % (w, c) for w, c in zip(widths, row)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
