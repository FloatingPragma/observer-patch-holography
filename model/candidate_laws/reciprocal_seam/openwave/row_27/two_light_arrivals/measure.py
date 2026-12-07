"""Test joint null, timelike and spacelike constraints on two recorded marks."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from ...row_28.comoving_echo.shared_order import measure as native
from ...row_28.comoving_echo.shared_order.embedding.thickening import graph_distances
from ...row_28.comoving_echo.shared_order.einstein_domain import measure as domain

HERE = Path(__file__).resolve().parent
MARKS = HERE.parent / "marked_front/readings.json"
OUTPUT = HERE / "readings.json"


def radial_bracket(mass):
    # Monotonic optical index brackets the root of int n dr = T on [32,34].
    start = 32
    time = domain.RANK_UNIT
    lower = time / domain.optical_index(start, mass)
    upper = time / domain.optical_index(start + 2, mass)
    assert 1 < lower <= upper <= time < 2
    assert domain.optical_index(start + upper, mass) * upper >= time
    assert domain.optical_index(start, mass) * lower == time
    rates = [
        domain.lapse(start + width, mass) / domain.lapse(start, mass)
        for width in (lower, upper)
    ]
    return dict(
        mass=str(mass),
        euclidean_radial_length_bounds=list(map(str, (lower, upper))),
        supported_outer_over_inner_rate_bounds=list(map(str, rates)),
    )


def run():
    sample = json.loads(native.SAMPLE.read_bytes())
    marked = json.loads(MARKS.read_bytes())
    assert (
        marked["manifests_sha256"] == sample["manifests_sha256"] == native.st.MANIFESTS
    )
    marks = {(tuple(a), tuple(b)) for a, b in marked["credited_pairs"]}
    assert len(marks) == 2
    graph, parents = native.history(sample)
    tips = [(o, 8) for o in (native.CENTRAL, *graph[native.CENTRAL].values())]
    direct, order = native.merged([native.past(t, "credited", parents) for t in tips])
    fixed = {event for pair in marks for event in pair}
    assert len(fixed) == 4 and all(a in direct[b] and a[0] != b[0] for a, b in marks)
    assert {(a, b) for b in fixed for a in direct[b] if a in fixed} == marks
    distances = graph_distances(direct)
    nmax = domain.optical_index(domain.DOMAIN_MIN_RADIUS, domain.MASS_LIMIT)
    time = domain.RANK_UNIT
    counts = dict(timelike=0, first_null=0, spacelike=0)
    minimum_spacelike = None
    for pair in combinations(direct, 2):
        a, b = sorted(pair, key=lambda e: (e[1], e[0]))
        rank = b[1] - a[1]
        d = distances[a][b]
        if a not in order[b]:
            assert b not in order[a] and d >= rank + 2
            gap = d - domain.TUBE_ERROR - time * rank
            assert gap > 0
            minimum_spacelike = (
                gap if minimum_spacelike is None else min(gap, minimum_spacelike)
            )
            counts["spacelike"] += 1
        elif (a, b) in marks:
            assert rank == d == 1
            counts["first_null"] += 1
        else:
            assert d == rank
            # A chain with two or more edges cannot consist wholly of marked
            # edges: the two reserved segments have four distinct endpoints.
            assert rank >= 1 and time - nmax > 0
            counts["timelike"] += 1
    assert counts == dict(timelike=10129, first_null=2, spacelike=61500)
    assert sum(counts.values()) == len(direct) * (len(direct) - 1) // 2
    clocks = domain.fit_clock_worldlines(direct, nmax)
    controls = [radial_bracket(mass) for mass in (0, Fraction(1, 2), 1)]
    for lo, hi in zip(controls, controls[1:]):
        assert Fraction(lo["supported_outer_over_inner_rate_bounds"][1]) < Fraction(
            hi["supported_outer_over_inner_rate_bounds"][0]
        )
    return dict(
        release=sample["release"],
        manifests_sha256=sample["manifests_sha256"],
        material_sha256=sha256(native.SAMPLE.read_bytes()).hexdigest(),
        mark_events=marked["credited_pairs"],
        observer_tips=tips,
        causal_types=counts,
        minimum_timelike_slack_lower_bound=str(time - nmax),
        minimum_spacelike_slack_bound=str(minimum_spacelike),
        fitted_clock_intervals=clocks["elapsed_intervals"],
        proper_time_budget=clocks["uniform_proper_time_budget"],
        radial_examples=controls,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    report = json.dumps(run(), indent=2) + "\n"
    if args.write:
        OUTPUT.write_text(report)
    elif report != OUTPUT.read_text():
        raise SystemExit("Two-ray embedding receipt changed")
    print(
        "Verified 2 prompt null pairs, 10,129 timelike pairs, 61,500 spacelike pairs and 32 calibrated elapsed intervals."
    )
