"""Construct a common receiver phase and common mean on sixteen complete guides."""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import ceil
from pathlib import Path
from runpy import run_path
import sys

SCALE = 10**7


@dataclass(frozen=True)
class Anchor:
    # Its true date is enclosed by one adjustable origin plus these offsets.
    origin: tuple
    lo: Q
    hi: Q


def anchors(guide, key, receivers, legs, gain, mean):
    pins = {}
    path = {issue[0] for issue, _, _ in legs}
    for receiver, indices in receivers.items():
        (payer,) = set(guide["RELAY"]["P"]["peers"](receiver)) - path
        for n, i in enumerate(indices, 1):
            pins[receiver, i] = Anchor((receiver, payer), Q(n), Q(n))
    low = high = Q(0)
    waits = len(legs) - 1
    for j, (issue, receipt, (near, far)) in enumerate(legs):
        if j == waits:
            # Launch and final receipt differ by exact total transit + waits*mean.
            issue_date = Anchor((key, 0), low + waits * mean, high + waits * mean)
        else:
            issue_date = Anchor((key, j), Q(0), Q(0))
        assert issue not in pins and receipt not in pins
        pins[issue] = issue_date
        pins[receipt] = Anchor(
            issue_date.origin, issue_date.lo + gain * near, issue_date.hi + gain * far
        )
        low += gain * near
        high += gain * far
    assert pins[legs[-1][1]] == Anchor(
        (key, 0), low + waits * mean, high + waits * mean
    )
    return pins


def extend_constraints(sequence, predecessors, pins, edges):
    # Bound the signed differences between origins of successive dated events
    # on each ordered path. Intermediate undated events can be interpolated.
    frontier = {}
    for event in sequence:
        previous = set().union(*(frontier[p] for p in predecessors[event]))
        if event in pins:
            here = pins[event]
            for p in previous:
                prior = pins[p]
                edge = prior.origin, here.origin
                minimum = 1 + ceil((prior.hi - here.lo) * SCALE)
                edges[edge] = max(edges.get(edge, minimum), minimum)
            previous = {event}
        frontier[event] = previous


def dates(edges):
    values = {e: 0 for bounds in edges for e in bounds}
    for _ in range(len(values)):
        moved = False
        for (u, v), minimum in edges.items():
            if values[u] + minimum > values[v]:
                values[v] = values[u] + minimum
                moved = True
        if not moved:
            break
    assert all(values[v] >= values[u] + minimum for (u, v), minimum in edges.items())
    return {k: Q(value, SCALE) for k, value in values.items()}


def certify(guide, rows, gain, mean):
    edges, runs = {}, []
    for key, sequence, pred, receivers, legs in rows:
        pins = anchors(guide, key, receivers, legs, gain, mean)
        extend_constraints(sequence, pred, pins, edges)
        runs.append((key, sequence, pred, legs, pins))
    origins = dates(edges)
    clocks = {k: v for k, v in origins.items() if isinstance(k[0], int)}
    counterexample = {}
    for key, sequence, pred, legs, pins in runs:
        dated = {
            e: (origins[a.origin] + a.lo, origins[a.origin] + a.hi)
            for e, a in pins.items()
        }
        guide["verify_order"](sequence, pred, dated)
        for j in range(len(legs) - 1):
            where = legs[j][1][0]
            received, issued = dated[legs[j][1]], dated[legs[j + 1][0]]
            assert received[1] < issued[0]
            if (key, where) in (("-1/4/1/1603", 2035), ("-1/4/2/189", 1940)):
                counterexample[key] = (issued[0] - received[1], issued[1] - received[0])
    assert counterexample["-1/4/1/1603"][0] > counterexample["-1/4/2/189"][1]
    print(
        f"g/r={gain}, mean/r={mean}, {len(clocks)} shared pilot offsets, {len(runs)} guide books, {sum(len(x[1]) for x in runs)} dated or interpolated entries."
    )
    print(
        "Counterexample waits in guide periods: ",
        {k: (float(lo), float(hi)) for k, (lo, hi) in counterexample.items()},
    )


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) > 2:
        raise SystemExit("Enable assertions and supply at most the path to guide.py.")
    guide = (
        Path(sys.argv[1]).resolve()
        if len(sys.argv) > 1
        else Path(__file__).resolve().with_name("guide.py")
    )
    g = run_path(str(guide))
    rows = list(g["archive"]())
    for gain, mean in (
        (Q(1, 100), Q(1, 2)),
        (Q(1, 150), Q(1, 2)),
        (Q(1, 100), Q(49, 100)),
        (Q(1, 100), Q(51, 100)),
    ):
        certify(g, rows, gain, mean)
