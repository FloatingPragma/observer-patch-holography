"""A change in handling can defeat even the comparison across three gaps."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path
import sys

B = run_path(str(Path(__file__).with_name("dual_read.py")))
C, R, A, D, U, L, W, add = (B[k] for k in ("C", "R", "A", "D", "U", "L", "W", "add"))


def panel(chart, area, raw):
    visible = {k: v for k, v in raw.items() if int(k) in area}
    previous = {}
    groups = C["intakes"](chart, visible)
    for p, u in {(p, u) for p, u, _ in groups}:
        for i, door in enumerate(B["previous_doors"](chart, visible, p, u), 1):
            previous[p, u, i] = -1 if door is None else door
    return [(a, b, (*term, previous[a], previous[b]), payers)
            for a, b, term, payers in C["passages"](chart, area, raw)]


def separate(cal, target):
    """Choose one free coefficient, solve for all pivots in exact arithmetic."""
    available = cal.keys.copy()
    for t in target:
        available.setdefault(t, len(available))
    rest = A["reduce_row"]({available[t]: x for t, x in target.items()}, cal.basis)
    assert rest
    weights = {max(rest): Fraction(1)}
    for j, row in sorted(cal.basis.items()):
        total = sum(v*weights[i] for i, v in row.items() if i in weights)
        if total:
            weights[j] = -total/row[j]
    return {t: weights[i] for t, i in available.items() if i in weights}


def integrate(edges, shift):
    """Verify every delay directly, including equations not chosen as pivots."""
    graph = B["graph"](edges)
    offsets = {}
    for start in graph:
        if start in offsets:
            continue
        offsets[start] = 0
        queue = [start]
        for a in queue:
            for b, t, sign in graph[a]:
                if b not in offsets:
                    offsets[b] = offsets[a] + sign*shift.get(t, 0)
                    queue.append(b)
    for a, b, t, _ in edges:
        assert offsets[b]-offsets[a] == shift.get(t, 0)
    return offsets


def check():
    chart, _, area, _, _, _, _, _ = B["train"]()
    early = R["load"]("rate")["training"]["pulses"]
    previous = C["W"]["archive"]()["pulses"]
    later = B["load"]("pulses")["pulses"]
    training = [*early.values(), *(previous[str(i)] for i in range(194, 212)), *later.values()]
    flight = B["load"]("exit")["10/1"]["trials"]["0/0"]["books"]["26/23/0/plain/0/0"]["books"]
    panels = [panel(chart, area, raw) for raw in (*training, flight)]
    assert len(panels) == 35
    g = B["graph"](panels[-1])
    left = B["span"](g, (D, U, 4), (D, U, 7))
    right = B["span"](g, (L, W, 4), (L, W, 7))
    assert left and right
    target = add(left, right, -1)
    # Even granting every circuit on the flight, including T and I.
    shift = separate(A["Calibration"](*panels), target)
    delta = sum(n*shift.get(t, 0) for t, n in target.items())
    assert delta
    for edges in panels:
        dates = integrate(edges, shift)
    first = dates[D, U, 7] - dates[D, U, 4]
    second = dates[L, W, 7] - dates[L, W, 4]
    assert first - second == delta
    print("All 35 books admit a common change of response that separates the two spans.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
