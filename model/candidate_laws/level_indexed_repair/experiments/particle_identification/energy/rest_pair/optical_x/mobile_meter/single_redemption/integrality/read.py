"""Certified local gain lattice and vacancy entrance for the once-redeemed meter."""

from collections import Counter, deque
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE.parent / "read.py"))
CHART = PREVIOUS["G"]
W, OUT = PREVIOUS["CREW"], PREVIOUS["OUT"]
C, N, T, M, Z, P, WING, Y = W


def bound():
    # The exterior stays closed. Only worker-to-worker contacts can supply a vacancy.
    neighbours = [[W.index(v) if v in W else -1 for v in CHART["PEERS"](u)] for u in W]
    t = W.index(T)
    distance = {t: 0}
    queue = deque([t])
    while queue:
        u = queue.popleft()
        for v in neighbours[u]:
            if v >= 0 and v not in distance:
                distance[v] = distance[u] + 1
                queue.append(v)
    assert len(distance) == 8 and max(distance.values()) == distance[W.index(Y)] == 5
    analytic = 1
    for _ in range(max(distance.values())):
        analytic = 3 * analytic + 1
    assert analytic == 364
    recurrent = set(CHART["phases"]())
    largest_fill, largest_entry, latest = 0, 0, []
    for opening in product(range(3), repeat=8):
        hand = list(opening)
        occupied = 0
        totals = 0
        while occupied != 255 or tuple(hand) not in recurrent:
            totals += 1
            u = t
            while u >= 0 and occupied & (1 << u):
                k = hand[u]
                hand[u] = (k + 1) % 3
                u = neighbours[u][k]
            if u >= 0:
                occupied |= 1 << u
                if occupied == 255:
                    largest_fill = max(largest_fill, totals)
            assert totals <= analytic + 49
        if totals > largest_entry:
            largest_entry, latest = totals, []
        if totals == largest_entry:
            latest.append(opening)
    assert (largest_fill, largest_entry, len(latest)) == (184, 230, 4)
    assert (2, 1, 1, 0, 0, 1, 1, 0) in latest
    return largest_fill, largest_entry


def gains():
    counts, _ = PREVIOUS["S"]["certify"]()
    columns, installed = PREVIOUS["standards"]()
    def evaluate(g):
        h = {u: sum(Fraction(n) * g.get(v, 0) for v, n in counts[u].items()) / 2466
             for u in W}
        all_values = g | h
        for u in W:
            assert 3*h[u] == sum(all_values.get(v, 0) for v in CHART["PEERS"](u))
        for u, vector in columns.items():
            assert h[u] == sum(Fraction(n) * g.get(v, 0) for v, n in vector.items()) / 822
        return h
    # The nine independent harmonic boundary functions used by the Lean Panel.
    for v in OUT:
        evaluate({v: 1})
    h = evaluate(installed)
    assert [h[u] for u in W] == [0, 0, 1, -2, 1, -1, 0, -3]
    for u in W:
        difference = [h[u] - (h | installed).get(v, 0) for v in CHART["PEERS"](u)]
        assert sum(difference) == 0 and all(x.denominator == 1 for x in difference)
    # Same original T, C and N readings with integer outlets, Z changed to 1/3.
    third = dict(zip(OUT, (2, -4, 0, 1, -2, -2, -4, 0, 3), strict=True))
    h3 = evaluate(third)
    assert [h3[u] for u in W] == [0, 0, 1, Fraction(-4, 3), Fraction(1, 3),
                                    -1, Fraction(2, 3), -3]
    # Preserve ALL four internal standards, but alter the boundary, one half step.
    alternative = dict(zip(OUT, (-2, 1, Fraction(-5,2), 3, -3, -3, 0, 1, 2), strict=True))
    alt = evaluate(alternative)
    assert (alt[T], alt[Z], alt[C], alt[N], alt[P], alt[Y]) == (1, 1, 0, 0, Fraction(1,2), Fraction(1,2))
    assert sum(n.denominator != 1 for n in alternative.values()) == 1
    return h, alt


if __name__ == "__main__":
    assert __debug__
    fill, entry = bound()
    h, alt = gains()
    print("All 6,561 all-vacant openings: sharp fill", fill, "sharp recurrent entry", entry)
    print("Verified integer gains", [int(h[u]) for u in W])
    print("Alternative with the same four standards and one fractional outlet: P, Y =", alt[P], alt[Y])
