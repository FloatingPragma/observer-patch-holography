"""Receipt clocks on the 752 recurring books. Exact bounds and date witnesses."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RULER = run_path(str(HERE / "flight.py"))["FIRST"] / "ruler"
READER = run_path(str(RULER / "clock_read.py"))["G"]
LOG, PAIRS = READER["signed"](READER["load"](RULER / "feedback/period.json.gz"), False)
assert (len(LOG), len(PAIRS)) == (752, 1140)


def gaps(book):
    incoming = [i for i, (side, _, _) in enumerate(book) if side == "in"]
    assert incoming
    return {j: (j-i-1) % len(book) for i, j in zip(incoming[-1:]+incoming[:-1], incoming)}


def relative(unit, flight, x0, x1, y0, y1):
    """Use the first receipt as local origin. Tag issues with the recipient's origin."""
    period = 2*unit
    costs = {2: (x0, x1, period-x1, period-x0),
             3: (y0, y1, period-y0-y1, period-2*y0)}
    dates = {}
    for u, book in LOG.items():
        counts = gaps(book)
        n = len(counts)
        if n == 1 or n == len(book):
            steps = [Q(period, n)] * n
        else:
            assert len(book)-n == 3
            steps = [costs[n][j] for j in counts.values()]
        assert sum(steps) == period
        now = 0
        for i, step in zip(counts, [0]+steps[1:]):
            now += step
            dates[u, i] = u, now
    for arrival, issue in PAIRS.items():
        v, time = dates[arrival]
        dates[issue] = v, time-flight
    return {u: [dates[u, j] for j in range(len(book))] for u, book in LOG.items()}


def adjacent(row, period):
    v, t = row[0]
    return zip(row, row[1:]+[(v, t+period)])


def origins(homes, edges):
    """Each edge is a lower bound on the difference of the two origins."""
    off = dict.fromkeys(homes, 0)
    for _ in off:
        changed = False
        for a, b, delta in edges:
            if off[a]+delta > off[b]:
                off[b] = off[a]+delta
                changed = True
        if not changed:
            return off
    raise ValueError("Incompatible clock orders")


def witness(unit, flight, x0, x1, y0, y1, margin, replies=False):
    bare = relative(unit, flight, x0, x1, y0, y1)
    rows = bare.copy()
    if replies:
        # Reserve all three issues after each pulse, and the two possible
        # reply slots at 1945. Use the previous odd pulse at the wrap.
        assert unit == 24 and flight == margin == 1
        pilot = bare[1945]
        rows[1945] = (pilot[:1]+[(1950, -21)]+pilot[1:4]+[(1950, 3)]+pilot[4:])
        rows[1950] = [(1950, t+i) for t in (0, 24) for i in range(4)]
    edges = [(a, b, t-s+margin) for row in rows.values()
             for (a, t), (b, s) in adjacent(row, 2*unit)]
    off = origins(LOG, edges)
    assert all(off[b]-off[a] >= d for a, b, d in edges)
    dates = {u: [off[v]+d-off[1950] for v, d in row] for u, row in bare.items()}
    for (v, j), (u, i) in PAIRS.items():
        assert dates[v][j]-dates[u][i] == flight
    return dates


def walk(row, links, unit):
    """Sum date[i] - date[i+1]. Successive unknown origin terms must cancel."""
    total = 0
    start = end = None
    for u, i in links:
        (a, t), (b, s) = list(adjacent(row[u], 2*unit))[i]
        if start is None:
            start = a
        assert end is None or end == a
        end = b
        total += t-s
    assert start == end
    return total


# Each list names the issuing or receiving home and a zero-based book entry.
# Coefficients multiply unit, transit, x0, x1, y0 and y1 respectively.
A = [(63159, 2), (63201, 1), (63203, 3)]
B = [(62737, 4), (62742, 2), (62741, 2), (62741, 3), (62839, 1),
     (62839, 2), (62832, 0), (62798, 1), (62798, 2), (63154, 3),
     (63159, 1), (63159, 2), (63201, 1), (63201, 2)]
C = [(62737, 3), (62737, 4), (62742, 5)]
D = [(62737, 0), (62832, 5), (62832, 0), (62793, 0), (62793, 1),
     (63201, 1), (63201, 2), (63112, 2), (63112, 3)]
E = D[:-2]+[(62737, 4), (62742, 5)]
F = [(1945, 1), (1945, 2), (1945, 3)]
G = D[:3]+B[7:]+[(62737, 4), (62742, 5)]
H = [(62836, 0), (62839, 0), (62839, 1)]
# Additional closed walks for the gap at 62737. The first differs from B
# only at its sixth link. Give the second walk its own explicit itinerary.
LOW = B[:5] + [(62836, 0)] + B[6:]
HIGH = [(62737, 0), (62832, 5), (62832, 0), (62798, 1), (62798, 2),
        (63154, 3), (63159, 1), (63159, 2), (63201, 1), (63201, 2),
        (63112, 2), (63119, 2), (63119, 3), (62739, 1), (62748, 0),
        (62742, 1), (62742, 5)]
WALKS = [
    (A, (Q(8, 3), 0, -2, 0, 0, 0)),
    (B, (Q(2, 3), 0, 1, 0, -1, -2)),
    (C, (-2, 2, 0, 0, 2, 1)),
    (D, (Q(-2, 3), 4, 0, 0, 0, 0)),
    (E, (Q(-2, 3), 4, 0, 0, 1, 0)),
    (F, (0, 0, 0, 0, -2, 0)),
    (G, (Q(-1, 3), 2, 1, -1, 1, 0)),
    (H, (-2, 2, 0, 1, 0, 0)),
    (LOW, (Q(2, 3), 2, 1, 0, -1, -2)),
    (HIGH, (Q(-16, 3), 4, 1, 0, 2, 2)),
]


def extremes():
    """Extremal active clocks with one pilot period equal to 24."""
    # At maximum margin, E and the pilot reply force t = m = 1, y0 = 3.
    # A gives x0 >= 67/2. Evaluate both cuts at that smallest possible x0.
    x = Q(67, 2)
    zero = relative(24, 1, x, 0, 3, 0)
    assert walk(zero, A, 24) == -len(A)
    lo = (walk(zero, LOW, 24)+len(LOW))/2
    hi = (-walk(zero, HIGH, 24)-len(HIGH))/2
    assert (lo, hi) == (Q(125, 4), Q(135, 4))
    assert [v for side, v, _ in LOG[62737] if side == "in"] == [62742, 62832, 63112]
    assert gaps(LOG[62737]) == {0: 2, 2: 1, 3: 0}
    for y in (lo, hi):
        dates = witness(24, 1, x, Q(85, 2), 3, y, 1, replies=True)
        a, _, b, c, *_ = dates[62737]
        assert (b-a, c-b) == (y, 3)
        yield dates


def certify():
    # The walk forms are linear, so checking each coordinate suffices.
    for i in range(6):
        basis = [int(i == j) for j in range(6)]
        rows = relative(*basis)
        for links, coeff in WALKS:
            assert walk(rows, links, basis[0]) == coeff[i]
    # The first and last of 1945's three gaps enclose the pilot issue at index 2.
    assert LOG[1945][2][:2] == ("out", 1950) and PAIRS[1950, 0] == (1945, 2)
    for transit in (0, 4):
        witness(24, transit, 32, 32, 0, 36, 0)
    for y in (360, 375):
        witness(264, 12, 370, 468, 18, y, 12)
    for y in (32, 33):
        witness(24, 1, 34, 43, 3, y, 1, replies=True)
    print("Ordinary flight below 1/6. Best minimum gaps 1/22 ordinary, 1/24 active.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    certify()
