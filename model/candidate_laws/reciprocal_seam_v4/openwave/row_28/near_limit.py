"""Integer remote clock lists for the measured Level 3 direct mark bins."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path

MARKS = Path(__file__).parents[1] / "row_27" / "direct_marks.json"
OUT = Path(__file__).with_suffix(".json")
GRID = 10**6
H = F(8293, GRID)
AC, AB, BD = 4798293, 2300000, 4500000
CB = AC - AB
ARCS = [[0, AB, AC, AB], [AB, 0, CB, BD], [AC, CB, 0, CB], [AB, BD, CB, 0]]
LAST = 33
PAD = 2


def bracket(n):
    """Outward grid interval for A's scaled conformal stamp at proper time n."""
    x = H * n
    assert 0 <= x < 1
    term = total = F(1)
    for k in range(1, 15):
        term *= -x / k
        total += term
    lo = (1 - total) / H
    return floor(GRID * lo), ceil(GRID * (lo + term * n / 15))


def observed():
    raw = MARKS.read_bytes()
    record = json.loads(raw)
    starts = record["launches_per_sender"]
    banks = []
    for group in record["groups"].values():
        f = group["faces"]
        times = {
            (f.index(t["sender"]), f.index(t["receiver"])): t["first"]
            for t in group["tags"]
        }
        assert len(times) == 12
        banks.append(
            [(i, j, n, n + t) for (i, j), t in sorted(times.items()) for n in starts]
        )
    assert len(banks) == 2 and banks[0] == banks[1]
    return record["source"], sha256(raw).hexdigest(), banks[0]


def solve(bins):
    # Nodes 1..34 carry B=D, 35..68 carry C. A uses offsets from node 0.
    base = [bracket(i) for i in range(LAST + 1)]

    def index(i, n):
        return 0 if i == 0 else 1 + n + (LAST + 1) * (i == 2)

    edges = []

    def bound(i, n, j, m, w):
        # T_i(n)-T_j(m) <= w for every A reading in its bracket.
        if i == 0:
            w -= base[n][1]
        if j == 0:
            w += base[m][0]
        edges.append((index(j, m), index(i, n), w))

    for i in (1, 2):
        for n in range(LAST):
            bound(i, n, i, n + 1, -750000)
            bound(i, n + 1, i, n, 1040000)
    for i, j, n, k in bins:
        assert 0 <= n < k <= LAST
        bound(j, k - 1, i, n, ARCS[i][j] - PAD)
        bound(i, n, j, k, -ARCS[i][j] - PAD)
    # Subtracting the common potential at node 0 sets the A epoch.
    p = [0] * (1 + 2 * (LAST + 1))
    for _ in range(len(p) - 1):
        for i, j, w in edges:
            p[j] = min(p[j], p[i] + w)
    assert all(p[j] - p[i] <= w for i, j, w in edges)
    return [[p[index(i, n)] - p[0] for n in range(LAST + 1)] for i in (1, 2)]


def run():
    source, digest, bins = observed()
    bd, c = solve(bins)
    assert 0 < BD < 2 * AB < AC
    assert H * max(bd[-1], c[-1]) < GRID
    return dict(
        source=source,
        direct_marks_sha256=digest,
        arrivals_per_group=len(bins),
        h_per_A_tick=str(H),
        units_per_A_initial_light_tick=GRID,
        arc_lengths=ARCS,
        B_and_D=bd,
        C=c,
        arrival_margin_units=PAD,
        measured_expansion=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
