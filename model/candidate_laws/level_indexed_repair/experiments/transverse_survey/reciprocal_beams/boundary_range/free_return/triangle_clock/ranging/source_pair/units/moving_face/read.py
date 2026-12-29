"""Two moving-face reconstructions of the same registered ten-ticket excursion."""

import json
from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FREE = HERE.parents[4]
lab = run_path(str(FREE / "read.py"))

# Positions and time units in the control are choices of the two witnesses.
BASE = {
    47: 0,
    26: Q(1, 2),
    13: 1,
    4: Q(5, 2),
    15: 3,
    30: Q(11, 4),
    51: 2,
    76: Q(7, 4),
    101: Q(5, 4),
    70: Q(1, 4),
}
ROUTE = (47, 26, 13, 4, 15, 30, 51, 76, 101, 70, 47)


def excursion():
    raw = lab["load"](FREE / "held-books.json.gz")["1503/11"]["flights"]
    reader = lab["Reader"](lab["site_books"](1503, 11))
    for flight in raw[:13]:
        path, legs = reader.read(flight, 47)
    cuts = {rec[2]: i + 1 for i, (_, _, rec) in enumerate(legs) if rec and rec[0] == 47}
    start, end = cuts[1853], cuts[1854]
    assert tuple(path[start : end + 1]) == ROUTE
    assert legs[start - 1][0] == (30, 1, 613)
    assert legs[start][0] == (47, 2, 623) and legs[end - 1][0] == (70, 1, 603)
    return legs[start:end]


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def compare():
    legs = excursion()
    holds = {u: Q(1, 8) for u in BASE}
    holds.update({47: Q(1, 4), 15: Q(26)})
    t = Q(0)
    stamps = []
    for (u, v), (ticket, issue, receipt) in zip(pairwise(ROUTE), legs, strict=True):
        assert ticket[0] == issue[0] == u and receipt[0] == v
        if u == 15:
            rest = t
        sent = t + holds[u]
        t = sent + abs(BASE[u] - BASE[v])
        stamps.append((u, v, sent, t))
    duration = t
    assert rest == Q(29, 8) and duration == Q(133, 4)
    # No issue or receipt on the route in the interior of 15's pause.
    assert all(not rest < z < rest + 26 for _, _, s, t in stamps for z in (s, t))

    def displacement(date):
        elapsed = date - rest
        if 0 < elapsed < 5:
            return Q(3, 5) * elapsed
        if 5 <= elapsed <= 21:
            return Q(3)
        if 21 < elapsed < 26:
            return Q(3, 5) * (26 - elapsed)
        return Q(0)

    def position(site, date, sign):
        offset = displacement(date)
        return (BASE[site], {13: offset, 51: sign * offset}.get(site, Q(0)))

    intervals = sorted(
        {
            Q(0),
            duration,
            rest,
            rest + 5,
            rest + 21,
            rest + 26,
            *(z for _, _, s, t in stamps for z in (s, t)),
        }
    )
    measured = []
    for sign in (1, -1):
        for u, v, start, end in stamps:
            dx = sub(position(v, end, sign), position(u, start, sign))
            assert dx == (BASE[v] - BASE[u], 0)
            assert dot(dx, dx) == (end - start) ** 2 and end > start
        clock = {}
        for site in BASE:
            proper = Q(0)
            for start, end in pairwise(intervals):
                dx = sub(position(site, end, sign), position(site, start, sign))
                ds2 = (end - start) ** 2 - dot(dx, dx)
                ratio = Q(4, 5) if dx[1] else Q(1)
                dtau = ratio * (end - start)
                assert ds2 == dtau**2 and dtau > 0
                proper += dtau
                clock[site, end] = proper
        a, b, c = (position(h, duration / 2, sign) for h in (47, 13, 51))
        ab, ac, bc = sub(b, a), sub(c, a), sub(c, b)
        area = abs(ab[0] * ac[1] - ab[1] * ac[0]) / 2
        range2 = dot(bc, bc)
        # A direct question and immediate answer both fit in the 16-unit rest.
        assert 4 * range2 < 16**2
        measured.append((clock, area, range2))
    first, second = measured
    assert first[0] == second[0]
    assert [row[1:] for row in measured] == [(Q(3, 2), 1), (Q(9, 2), 37)]
    assert all(
        first[0][h, duration] == duration - (2 if h in (13, 51) else 0) for h in BASE
    )
    optical = json.loads((HERE.parents[2] / "held-readings.json").read_text())[
        "results"
    ]

    def six(mask):
        return [
            optical[f"1503/{mask}/{target}"][mode]["localReferenceIntervals"]
            if optical[f"1503/{mask}/{target}"][mode]
            else None
            for target in (13, 51, 1)
            for mode in ("reply", "wait")
        ]

    assert [m for m in range(0, 16, 2) if six(m) != six(m + 1)] == [10]
    print("Grant 13 at 47, credits 1853 to 1854: 10 matched transfers.")
    print("Both interpretations: D = 133/4; identical local proper clock intervals.")
    print("Midpoint face areas: 3/2 and 9/2. Direct echo durations squared: 4 and 148.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("This reader requires assertions.")
    compare()
