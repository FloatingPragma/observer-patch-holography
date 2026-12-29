"""Read the counters along single journals and compare disjoint return clocks."""

from collections import defaultdict, Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
WIDTHS = HERE.parents[1] / "collective_current/flight_clocks/contact_clocks/widths"
clock = runpy.run_path(str(WIDTHS / "clocks.py"))
reader = runpy.run_path(str(HERE / "read.py"))
KINDS = ("single", "either")


def area(a, b, c):
    return (b[0]-a[0])*(c[1]-a[1]) - (c[0]-a[0])*(b[1]-a[1])


def discrepancy(points):
    """Greatest interior discrepancy from an endpoint chord (both hulls)."""
    best = Fraction(0), ()
    for sign in (-1, 1):
        hull = []
        for i, p in enumerate(points):
            while len(hull) >= 2 and sign * area(points[hull[-2]], points[hull[-1]], p) <= 0:
                hull.pop()
            hull.append(i)
        for i, k in zip(hull, hull[1:]):
            a, c = points[i], points[k]
            for j in range(i+1, k):
                diff = Fraction(abs(area(a, points[j], c)), c[0] - a[0])
                if diff > best[0]:
                    best = diff, (i, j, k)
    return best


def panel(sites, home, counts):
    group = clock["subset"](sites, clock["ZONES"][home])
    graph, marks, incoming = clock["graph"](group)
    dates = clock["label"](graph)
    x, y = sorted(set(group[home][0]) - {0})
    doors = {s: k for k, s in enumerate(group[home][0])}
    last, seen, ordinal = None, False, 0
    history = []
    stamped = {}
    for issue, peers in clock["groups"](group[home]):
        if not issue:
            assert not seen
            ordinal += 1
            event = home, ordinal
            signals = x in peers, y in peers
            assert marks[event][1] == peers
            seen = True
            if 0 in peers:
                readings = tuple(reader["counters"](list(reader["answers"](history, name)))[0]
                                 for name in KINDS)
                label, t = dates[event]
                stamped[event] = ((label, len(peers)), t, readings, marks[event][0])
        else:
            if seen:
                first = doors[peers[0]]
                history.append((*signals, first))
                if (signals[0] != signals[1]) and first != 2:
                    counts["retained"] += 1
                    if last is not None:
                        counts["predicted"] += 1
                        assert (last+1) % 3 == first
                seen = False
            for peer in peers:
                if last is not None:
                    assert (last+1) % 3 == doors[peer]
                last = doors[peer]
    assert not seen
    return [stamped[event] for event in incoming[0, home]]


def audit():
    counts = Counter()
    worst = {k: (Fraction(0), ()) for k in KINDS}
    for setting, sites in clock["records"](held=True):
        panels = {h: panel(sites, h, counts) for h in clock["LISTENERS"]}
        offers = list(clock["broadcasts"](sites[0]))
        for a, b in combinations(panels, 2):
            by_label = defaultdict(list)
            for e in offers:
                if a in e and b in e:
                    la, ta, ca, na = panels[a][e[a]-1]
                    lb, tb, cb, nb = panels[b][e[b]-1]
                    by_label[la, lb].append((ta, tb, ca, cb, na, nb, e[a], e[b]))
            for rows in by_label.values():
                counts["groups"] += 1
                if len(rows) < 3:
                    continue
                counts["compared"] += 1
                assert all(x[0]-rows[0][0] == x[1]-rows[0][1] for x in rows)
                assert all(x[0] < y[0] and (y[0]-x[0]) % 2 == 0 for x, y in zip(rows, rows[1:]))
                for side, receiver in enumerate((a, b)):
                    for col, kind in enumerate(KINDS):
                        points = [((r[0]-rows[0][0])//2, r[2+side][col]) for r in rows]
                        err, where = discrepancy(points)
                        if err > 1:
                            counts[kind] += 1
                        if err > worst[kind][0]:
                            detail = [(points[i], rows[i][4:]) for i in where]
                            worst[kind] = err, (setting, (a, b), receiver, detail)
    return counts, worst


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(audit())
