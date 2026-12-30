"""Predict changes of squared work lengths from completed, independently signed turns."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import pairwise
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXP = next(p for p in HERE.parents if p.name == "experiments")
SOURCE = (
    EXP / "particle_identification/photon/three_flights/pilot/radar/source/retained"
)
E = run_path(str(HERE.parent / "read.py"))
L = run_path(str(SOURCE / "common_clock/read.py"))
J = run_path(str(SOURCE / "joint_calibration/read.py"))
load = E["load"]
F, R = E["F"], E["R"]


def paid(chart, books):
    balance, counts = Counter(), Counter()
    for h, page in books.items():
        u = int(h)
        doors, lanes = chart[h]
        for w in bytes.fromhex(page):
            assert w < 6
            if w < 3:
                balance[u, doors[w]] += 1
                counts[u] += 1
            else:
                balance[lanes[w - 3], u] -= 1
    assert not any(balance.values())
    return counts


def commission(row):
    chart = row["chart"]
    counts = paid(chart, row["proof"])
    interior = {}
    for u, n in counts.items():
        assert n == 3
        word = bytes.fromhex(row["proof"][str(u)])
        assert sorted(x for x in word if x < 3) == [0, 1, 2]
        interior[u] = chart[str(u)][0]
    return interior


def response(graph, subset=None):
    if subset is None:
        subset = set(graph)
    return inverse(
        tuple(
            (i, tuple(sorted(v for v in graph[i] if v in subset)))
            for i in sorted(subset)
        )
    )


@cache
def inverse(edges):
    # Exact sparse Schur elimination. In reverse order reconstruct only
    # the diagonal and pairs needed along original and filled edges.
    a = {i: {i: Q(3), **{v: Q(-1) for v in adj}} for i, adj in edges}
    assert all(i in a[v] for i, adj in edges for v in adj)
    steps = []
    while a:
        i = min(a, key=lambda v: len(a[v]))
        row = a.pop(i)
        pivot = row.pop(i)
        assert pivot > 0
        coeff = {v: -val / pivot for v, val in row.items()}
        for v in row:
            del a[v][i]
            for w, f in coeff.items():
                a[v][w] = a[v].get(w, 0) + row[v] * f
        steps.append((i, pivot, coeff))
    g = {}
    for i, p, c in reversed(steps):
        for v in c:
            g[i, v] = g[v, i] = sum(x * g[u, v] for u, x in c.items())
        g[i, i] = 1 / p + sum(x * g[u, i] for u, x in c.items())
    assert all(3 * g[i, i] - sum(g[i, v] for v in adj) == 1 for i, adj in edges)
    return {(i, v): g[i, i] + g[v, v] - 2 * g[i, v] for i, adj in edges for v in adj}


def squared(chart, bids, active, path, q):
    def counts(h):
        row = (
            bids[f"{q}/{h}"]
            if h is not None
            else bids.get("0/None", bids.get(f"{q}/None"))
        )
        col = paid(chart, row)
        assert col.keys() <= active
        return col

    blank = counts(None)
    cols = {h: counts(h) for h in set(path)}

    # The blank cancels in the reciprocal contrast.
    def a(x, y):
        return cols[x][y] - blank[y]

    return [Q(a(u, u) + a(v, v) - a(u, v) - a(v, u), 3 * q) for u, v in pairwise(path)]


def ordinals(row, wait):
    """Which ordinary payment immediately follows the active reply?"""
    omit = {u: set() for u in (F, R)}
    for block in row["extra"]:
        for sender, receiver, *_, i, j in block["tickets"]:
            if int(sender) in omit:
                omit[int(sender)].add(i)
            if int(receiver) in omit:
                omit[int(receiver)].add(j)

    def ordinary(h, stop=None):
        word = bytes.fromhex(row["words"][str(h)])
        return [w for j, w in enumerate(word[:stop]) if j not in omit[h]]

    def incoming(h, v):
        return row["chart"][str(h)][1].index(v) + 3

    def outgoing(h, v):
        return row["chart"][str(h)][0].index(v)

    assert ordinary(R).count(outgoing(R, F)) == ordinary(F).count(incoming(F, R))
    assert ordinary(F).count(outgoing(F, R)) == ordinary(R).count(incoming(R, F))
    launches = {}
    for block in row["extra"]:
        crest = block["decoded"]
        tickets = block["tickets"]
        gate = tickets[0][-2]
        if block["role"] == "tag":
            k = ordinary(F, gate).count(outgoing(F, R))
            assert (
                ordinary(R, next(t[-1] for t in tickets if int(t[1]) == R)).count(
                    incoming(R, F)
                )
                == k
            )
            launches[crest] = k
            continue
        k = launches[crest]
        end = next(t[-1] for t in tickets[-3:] if int(t[1]) == F)
        a, b = ordinary(R, gate), ordinary(F, end + 1)
        assert a.count(outgoing(R, F)) == b.count(incoming(F, R)) == k + wait - 1
        assert ordinary(R)[len(a)] == outgoing(R, F)
        assert ordinary(F)[len(b)] == incoming(F, R)
        assert a.count(incoming(R, E["RC"])) == k + wait
        assert b.count(incoming(F, E["FC"])) == (k + wait if crest == 2 else 12)
        assert (len(a) + 1, len(b) + 1) == {
            (2, 1): (46, 47),
            (2, 2): (52, 53),
            (3, 1): (70, 71),
            (3, 2): (75, 75),
        }[crest, wait]
    assert launches == {2: 7, 3: 11}


def crest(panel):
    parent = load(HERE.parent / "books.json.gz")
    assert len(panel) == 4
    errors = {96: [], 384: []}
    for key, cuts in panel.items():
        original = parent[key]
        ordinals(original, int(key.split("/")[2]))
        assert set(cuts) == {"2", "3"}
        for crest, row in cuts.items():
            for h, b in row["cut"].items():
                assert original["words"][h].startswith(b)
            raw = bytes.fromhex(row["cut"][str(F)])
            decoded = E["decode"](raw, R, E["RD"], E["FC"], original["chart"][str(F)])
            assert decoded[-1][:3] == (
                int(crest),
                {2: 7 + int(key.split("/")[2]), 3: 12}[int(crest)],
                len(raw),
            )
            pairs = []
            for kind in ("narrow", "wide"):
                survey = row[kind]
                active = commission(survey)
                assert (set(active) == {F, R}) == (kind == "narrow")
                r = response(active)[F, R]
                vals = [
                    squared(survey["chart"], survey["bids"], active.keys(), [F, R], q)[
                        0
                    ]
                    for q in (96, 384)
                ]
                pairs.append((r, *vals))
            (a, m, n), (b, x, y) = pairs
            assert len(active) == 24 and (a, b) == (Q(1, 2), Q(49, 76))
            assert m == n == a
            for q, small, big in ((96, m, x), (384, n, y)):
                error = abs(small + b - a - big)
                assert 0 < error < abs(small - big)
                errors[q].append(error)
    assert max(errors[96]) == Q(49, 76) - Q(23, 36)
    assert max(errors[384]) == Q(31, 48) - Q(49, 76)
    print(
        "Crest pairs measured after eight replies. Largest squared errors",
        {q: float(max(err)) for q, err in errors.items()},
    )
    print("Next ordinary return ordinals 8/9 and 12/13 on both windows.")


def loops(proofs):
    path = SOURCE / "common_clock"
    clocks = load(path / "clocks.json.gz")
    routes, times = L["clock_readings"](clocks)
    narrow = load(path / "aperture.json.gz")
    wide = load(path / "survey.json.gz")
    src = SOURCE / "joint_calibration"
    guides = load(SOURCE / "guide.json.gz")
    shots = load(src / "books.json.gz")

    def anchor(sector):
        arm = J["surveyed_path"](guides[f"{sector}/1/vacant/2/0"], sector, 1)
        return J["lengths"](shots[f"{sector}/1/vacant"]["ruler"], arm, 96)[0]

    optical = load(SOURCE / "off_path.json.gz")

    def duration(sector):
        key = f"{sector}/1/vacant/2/0"
        return J["R"]["decode"](optical[key], key, False)[0][1]

    gain = (duration(4) - duration(2)) / (anchor(4) - anchor(2))
    totals = {}
    unrestricted = load(HERE / "common.json.gz")
    assert unrestricted.keys() == routes.keys()
    matched = {}
    assert len(routes) == 8 and len(proofs) == 16
    for key, route in routes.items():
        graph = commission(proofs[key])
        chart = proofs[key]["chart"]
        n = response(graph, set(route))
        w = response(graph)
        short = squared(chart, narrow[key]["route"], set(route), route, 384)
        forecast = [
            s + w[e] - n[e] for e, s in zip(pairwise(route), short, strict=True)
        ]
        full = squared(chart, wide[key], graph.keys(), route, 384)
        baseline = [w[e] for e in pairwise(route)]
        held96 = squared(chart, wide[key], graph.keys(), route, 96)
        issued = {int(u): J["survey_counts"](s) for u, s in unrestricted[key].items()}
        assert set(issued) == set(route)
        free = [
            Q(issued[x][x] + issued[y][y] - issued[x][y] - issued[y][x], 3 * 96)
            for x, y in pairwise(route)
        ]
        matched[key] = [
            sum(map(sqrt, vals)) * gain - times[key] for vals in (held96, free)
        ]
        assert -0.45 < matched[key][0] < -0.32
        assert -0.032 < matched[key][1] < -0.019
        print(key, "restricted and unrestricted at 96, errors", matched[key])
        assert all(p > 0 for p in forecast)
        totals[key] = tuple(
            sum(map(sqrt, v)) for v in (short, forecast, full, baseline)
        )
        assert len(route) - 1 == 2 * times[key]
        assert abs(totals[key][1] - totals[key][2]) < 0.008
    standard = 23 / totals["4/3/1603"][2]
    for key, (short, corrected, full, base) in totals.items():
        t = times[key]
        assert abs(matched[key][1]) < abs(full * gain - t)
        # Even allowing half a mark on either side of each date, a single
        # multiplicative conversion on both raw lengths is impossible.
        assert (t - 0.5) / short > (t + 0.5) / full
    print("One narrow/broad pair", totals["4/3/1603"][:3])
    for c in (standard, gain):
        worst = []
        for col in range(4):
            errors = [vals[col] * c - times[k] for k, vals in totals.items()]
            if col == 0:
                assert max(errors) < -1
            else:
                assert max(map(abs, errors)) < 0.5
                if c == gain:
                    assert max(errors) < -0.32
            worst.append(max(map(abs, errors)))
        limits = (
            (1.695, 0.013904, 0.010385, 0.014865)
            if c == standard
            else (2.09, 0.427586, 0.427568, 0.426266)
        )
        assert all(e < limit for e, limit in zip(worst, limits, strict=True))
        print(
            "Gain", c, "worst errors for narrow, corrected, wide, complete turns", worst
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    books = load(HERE / "books.json.gz")
    crest(books["echo"])
    loops(books["loop"])
