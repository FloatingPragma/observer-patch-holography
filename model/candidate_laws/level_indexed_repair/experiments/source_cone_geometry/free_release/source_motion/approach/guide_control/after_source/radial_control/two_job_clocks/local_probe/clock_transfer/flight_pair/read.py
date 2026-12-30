"""Recover the flights and bound their duration difference using separate clock tickets."""

from fractions import Fraction as Q
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
AFFINE = run_path(str(HERE.parent / "affine/read.py"))
FORK = AFFINE["FORK"]
load = FORK["READER"]["load"]


def ledger(book, chart):
    parents, pages = FORK["history"](book, chart)
    paired = {a: b for b, ps in parents.items() for a in ps if a[0] != b[0]}
    issues = {}
    for u, words in pages.items():
        start = len(bytes.fromhex(book["prior"][str(u)]))
        issues[u] = [(u, j) for j, w in enumerate(words, 1) if j > start and w % 8 < 3]
        assert all(e in paired for e in issues[u])
    return parents, pages, paired, issues


def follow(first, target, table):
    _, pages, paired, issues = table
    route = []
    u = first
    while True:
        stop = paired[u]
        route.append((u, stop, pages[u[0]][u[1] - 1]))
        if stop[0] == target:
            return route
        assert len(route) < 12
        u = next(t for t in issues[stop[0]] if t > stop)


def rates(y, o, p, table, marks):
    """Cross only on paid clock-calibration contacts. No science timestamps."""
    _, _, paired, issues = table
    X, F, K = marks
    bins = []
    for j in (11, 149):
        # Both requests reach P before its reply turn at the same appointment.
        def job(u, v, after):
            return next(t for t in issues[u] if t > after and paired[t][0] == v)

        via_y = paired[job(y, p, F[j - 1])]
        via_x = paired[job(15, p, X[j - 1])]
        y_back = paired[job(p, y, max(via_y, via_x))]
        x_back = paired[job(p, 15, max(via_y, via_x))]
        assert F[j - 1] < y_back < F[j]
        assert X[j] < x_back < X[j + 1]
        # Last O issue arriving before the F mark. First turn back to O after it.
        before = max(v for v in issues[o] if paired[v][0] == y and paired[v] < F[j - 1])
        after = paired[job(y, o, F[j - 1])]
        assert job(y, o, F[j - 1]) < F[j]
        lo = sum(t < before for t in K)
        hi = 1 + sum(t < after for t in K)
        assert K[lo - 1] < before and after < K[hi - 1]
        bins.append((lo, hi))
    (a, b), (c, d) = bins
    assert c - b >= 135 and d - a <= 141
    return tuple(bins)


def fit(parents, marks):
    # Assign equal pilot periods and extend to every unmarked event.
    fixed = {
        node: 2 * j + offset
        for series, offset in zip(marks, (-1, -1, 0), strict=True)
        for j, node in enumerate(series, 1)
    }
    scale = len(parents) + 1
    dates = {}
    for node in TopologicalSorter(parents).static_order():
        minimum = 1 + max((dates[v] for v in parents[node]), default=-scale)
        if node in fixed:
            assert minimum <= fixed[node] * scale
            dates[node] = fixed[node] * scale
        else:
            dates[node] = minimum


def test(chart, study, book, tag, original, expected):
    c, p, y, f, o = study["members"]
    assert p == 12
    target = original["landed"]
    assert target in (f, o)
    table = ledger(book, chart)
    parents, _, paired, issues = table

    def heard(u, v):
        return [paired[i] for i in issues[v] if paired[i][0] == u]

    X, F, K = marks = (heard(15, 8), heard(y, f), heard(o, study["clocks"][str(o)]))
    assert all(len(t) == 153 for t in marks)
    fit(parents, marks)
    gates = rates(y, o, p, table, marks)
    assert book["costs"] == [1 if tag == "reverse" else 2, 2, 2 if target == o else 0]
    assert book["land"] == [target] * (1 if tag == "withheld" else 2)
    assert [[len(x) - 1 for x in side] for side in book["bids"]] == [expected, expected]
    for side in book["bids"]:
        for home, trials in zip((25, c), side, strict=True):
            assert not any(trials[:-1])
            words = trials[-1]
            attempt = ledger(dict(prior={u: "" for u in words}, words=words), chart)
            assert attempt[3][home] == [(home, 1)] and len(attempt[2]) == 1
    old = ledger(original, chart)
    standard = follow(old[3][15][0], target, old)

    def path(route):
        return [u[0] for u, _, _ in route] + [route[-1][1][0]]

    def tickets(route):
        return [(u[0], v[0], w) for u, v, w in route]

    assert len(standard) == 11 and path(standard)[8:] == [15, p, y, target]

    def arm(after, long):
        first = next(v for v in issues[15] if v > X[after - 1])
        assert first < X[after]
        route = follow(first, target, table)
        assert path(route) == path(standard)[0 if long else 8 :]
        send, detect, _ = route[-1]
        if target == o:
            n = sum(t < detect for t in K)
            assert K[n - 1] < detect < K[n]
        else:
            # The landing at F is bracketed by F pilots arriving at Y.
            n = sum(t < send for t in F)
            assert F[n - 1] < send and detect < next(
                v for v in issues[f] if paired[v] == F[n]
            )
        if long:
            assert sum(first < t < route[7][1] for t in X) == 4
        return n, route

    # Decode the departure from the source book, excluding the paid preparation.
    launch = issues[15][int(tag in ("short", "reverse"))]
    q = sum(t < launch for t in X)
    assert q in (3, 4)
    date, one = arm(q, tag in ("long", "withheld"))
    if tag in ("long", "withheld"):
        assert tickets(one) == tickets(standard)
    assert date == (8 if len(one) == 11 else 4)
    # The two P calibration returns are in the Y book even with a suppressed second launch.
    paid = heard(y, p)
    assert len(paid) == (3 if tag == "withheld" else 4)
    if tag == "withheld":
        assert not any(X[39] < t < X[49] for t in issues[15])
        assert not any(F[39] < t < F[49] for t in issues[y])
        return gates, None
    # The second search window excludes the two calibration turns and the reset.
    start = next(t for t in issues[15] if X[39] < t < X[49])
    q2 = sum(t < start for t in X)
    assert q2 - q == 38
    last, _ = arm(q2, tag == "reverse")
    gap = last - date
    assert gap == {"long": 34, "short": 38, "reverse": 42}[tag]
    return gates, gap


def main():
    data = load(HERE / "books.json.gz")
    base = load(HERE.parent / "books.json.gz")
    assert set(data) == {"14", "18"} and data["14"] == data["18"]
    for width, panel in data.items():
        assert panel["roster"] == base[width]["roster"]
        for g in ("ring", "bypass"):
            for occ in ("0", "1"):
                study = panel["trials"][g][occ]
                prior = base[width]["trials"][g][occ]
                for pattern in ("233", "222"):
                    booking = [
                        test(
                            panel["roster"],
                            study,
                            study["runs"][pattern + "/" + tag],
                            tag,
                            prior["runs"][pattern + "/full"],
                            [2, 2 - int(occ)],
                        )
                        for tag in ("long", "short", "reverse", "withheld")
                    ]
                    assert len({row[0] for row in booking}) == 1
                    print(
                        width,
                        g,
                        occ,
                        pattern,
                        booking[0][0],
                        "landing gaps",
                        [row[1] for row in booking],
                    )
    low = Q(137, 140) * Q(135, 138)
    high = Q(139, 136) * Q(141, 138)
    assert low < Q(137, 140) < 1 < Q(139, 136) < high
    assert 37 * low - 35 == Q(541, 1288) > 0
    assert 39 * high - 41 == Q(-1709, 6256) < 0
    # Allow each instrument its own unknown period range. The product
    # of the three longest/shortest ratios controls both adverse cases.
    limit = min(37 * low / 35, 41 / (39 * high))
    assert limit == Q(256496, 254787)
    assert Q(501, 500) ** 3 < limit
    assert 37 * low / Q(501, 500) ** 3 > 35
    assert 39 * high * Q(501, 500) ** 3 < 41
    print("Both signs survive a max/min period ratio of 501/500 per pilot.")
    print(
        "First duration minus second, long first >",
        37 * low - 35,
        "long second <",
        39 * high - 41,
    )


if __name__ == "__main__":
    assert __debug__
    main()
