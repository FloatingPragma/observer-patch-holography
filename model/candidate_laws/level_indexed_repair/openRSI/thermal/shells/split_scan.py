"""4300 on releases 3892 and 3894. Exact tests for SPLIT_SCAN.md."""

from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "neighbour_clocks.py"))
C = READ["C"]
W = 4300


def archives():
    data = decompress((HERE / "common_rates.json.gz").read_bytes())
    assert sha256(data).hexdigest() == C["DIGEST"]
    paths = {row[0]: row for row in json.loads(data)}
    _, links, _, book = C["N"]["read"]()
    assert len(paths) == 520 and sum(book[W][3:]) == 370
    READ["check_inputs"](paths, book)
    readings = READ["readings"]({h: paths[h] for h in (3892, 3894)}, links, 4720)
    for h, marks in [(3892, [56, 58, 60, 166, 168]), (3894, [2, 50, 52, 66, 154])]:
        assert [i for i, u in enumerate(paths[h]) if u == W] == marks
        i, _, j, k, _ = marks
        w, _, x, y, _, z = readings[h]
        if h == 3892:
            assert x < i < j < y < z < k
        else:
            assert i < w < x < j < k < y
        for row in zip(*readings[h].values(), strict=True):
            first, _, left, right, _, last = row
            if h == 3892:
                assert last - right >= 2 * (right - left)
            else:
                assert 13 * (right - left) <= 8 * (left - first)
    bright = run_path(str(HERE.parents[2] / "three_phase.py"))["bright"]
    for step in (2, 1, 3):
        for result in range(3):
            assert bright(371 % 3, step, 1, result) == (result == (371 + step) % 3)
    return paths


def lists(paths, n):
    def span(h, start, end):
        triples = {
            tuple(paths[h][k - n + 1 : k + 1]) for k in range(start + 1, end + 1)
        }
        assert len(triples) == end - start and all(len(x) == n for x in triples)
        return triples

    a, b, c, d = (
        span(3892, 60, 166),
        span(3894, 52, 66),
        span(3894, 2, 52),
        span(3892, 56, 60),
    )
    assert [len(x) for x in (a, b, c, d)] == [106, 14, 50, 4]
    assert not (b & (c | d) or d & (a | b))
    return a, b, c, d


def minimum(m, n, k, h):
    return min(Q(m - k + k * x, (n - k) * h + k * x) for x in (1, h))


def ratio(rows, expensive, h):
    a, b, c, d = [len(r) + (h - 1) * len(r & expensive) for r in rows]
    return Q(a * c, b * d)


def contrasts(paths):
    edge = lists(paths, 2)
    a, b, c, d = edge
    assert b < a and d < c and (c - d) < (a - b)
    turn = lists(paths, 3)
    a, b, c, d = turn
    assert len(a & b) == 8 and len(c & d) == 3
    assert d - c == {(4300, 4511, 4300)}

    def low(h):
        return minimum(106, 14, 8, h) * minimum(50, 4, 3, h)

    for h in (1, 7, 8, 16, Q(98, 6), 17, 21, 22, 47, 48, 100):
        assert ratio(edge, edge[1] | edge[3], h) == (1 + Q(92, 14 * h)) * (
            1 + Q(46, 4 * h)
        )
        high = (b if 6 * h <= 98 else b - a) | (d if h <= 47 else d - c)
        assert ratio(turn, high, h) == low(h)
    assert ratio(turn, (b - a) | d, 22) == Q(106 * 113, 140 * 88) < 1

    # Add one unit at every 4300 receipt after multiplying step costs
    # by a multiple of three. This also realizes all native sectors at W.
    def marked(rows, high, h):
        return [
            sum(300 * (h if x in high else 1) + (x[-1] == W) for x in r) for r in rows
        ]

    assert marked(edge, set(), 1) == [31801, 4201, 15002, 1202]
    r, s, t, u = marked(turn, (b - a) | d, Q(219, 10))
    assert (r, s, t, u) == (31801, 41821, 33812, 26282)
    assert r * t < s * u
    assert low(Q(79208, 10000)) > Q(13, 4) > low(Q(79210, 10000))
    assert low(Q(215495, 10000)) > 1 > low(Q(215496, 10000))
    print("Edges require R > 1. With turn prices, R at contrast 22 can be", low(22))


def reading(t, u, response):
    a = Q(response(u) - response(0), u)
    b = Q(response(t + u) - response(u), t)
    c = Q(response(t + u) - response(0), t + u)
    assert (t + u) * c == u * a + t * b
    if a == b:
        assert a == c
        return None
    assert (c - a) / (b - c) == Q(t, u)
    return (c - a) / (b - a)


def synthetic():
    # Supply an antiderivative, with no apparatus calibration needed.
    assert reading(1, 2, lambda x: Q(x * x, 6)) == Q(1, 3)
    assert reading(1, 2, lambda x: Q(x, 2)) is None
    for t, u in (
        (106, 4),
        (14, 50),
        (319, 14),
        (43, 152),
        (1, 2),
        (2, 4),
        (1000000, 1000001),
    ):
        theta = Q(t, t + u)
        for k in range(1, 6):
            assert (
                reading(t, u, lambda x: Q(x ** (k + 1), (k + 1) * (t + u) ** k))
                == theta
            )
        # Coefficients of the primitive's oscillatory part in units
        # of sqrt(3)/(6*pi), so there is no trig rounding at any stop.
        if (t + u) % 3:
            continue  # Equal-price examples need not realize the dial.
        for d, f in product(range(1, 14), repeat=2):
            if not d % 3 or d % 3 != f % 3:
                continue

            def osc(x):
                return sum(Q((0, 1, -1)[j * x % 3], j) for j in (d, f, d + f))

            assert osc(t + u) == 0 and osc(u) != 0
            assert reading(t, u, osc) == theta
    assert Q(106, 110) > Q(2, 3) > Q(8, 21) > Q(14, 64)
    assert Q(2, 3) - Q(8, 21) == Q(2, 7)


def check():
    contrasts(archives())
    synthetic()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
