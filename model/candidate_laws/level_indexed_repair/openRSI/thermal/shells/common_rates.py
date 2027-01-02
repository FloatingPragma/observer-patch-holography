"""Strict order certificates for clocks made from several books. See COMMON_RATES.md."""

from collections import deque
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
N = run_path(str(HERE / "nested_gaps.py"))
A, B = N["A"], N["B"]
DIGEST = "99582fef992a6241b6d5c72c98fa06553a8a6425bdb2e6c18f8ad950359ff012"
# Coefficient, release address, first and second A readings, first and second B readings.
FIVE = (
    (168, 3321, 3, 4, 3, 5),
    (434, 5393, 1, 5, 1, 6),
    (1303, 5873, 4, 5, 4, 6),
    (3230, 6114, 4, 2, 4, 3),
)
SIX = (
    (1226, 4716, 3, 4, 3, 5),
    (644, 5162, 1, 2, 1, 3),
    (1006, 5401, 7, 5, 7, 6),
    (603, 5632, 7, 2, 7, 3),
)
FOURTEEN = (
    (33638, 3321, 3, 4, 3, 5),
    (6034, 3894, 6, 1, 6, 2),
    (23390, 4085, 3, 4, 3, 4),
    (14306, 5628, 1, 5, 1, 6),
    (743, 5873, 4, 5, 4, 6),
)


def distances(links, u):
    d = {u: 0}
    q = deque([u])
    while q:
        v = q.popleft()
        for w in links[v]:
            if w in links:
                assert v in links[w]
                if w not in d:
                    d[w] = d[v] + 1
                    q.append(w)
    assert len(d) == len(links)
    return d


def readings(p, u, d):
    # Each position after zero is a new credit. Record costs through radius 100.
    dates = {}
    shells = [0] * 101
    for i, v in enumerate(p[1:], 1):
        k = d[v]
        if k < 101:
            shells[k] += 1
        if v == u:
            dates[i] = tuple(sum(shells[: j + 1]) for j in range(101))
    return dates


def cuts(rows, r, cert, shared=False):
    total = [0] * ((r + 1) * (1 if shared else 2))
    for weight, h, i, s, j, t in cert:
        a, b = rows[h]
        x, y = list(a), list(b)
        assert weight > 0 and x[i - 1] < y[j - 1] and x[s - 1] > y[t - 1]
        for k in range(r + 1):
            total[k] += weight * (a[x[s - 1]][k] - a[x[i - 1]][k])
            total[k if shared else k + r + 1] += weight * (
                b[y[j - 1]][k] - b[y[t - 1]][k]
            )
    print("Radius", r, "combined upper coefficients", total)
    assert max(total) <= 0


def window(a, b, wa, wb):
    def paid(q, w):
        return [(i, sum(c * v[k] for k, c in w.items())) for i, v in q.items()]

    x, y = paid(a, wa), paid(b, wb)
    lo = [v - u for i, u in x for j, v in y if i > j]
    hi = [v - u for i, u in x for j, v in y if i < j]
    return min(hi) - max(lo) if lo and hi else float("inf")


def two_gaps(a, i, j, k, spans=(1, 1)):
    x, y, z = (list(a).index(v) for v in (i, j, k))
    assert (y - x, z - y) == spans
    return [(v - u, w - v) for u, v, w in zip(a[i], a[j], a[k], strict=True)]


def controls(rows, small):
    first = {h: two_gaps(a, *list(a)[:3]) for h, (a, _) in rows.items() if h in small}
    assert {h for h, s in first.items() if s[15][0] > 12} == {
        h for h, p in small.items() if N["order"](p) == N["X"]
    }
    assert first[5873][:4] == [(1, 1), (5, 2), (14, 2), (24, 2)]
    assert first[3142][:4] == [(1, 1), (3, 4), (5, 6), (6, 6)]
    assert first[5873][15] == (38, 2) and first[3142][15] == (6, 6)
    assert all(u > v for u, v in first[5873][1:]) and all(
        u <= v for u, v in first[3142]
    )
    # All actual transfers in both intervals are inside the last tested balls.
    for h in (5873, 3142):
        i, j, k = list(rows[h][0])[:3]
        assert first[h][15] == (j - i, k - j)
    z = two_gaps(rows[4290][0], 46, 364, 378)
    assert max(Q(i, j) for i, j in z[:8]) == 6 and z[15] == (269, 14)
    assert min(Q(11 - 6, 11 + 6), Q(269 - 154, 269 + 154)) == Q(115, 423)
    z = two_gaps(rows[4941][0], 37, 137, 247, (3, 2))
    assert min(Q(i, j) for i, j in z[:8]) == Q(63, 53) and Q(*z[15]) == Q(10, 11)
    assert min(Q(63 - 53, 63 + 53), Q(11 - 10, 11 + 10)) == Q(1, 21)
    print("Release 4941 at 5170, two adjacent intervals", z[:8], z[15])
    z = two_gaps(rows[3142][1], 68, 210, 284, (1, 2))
    print("3142 at 4720", z[:8], z[15])
    assert min(Q(j, i) for i, j in z[:8]) == Q(37, 24) and Q(z[15][1], z[15][0]) == Q(
        37, 61
    )


def all_distances(rows):
    # A single shared profile. Allow an arbitrary nonnegative coefficient
    # on every uniform ball, including those covering the entire graph.
    def gap(h, k):
        b = list(rows[h][1].values())
        return b[3][k] - b[2][k], b[5][k] - b[3][k]

    def row(h, i, s, j, t, k):
        a, b = rows[h]
        x, y = list(a), list(b)
        assert x[i - 1] < y[j - 1] and x[s - 1] > y[t - 1]
        return a[x[s - 1]][k] - a[x[i - 1]][k] + b[y[j - 1]][k] - b[y[t - 1]][k]

    for k in range(101):
        p, q = gap(5873, k)
        assert 22 * q >= 31 * p
        p, q = gap(3142, k)
        dual = (
            14119 * row(4716, 3, 4, 3, 5, k)
            + 4699 * row(5628, 1, 5, 1, 6, k)
            + 4422 * row(5632, 7, 5, 7, 6, k)
        )
        assert 8946 * p - 9104 * q >= dual
    assert Q(*gap(5873, 15)) == Q(22, 31)
    w = {2: 198, 3: 118, 6: 116, 21: 133}
    assert min(window(a, b, w, w) for a, b in rows.values()) == 0
    p, q = (sum(c * gap(3142, k)[i] for k, c in w.items()) for i in (0, 1))
    assert Q(q, p) == Q(4473, 4552)
    assert Q(4473, 4552) * Q(74, 60) < Q(5, 4) == Q(37, 24) * Q(60, 74)
    print("At 4720, shared weights give at least 31/22 then strictly below 4473/4552")


def transition():
    # If a positive linear fractional function of t=x^2 has these endpoint
    # ratios at 0 and infinity, its values for t>0 are strictly between them.
    assert 4 * Q(4473, 4552) < 4 < 5 < 6 < 4 * Q(37, 24)
    assert 4 * Q(31, 22) > 5

    def bounds(i, j, k):
        a = Q(j * j - i * i, k * k - i * i)
        b = a * Q(k * k, j * j)
        return a, b

    a, b = bounds(4, 5, 6)
    assert (a, 1 - b) == (Q(9, 20), Q(44, 125))
    assert 0 < a < b < 1

    def f(x):
        return (1 + 1 / (1 + x * x)) / 2

    for x in (Q(1, 10**8), Q(1, 7), Q(1), Q(10**8)):
        d = f(4 * x) - f(6 * x)
        assert d > 0
        assert f(4 * Q(4473, 4552) * x) - f(5 * x) > a * d
        assert f(4 * Q(37, 24) * x) - f(5 * x) < -(1 - b) * d


def check():
    raw = decompress((HERE / "common_rates.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    sink, links, hand, book = N["read"]()
    paths = run_path(str(HERE / "acquire_common_rates.py"))["selection"](
        links, hand, book, sink
    )
    assert list(paths.values()) == json.loads(raw)
    assert len(paths) == 520 and sum(map(len, paths.values())) == 229132
    small = N["filtered"](paths)
    assert len(small) == 28
    da, db = (distances(links, u) for u in (A, B))
    assert max(max(da.values()), max(db.values())) == 100
    rows = {h: (readings(p, A, da), readings(p, B, db)) for h, p in paths.items()}
    cuts({h: rows[h] for h in small}, 5, FIVE)
    cuts(rows, 6, SIX)
    cuts({h: rows[h] for h in small}, 14, FOURTEEN, True)
    bad = {h for h, (a, b) in rows.items() if window(a, b, {6: 3}, {5: 2, 6: 1}) <= 0}
    assert bad == {4716, 5401, 5632} and not bad.intersection(small)
    for wa, wb, bound in [
        ({7: 7509}, {1: 6297, 2: 2110, 5: 1086, 6: 5136}, 20488),
        ({15: 1}, {15: 1}, 3),
    ]:
        assert min((window(a, b, wa, wb), h) for h, (a, b) in rows.items()) == (
            bound,
            4716,
        )
    controls(rows, small)
    all_distances(rows)
    transition()
    print(
        "520 releases, 229132 payments, shortest radii 6 then 7 independently, 15 shared"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
