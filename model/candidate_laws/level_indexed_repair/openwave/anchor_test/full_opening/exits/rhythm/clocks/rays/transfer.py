"""One reference return and two distant readings on the same repeats."""

from collections import Counter, deque
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from bisect import bisect_left

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / "read.py"))
R = run_path(str(HERE / "read.py"))
PATHS = ((1, 2, 7, 8, 25, 32), (1, 2, 7, 20, 33))


def reports(g, slots):
    # Deltas from the last settled origin. A previous mark at most
    # that origin has relative value zero until a new mark arrives.
    v = range(38)
    table = [[(0, 0)] for i in v]
    credit = [0] * 38
    index = Counter()
    active = deque(v)
    stalled = 0
    while active:
        i = active.popleft()
        j = len(table[i])
        if j > len(g.rows[i]):
            continue
        op = g.rows[i][j - 1]
        a, b = table[i][-1]
        if op >= 251:
            payer = slots[i][op - 251]
            base = g.sent[payer][i][index[payer, i]]
            if base >= len(table[payer]):
                active.append(i)
                stalled += 1
                assert stalled <= 38
                continue
            index[payer, i] += 1
            a1, b1 = table[payer][base]
            a, b = max(a, a1), max(b, b1)
            credit[i] += 1
            if i == 0:
                a = credit[i]
            if i == 11:
                b = credit[i]
        table[i].append((a, b))
        active.append(i)
        stalled = 0
    assert all(len(table[i]) == 1 + len(g.rows[i]) for i in v)
    return table


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def events(g, route, u):
    start = g.sent[1][2][u - 1]
    leaf = g.via(start, route)
    arrival = g.via(leaf, route[::-1])
    end = bisect_left(g.sent[1][2], arrival) + 1
    return start, leaf, arrival, end


def observations(g, marks, v, idx):
    left, r, s = idx
    assert left < r < s and r - left == s - r
    w = g.rows[v]
    t = marks[v]
    first = w[left - 1 : r - 1]
    assert first == w[r - 1 : s - 1]
    a, b = sub(t[r - 1], t[left - 1])
    assert min(t[left - 1]) > 0
    # Compare the previous report as well as increments at each posting.
    prev = max(k for k in range(1, left) if w[k - 1] >= 251)
    assert w[prev - 1 : left - 1] == w[prev + r - left - 1 : r - 1]
    assert all(sub(t[j + r - left], t[j]) == (a, b) for j in range(prev - 1, r))
    return first, (a, b)


def source(report):
    a, b = report
    k = a - b
    t, extra = divmod(357 * a - 555 * k, 849)
    assert extra == 0 and 0 <= 5 * k <= 2 * t and t > 0
    return t, k


def at7(g, slots, t):
    at = g.got[7][2]
    nums = (100, 100 + t, 100 + 2 * t)
    cuts = [g.via(g.sent[1][2][n - 1], (1, 2, 7)) for n in nums]
    assert cuts == [at[n] for n in nums]  # The relay is receipt n+1 at 7.
    left, r, s = cuts
    w = g.rows[7][left - 1 : r - 1]
    assert w == g.rows[7][r - 1 : s - 1]
    h, b = [w.count(251 + slots[7].index(v)) for v in (2, 8)]
    k, d = divmod(357 * b - 246 * h, 99)
    assert h == t and d == 0
    return h, k


def table(t, k):
    p, r = divmod(3 * t + k, 17)
    q, s = divmod(65 * t + 16 * k, 357)
    assert r == s == 0 and 21 * q == t + 16 * p
    return p, q


def returns(g, route, t):
    a = [events(g, route, j) for j in range(100, 100 + 2 * t + 1)]
    shifts = [(u - v) for u, v in zip(a[t], a[0], strict=True)]
    assert shifts[0] == shifts[2] == 6 * t and shifts[3] == t
    for i in range(t + 1):
        assert [u - v for u, v in zip(a[i + t], a[i], strict=True)] == shifts
    out = [a[i][-1] - 100 - i for i in range(t)]
    return [a[i][1] for i in (0, t, 2 * t)], (min(out), max(out), out[0])


def balance():
    # Verify both columns of the door counts before using a source value.
    c = [(357, 0)] * 3 + [(283, 185), (357, 0), (283, 185)]
    c += [(246, 99), (266, 49)] * 2 + [(357, 0), (283, 185)]
    c += [(246, 99), (266, 49)] * 4 + [(195, 48), (189, 63)] * 6
    c += [(126, 42), (130, 32)] * 3 + [(0, 0)]
    assert len(c) == 39
    for u in range(38):
        assert all(u in R["D"][v] for v in R["D"][u] if v != 38)
        if u in R["BASE"]:
            assert c[u] == (357, 0)
        else:
            for t in range(2):
                extra = 357 * int(t == 1 and u in R["EXTRA"])
                assert 3 * c[u][t] == sum(c[v][t] for v in R["D"][u]) + extra
    return c


def compare():
    c = balance()
    control = {}
    n = 0
    for flip, cold, rows in R["archive"]():
        slots, h0, initial = R["X"]["initial"](1744, flip, cold)
        for pair, k, m, (setup, pages) in rows:
            g = C["Books"](slots, pages)
            marks = reports(g, slots)
            h, lane = h0, initial
            for donor in [34, 37] if pair else []:
                h, lane, _ = R["X"]["replay"](h, slots, [donor], lane)
            replay = [[] for _ in range(38)]
            span = R["replay"](slots, h, lane, k, m, pages, marks=replay)
            assert all(
                row[1:] == other for row, other in zip(marks, replay, strict=True)
            )
            t = R["T"][k, m]
            i, j = at7(g, slots, t)
            assert i == t and j == (k * t // m if m else 2)
            for u, w in enumerate(span):
                for code in range(248, 251):
                    assert 357 * w.count(code) == c[u][0] * i + c[u][1] * j
            p, q = table(i, j)
            loc = [g.sent[1][2][z - 1] for z in (100, 100 + t, 100 + 2 * t)]
            ref, delta = observations(g, marks, 1, loc)
            assert ref == ref[:6] * t and set(Counter(ref[:6]).values()) == {1}
            assert source(delta) == (i, j)
            echo = []
            for route, size in zip(PATHS, [p, q], strict=True):
                idx, ret = returns(g, route, t)
                echo.append(ret)
                word, reading = observations(g, marks, route[-1], idx)
                assert source(reading) == (i, j)
                assert table(*source(reading)) == (p, q)
                assert len(word) == 12 * size
                assert all(word.count(code) == 3 * size for code in range(251, 253))
                assert all(word.count(code) == 2 * size for code in range(248, 251))
            n += 1
            if not flip and not pair:
                print(
                    "Supply",
                    k,
                    m,
                    "T,K,P,Q",
                    i,
                    j,
                    p,
                    q,
                    "reports",
                    delta,
                    "echoes",
                    echo,
                )
                control[k, m] = echo
    assert n == 20
    assert control[2, 5] == [(5, 7, 7), (4, 6, 4)]
    assert control[0, 0] == [(6, 8, 7), (4, 6, 6)]


def bounds():
    samples = [(357, 0), (306, 51), (336, 63), (5, 2)]
    for t, k in samples:
        p, q = table(t, k)
        s = Q(k, t)
        assert Q(17 * p, 3 * t) == 1 + s / 3
        assert Q(357 * q, 65 * t) == 1 + 16 * s / 65
    # Three full-block comparisons. All variables are dimensionless.
    a, b, c = [
        (t * t, p * p, q * q)
        for t, k in (samples[0], samples[2], samples[3])
        for p, q in [table(t, k)]
    ]
    i, j, k = a
    left, m, n = b
    d, e, f = c
    det = i * (m * f - n * e) - j * (left * f - n * d) + k * (left * e - m * d)
    assert det == -84672
    print("Squared totals determinant", det)
    assert Q(357, 336) == Q(17, 16)
    assert Q(16492, 1000) ** 2 < 16 * 17 < Q(16493, 1000) ** 2
    # Error radius 1/50 of a turn including calibration.
    assert (Q(22, 7) * Q(28, 1000)) ** 2 < Q(1, 125)
    assert (Q(22, 7) * Q(2, 100)) ** 2 < Q(1, 250)
    u, v, w = Q(3, 16), Q(2, 5), Q(1, 6)
    assert 17 / w == 21 / u - 4 / v
    assert u / v == Q(15, 32)
    assert u / v * (1 + v / 3) / (1 + u / 3) == Q(1, 2)
    # Flat-lambda examples. Length unit one. Check both readings.
    for chi in (Q(1), Q(2)):
        for slope in (0, Q(1, 3), Q(16, 65)):
            radius = 1 / (chi - slope)

            def release(s):
                mass = s / (2 * (1 + chi * s))
                assert 1 - 2 * mass / radius == (1 + slope * s) / (1 + chi * s) > 0
                return mass / radius**3

            x, y, z = map(release, (u, v, w))
            assert z == 17 * x * y / (21 * y - 4 * x)
            assert 2 * x > y > 0
    print("Release and fringe comparisons checked")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    compare()
    bounds()
