"""Joint information and two volume constraints in the 33 and 38 comparison."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "together.py"))
R = T["R"]
DENSE = T["D"]

# Three times the coefficients on the logarithms of 2, 3 and 5.
K = (20, 9, -10)
N = (13, 0, -5)
SHARED = (22, 18, -20)
TRIPLES = (-31, -9, 20)
FIVE = (21, 9, -15)
PRICES = (K, N, SHARED, TRIPLES, FIVE)
LOGS = {1: (0, 0, 0), 2: (1, 0, 0), 3: (0, 1, 0), 5: (0, 0, 1), 8: (3, 0, 0)}


# 0<=u=(m-1)/(m+1)<=2/3, with ln(m)=2*atanh(u).
def logbound(m):
    u = F(m - 1, m + 1)
    assert 0 <= u <= F(2, 3)
    k = 90
    total = sum(2 * u ** (2 * i + 1) / (2 * i + 1) for i in range(k))
    return total, total + 2 * u ** (2 * k + 1) / ((2 * k + 1) * (1 - u * u))


BOUNDS = tuple(logbound(m) for m in (2, 3, 5))


def enclose(coef):
    return tuple(
        sum(q * ends[i ^ (q < 0)] for q, ends in zip(coef, BOUNDS, strict=True))
        for i in (0, 1)
    )


def rank(rows):
    a = [list(row) for row in rows]
    for i in range(5):
        j = next(j for j in range(i, 5) if a[j][i])
        a[i], a[j] = a[j], a[i]
        a[i] = [u / a[i][i] for u in a[i]]
        for j in range(i + 1, 5):
            a[j] = [u - a[j][i] * v for u, v in zip(a[j], a[i], strict=True)]
    return 5


def shape(y):
    i, j = sum(y[:2]), sum(y[2:])
    n = i + j
    z = (3 - i) * (3 - j) - 1
    s = F(4 - n, z)
    v = int(i == 2) + int(j == 2) + F(int(i == 1) + int(j == 1), z)
    return z, (F(1), F(n), s, v, F(n == 3))


def check_prices():
    rows = set()
    for y in product((0, 1), repeat=4):
        if sum(y) == 4:
            continue
        z, row = shape(y)
        rows.add(row)
        cases = []
        for a, b in product(R["D"][33], R["D"][38]):
            if (a, b) == (38, 33) or any(
                v and h in (a, b) for h, v in zip(R["TIPS"], y, strict=True)
            ):
                continue
            marks = T["marks"](R["path"]((a, b, *y)))
            cases.append(
                (
                    1,
                    sum(marks) - 2,
                    marks[1],
                    int(all(marks[:3])) + int(all(marks[i] for i in (1, 3, 4))),
                    int(all(marks)),
                )
            )
        assert len(cases) == z
        assert tuple(F(sum(c), z) for c in zip(*cases, strict=True)) == row
        for j in range(3):
            assert (
                K[j] - sum(c[j] * v for c, v in zip(PRICES[1:], row[1:], strict=True))
                == 3 * LOGS[z][j]
            )
    assert len(rows) == rank(rows) == 5
    for name, c in zip(("K", "n", "S", "V", "U"), PRICES, strict=True):
        lo, hi = enclose([F(q, 3) for q in c])
        assert 0 < lo <= hi and hi - lo < F(1, 10**25)
        print(name, float(lo))


def panels():
    data = R["check"]() + (DENSE["check"](), DENSE["check_a"]())
    output = {}
    for name, item in zip(("D1", "D2", "D47", "F", "A47"), data, strict=True):
        T["score"](name, item)
        law, _, cnt = item
        output[name] = item
        py = Counter()
        for row, p in law.items():
            py[row[2:]] += p
        # Predicted shared and local triple counts from exterior reports.
        vals = [sum(p * shape(y)[1][k] for y, p in py.items()) for k in range(5)]
        actual = [
            F(1),
            sum(cnt[1 << i] for i in range(5)) - 2,
            cnt[2],
            cnt[7] + cnt[26],
            cnt[31],
        ]
        assert vals[1] == actual[1] and vals[-1] == actual[-1]
        mismatch = enclose(
            [
                sum(
                    F(price[j], 3) * (v - w)
                    for price, v, w in zip(PRICES, actual, vals, strict=True)
                )
                for j in range(3)
            ]
        )
        if name == "D2":
            low = mismatch[0] - F(9034837450, 10**15)
            high = mismatch[1] - F(9034837449, 10**15)
            print(
                "D2 projected S,V residuals",
                float(actual[2] - vals[2]),
                float(actual[3] - vals[3]),
                "observed minus ceiling",
                float(low),
                float(high),
            )
            assert F(842498098, 10**13) < low < high < F(842498099, 10**13)
        else:
            assert vals == actual
    return output


class D:
    def __init__(self, v, x=0, t=0):
        self.v = F(v)
        self.x = F(x)
        self.t = F(t)

    def __add__(a, b):
        if not isinstance(b, D):
            b = D(b)
        return D(a.v + b.v, a.x + b.x, a.t + b.t)

    __radd__ = __add__

    def __mul__(a, b):
        if not isinstance(b, D):
            b = D(b)
        return D(a.v * b.v, a.x * b.v + a.v * b.x, a.t * b.v + a.v * b.t)

    __rmul__ = __mul__

    def __neg__(a):
        return D(-a.v, -a.x, -a.t)

    def __sub__(a, b):
        return a + (-b)

    def __rsub__(a, b):
        return (-a) + b

    def recip(a):
        return D(1 / a.v, -a.x / a.v**2, -a.t / a.v**2)

    def __truediv__(a, b):
        return a * (b if isinstance(b, D) else D(b)).recip()

    def __rtruediv__(a, b):
        return b * a.recip()


def local(r):
    u, v, w = [z / (1 - z) for z in r]
    E = u + v + w
    B = u * v + v * w + w * u
    d = 3 + 2 * E + B
    return B / d, 2 + B / d - 3 / d


def tangent(name, data, X, T):
    law, _, counts = data
    x = D(X, 1, 0)
    t = D(T, 0, 1)
    q = D(F(144, 329))
    b = 1 / (3 - q - t)
    c = (3 - x - b - 5 * x * b) / (1 + 5 * x + 5 * b - 15 * x * b)
    a = 1 / (3 - x - c)
    va, ta = local([x, b, c])
    vb, tb = local([q, t, a])
    assert va.v == F(1, 5) and va.x == va.t == 0
    assert vb.v == counts[26] and va.v == counts[7]
    assert ta.v == sum(counts[i] for i in [1, 2, 4]) and tb.v == sum(
        counts[i] for i in [2, 8, 16]
    )
    assert vb.x > 0
    dx = -vb.t / vb.x

    def dg(z):
        return z.x * dx + z.t

    assert dg(vb) == 0
    rates = [x, c, q, t]
    assert R["lists"](tuple(z.v for z in rates)) == law
    raw = {}
    for y in product([0, 1], repeat=4):
        if sum(y) == 4:
            continue
        z, _ = shape(y)
        raw[y] = z * prod(
            rate if i else 1 - rate for i, rate in zip(y, rates, strict=True)
        )
    norm = sum(raw.values())
    rows = [sum((w / norm) * shape(y)[1][k] for y, w in raw.items()) for k in range(5)]
    _, n, s, v, u = rows
    assert dg(n + s) == dg(ta + tb) and dg(v) == 0
    dh = enclose(
        [
            sum(dg(w / norm) * LOGS[shape(y)[0]][j] for y, w in raw.items())
            for j in range(3)
        ]
    )
    assert dh[1] < 0 and dg(ta) > 0 and dg(ta + tb) > 0 and dg(n) > 0 and dg(s) < 0
    k = -dg(tb) / dg(ta)
    g = (-dh[1] / dg(ta), -dh[0] / dg(ta))
    gain = enclose([-1, 1, 0])
    assert dh[0] + gain[0] * dg(ta + tb) > 0
    assert dg(tb) < 0 and dg(s) < 0
    print(
        name,
        "dV38/dx",
        float(vb.x),
        "dx",
        float(dx),
        "dH",
        float(dh[0]),
        "dT33",
        float(dg(ta)),
        "dT38",
        float(dg(tb)),
        "dS",
        float(dg(s)),
        "k",
        float(k),
        "g",
        float(g[0]),
        "dI",
        float(dh[0] + gain[0] * dg(ta + tb)),
    )
    return k, g, -dg(s) / dg(ta)


def check():
    check_prices()
    p = panels()
    ka, ga, qa = tangent("A47", p["A47"], F(25, 64), F(19, 47))
    kd, gd, qd = tangent("D47", p["D47"], F(16, 41), F(20, 47))
    assert ka > kd > 0 and ga[0] > gd[1] > 0
    assert 0 < qa < qd
    print("shared subtraction coefficients", float(qa), float(qd))
    lo = (gd[0] - ga[1]) / (ka - kd)
    hi = (gd[1] - ga[0]) / (ka - kd)
    assert F(-329947, 10**6) < lo <= hi < F(-329946, 10**6)
    print("forced gain at 38", float(lo), float(hi))
    return tuple(p.values())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
