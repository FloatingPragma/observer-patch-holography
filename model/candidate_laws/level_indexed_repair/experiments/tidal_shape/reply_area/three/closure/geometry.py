"""Which contacts are forced for every mixture of complete inlet cycles?"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from operator import itemgetter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE.parents[4] / "openRSI/community/paired/weights.py"))
P, rank = W["P"], W["rank"]
R, ORBITS = P["R"], P["ORBITS"]
N = 865
TARGET = (
    7042,
    7398,
    7482,
    3754,
    3838,
    4194,
    1974,
    7185,
    7237,
    7482,
    3742,
    3987,
    4039,
    1974,
)


def orders(signs):
    doors = [[] for _ in range(12)]
    for i, j in enumerate(ORBITS["PARENTS"], 1):
        doors[i].append(j)
        doors[j].append(i)
    for row in doors:
        row.extend([-1] * (3 - len(row)))
    for i, rev in zip((0, 3, 6, 8), signs, strict=True):
        if rev:
            doors[i].reverse()
    return doors


def cycles(d):
    left = ORBITS["openings"](d)
    assert len(left) == 126 * N
    for start in sorted(left):
        if start not in left:
            continue
        s = start
        t = []
        for _ in range(N):
            left.remove(s)
            t.append(s)
            s = ORBITS["advance"](d, s, 1)
        assert s == start
        yield t
    assert not left


def centres(d, tours):
    """Rows of the conditional uniformity tests, then the contact readings."""
    rows = [[1] * len(tours)]
    features = []
    for c, peers in R["CENTRES"].items():
        key = itemgetter(*peers)
        hist = [Counter((key(s), d[c][s[c]]) for s in t) for t in tours]
        labels = [sub for n in (1, 2, 3) for sub in combinations(peers, n)]
        marks = [[0] * len(tours) for _ in labels]
        for triple in product(range(3), repeat=3):
            blocked = {v for v, k in zip(peers, triple, strict=True) if d[v][k] == c}
            allowed = [v for v in peers if v not in blocked]
            for v in allowed[1:]:
                rows.append([h[triple, v] - h[triple, allowed[0]] for h in hist])
            for v in allowed:
                counts = [h[triple, v] for h in hist]
                for sub, m in zip(labels, marks, strict=True):
                    if (blocked | {v}).issuperset(sub):
                        for i, n in enumerate(counts):
                            m[i] += n
        features.extend(marks)
    assert len(rows) == 57 and len(tours) == 126
    assert features[2] == features[9]
    return rows, features


def balances(d, tours):
    """Position 6. A and B compare available choices with the outlet."""
    a, b, diff = [], [], []
    for t in tours:
        last = Counter((d[6][s[6]], d[7][s[7]] == 6, d[3][s[3]] == 6) for s in t)
        assert not any((v == 7 and tip) or (v == 3 and y) for v, tip, y in last)
        u, y_count, e = (
            sum(n for (v, _, _), n in last.items() if v == p) for p in (7, 3, -1)
        )
        a.append(u - sum(n for (v, tip, _), n in last.items() if v == -1 and not tip))
        b.append(y_count - sum(n for (v, _, y), n in last.items() if v == -1 and not y))
        diff.append(3 * u - 2 * e)
    return a, b, diff


def verify(d, tours):
    rows, z = centres(d, tours)
    a, b, diff = balances(d, tours)
    assert all(sum(r) == 0 for r in rows[1:] + [a, b, diff])
    assert [F(sum(r), 9) for r in z] == list(TARGET)
    assert rank(rows + [a, b]) == rank(rows + [a, b] + z) == 16
    return rows, z, a, b, diff


def defect(values):
    a, b, c, d, e, f, g = values
    u, v, w = a * b - N * d, a * c - N * e, b * c - N * f
    return (N * N * g - a * b * c + a * w + b * v + c * u) ** 2 - 4 * u * v * w


def gram(values):
    g = [[F(0)] * 3 for _ in range(3)]
    for i in range(3):
        g[i][i] = F(values[i], N)
    for k, (i, j) in enumerate(R["PAIRS"], 3):
        x = g[i][i] * g[j][j] - F(values[k], N)
        y = F(isqrt(x.numerator), isqrt(x.denominator))
        assert y > 0 and y * y == x
        g[i][j] = g[j][i] = y
    singles, pairs, triple = R["features"](g)
    assert all(x > 0 for x in (*singles, *pairs, triple))
    assert [x / 14 for x in (*singles, *pairs, triple)] == list(values)
    return g


SX = (0, 3, 3, 1, 1, 4, 0)
SY = (-2, -4, 0, -3, 1, -1, 3)


def polynomials():
    # Each defect has degree at most six on any affine line.
    for i in range(7):
        x = [F(c, 14) + F(i * k, 3) for c, k in zip(TARGET[:7], SX, strict=True)]
        y = [F(c, 14) + F(i * k, 3) for c, k in zip(TARGET[7:], SY, strict=True)]
        assert defect(x) == F(-1101387200 * i * (7 * i - 1068) ** 2, 189)
        assert defect(y) == F(2992900 * i * (7 * i + 715) ** 2 * (7 * i + 33591), 3087)
    for offset in (0, 7):
        gram([F(c, 14) for c in TARGET[offset : offset + 7]])


def geometry(rows, z):
    h = [7 * x - 3741 for x in z[2]]
    q = [x - 141 for x in z[13]]
    assert (min(h), max(h), min(q), max(q)) == (-66, 60, -12, 12)
    x_res = [
        [42 * x - 3 * c - 2 * k * t for x, t in zip(row, h, strict=True)]
        for c, k, row in zip(TARGET[:7], SX, z[:7], strict=True)
    ]
    y_res = [
        [42 * x - 3 * c - 14 * k * t for x, t in zip(row, q, strict=True)]
        for c, k, row in zip(TARGET[7:], SY, z[7:], strict=True)
    ]
    assert all(sum(r) == 0 for r in x_res + y_res + [h, q])
    k = rank(rows)
    assert rank(rows + x_res) == k
    assert rank(rows + [h] + y_res) == rank(rows + [h])
    assert rank(rows + z) == 16
    return k


def check():
    polynomials()
    counts = Counter()
    for signs in product(range(2), repeat=4):
        d = orders(signs)
        rows, z, a, b, diff = verify(d, list(cycles(d)))
        counts[geometry(rows, z)] += 1
    assert counts == {16: 4, 15: 10, 14: 2}
    print(
        "All 16 door orders yield the fourteen contact readings. Starting ranks",
        dict(counts),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
