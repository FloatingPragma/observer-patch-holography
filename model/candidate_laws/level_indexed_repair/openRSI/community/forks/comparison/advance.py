"""Predict a paid work panel from the three leaf advances and cleared cuts."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from math import prod
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "masks.py"))
SRC = M["SRC"]
WORK = M["WORK"]
LEAVES = M["LEAVES"]
BUYERS = (33, 96, 38, 0) + LEAVES
MENU = (
    # A
    (0, 29, 547, 12, 5, 70, 155),
    (3, 28, 546, 11, 5, 70, 155),
    (1, 23, 541, 41, 5, 70, 186),
    (1, 190, 516, 16, 10, 70, 186),
    # B
    (2, 20, 457, 0, 6, 367, 42),
    (2, 17, 454, 19, 6, 367, 48),
    (5, 16, 453, 18, 6, 367, 48),
    (1, 93, 443, 8, 9, 367, 48),
    # C
    (1, 76, 371, 267, 0, 469, 5),
    (4, 75, 370, 266, 0, 469, 5),
    (0, 199, 353, 249, 0, 469, 5),
    (0, 17, 312, 681, 0, 469, 10),
    # D, a fourth survey at unchanged volume
    (0, 74, 531, 17, 2, 91, 161),
    (3, 73, 530, 16, 2, 91, 161),
    (2, 69, 526, 39, 2, 91, 184),
    (0, 181, 515, 1, 3, 91, 161),
    # E, keep one collector door at 1
    (0, 68, 1746, 2, 18, 0, 0),
    (3, 67, 1745, 1, 18, 0, 0),
    (0, 67, 1745, 9, 18, 0, 0),
    (2, 141, 1732, 4, 21, 0, 0),
    # Second purchase in A, one unit short at 33
    (2, 28, 546, 11, 5, 70, 155),
)
RATES = (
    (F(5, 6), F(10, 19), F(31, 16)),
    (F(1), F(367, 232), F(6, 5)),
    (F(0), F(67, 38), F(5, 61)),
    (F(1, 3), F(13, 20), F(23, 12)),
    (F(1), F(0), F(0)),
)
Q = (
    F(160796, 146695),
    F(45481, 41345),
    F(70740659, 64011385),
    F(1416191, 1292065),
    F(2666611, 2734048),
)
V = (F(1, 5),) * 4 + (F(448449, 2734048),)
DIGEST = "e6daf132227ca8044e7b0284e37fa5ef3b1722a5d6815f23bac6b6f32683a388"


def orders():
    return MENU


def acquire():
    return M["acquire"](BUYERS, orders)


def census(words, peers):
    atlas = SRC["catalogue"](words, peers, *SRC["funding"](words, peers))
    ids = SRC["CORE"]
    D = SRC["D"]
    assert D[1] == (136, 136, 64)
    totals = Counter()
    for key, n in atlas.items():
        j = 1 << key[ids.index(33)]
        y = sum(1 << i for i, u in enumerate(D[33]) if D[u][key[ids.index(u)]] == 33)
        m = sum(1 << i for i, u in enumerate(LEAVES) if D[u][key[ids.index(u)]] != 136)
        totals[j, y, m, key[ids.index(1)]] += n
    assert sum(totals.values()) == 13298592
    return totals


def column_data(totals):
    cols = [Counter() for _ in range(8)]
    for (j, y, m, _), n in totals.items():
        assert not j & y
        cols[m][j, y] += n
    assert all(len(c) == 12 for c in cols)
    return cols


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def rank(rows):
    basis = {}
    for row in rows:
        z = list(map(F, row))
        assert len(z) == 8
        for i, other in basis.items():
            z = [a - z[i] * b for a, b in zip(z, other, strict=True)]
        if any(z):
            k = next(i for i, x in enumerate(z) if x)
            basis[k] = [x / z[k] for x in z]
    return len(basis)


def weights(gamma):
    return [
        prod(1 - g / 2 for i, g in enumerate(gamma) if not m & (1 << i))
        for m in range(8)
    ]


def identify(cols, panels):
    pairs = {pair: [c[pair] for c in cols] for pair in cols[0]}

    def row(read):
        return [
            sum(n * read(j, y, m) for (j, y), n in c.items())
            for m, c in enumerate(cols)
        ]

    full = list(pairs.values())
    mass = row(lambda *_: 1)
    leaf = [row(lambda j, y, m: (m >> i) & 1) for i in range(3)]
    touch = [row(lambda j, y, m: (j | y) & k == k) for k in (1, 2, 4, 3, 5, 6, 7)]
    q = list(map(sum, zip(*touch[3:6], strict=True)))
    assert rank([mass, q, touch[-1]]) == 3
    assert rank([mass] + touch) == 5
    assert rank(full) == 7
    assert all(rank(full + [one]) == 8 for one in leaf)
    for joint in touch[3:]:
        assert rank([mass] + touch[:3] + leaf + [joint]) == 8

    # A positive rival that even the complete centre reports cannot detect.
    v = [-1850, 6105, 10280, -33924, 7400, -24420, -41120, 135696]
    assert not any(dot(t, v) for t in full)
    assert all(dot(t, v) for t in leaf)
    tests = []
    low = []
    for g, panel in zip(RATES, panels, strict=True):
        w = weights(g)
        rival = [
            a + min(w) * b / (2 * max(map(abs, v))) for a, b in zip(w, v, strict=True)
        ]
        assert min(rival) > 0 and dot(rival, mass) == dot(w, mass)
        assert all(dot(rival, t) == dot(w, t) for t in full)
        assert all(dot(rival, t) != dot(w, t) for t in leaf)

        # A common unknown multiplicative distortion across settings.
        def equation(row, target):
            assert dot(row, w) == target * dot(mass, w)
            return [x * (a - target * b) for x, a, b in zip(w, row, mass, strict=True)]

        tests.append([equation(row, b) for row, b in zip(touch, panel, strict=True)])
        low.extend([equation(q, sum(panel[3:6])), equation(touch[-1], panel[-1])])
    assert all(rank(tests[i] + tests[j]) == 7 for i in range(5) for j in range(i))
    assert [rank(low[:i]) for i in (2, 4, 6, 8, 10)] == [2, 4, 6, 7, 7]
    # Fit all three earlier panels using only Q and V. Anchor multipliers
    # 6 and 7 to zero and one in the perturbation, then bound its magnitude.
    null = [z[0] for z in WORK["solve"]([r[:6] + [-r[7]] for r in low[:6]], 6)] + [
        F(0),
        F(1),
    ]
    fit = [1 + a / (2 * max(map(abs, null))) for a in null]
    assert all(F(1, 2) <= a <= F(3, 2) for a in fit)
    assert not any(dot(r, fit) for r in low[:6])
    new_mass = dot(mass, [a * b for a, b in zip(weights(RATES[3]), fit, strict=True)])
    for label, r in zip(("Q", "V"), low[6:8], strict=True):
        delta = dot(r, fit) / new_mass
        WORK["show"]("D held-out error " + label, (delta, delta))
        assert int(delta * 10**10) == {"Q": 11989983, "V": 3794192}[label]


def check_setting(k, totals, cols, cases):
    # Read effective loads from the first purchase and check the other three.
    g = tuple(F(n, t) for n, t in zip(cases[0][0][4:], cases[0][2][4:], strict=True))
    assert g == RATES[k]
    rows = []
    for offer, got, t in cases:
        assert all(n == a * b for n, a, b in zip(offer[4:], g, t[4:], strict=True))
        assert all(
            got[p, leaf] == 3 * h - n and got[leaf, p] == h
            for leaf, p, h, n in zip(
                LEAVES, M["PARENTS"], t[4:], offer[4:], strict=True
            )
        )
        rows.append(list(offer[:4]) + t[:4])
    W = WORK["solve"](rows, 4)
    r = tuple(e / W[0][0] for e in W[0][1:])
    s = tuple(1 / (3 - a) for a in g)
    h = 1 / (3 - s[0])
    j = 1 / (F(8, 3) - h)
    assert r == (1 / (3 - j), 1 / (3 - F(144, 329) - s[1]), 1 / (3 - s[2]))

    w = weights(g)
    raw = {
        pair: sum(a * c[pair] for a, c in zip(w, cols, strict=True)) for pair in cols[0]
    }
    N = sum(raw.values())
    P = {pair: n / N for pair, n in raw.items()}
    M["match"](r, tuple(a for row in W for a in row), P)
    panel = SRC["volumes"](r)
    q, v = sum(panel[3:6]), panel[6]
    assert (q, v) == (Q[k], V[k])
    # The three leaf probabilities from diagonal work at their parents.
    parent = (h + h * h * (j + j * j * W[1][1]), W[2][2], W[3][3])
    pred = tuple(a - a * (1 - a) * b for a, b in zip(s, parent, strict=True))
    truth = tuple(
        sum(n * w[m] for (_, _, m, _), n in totals.items() if m & bit) / N
        for bit in (1, 2, 4)
    )
    assert pred == truth
    if k == 4:
        for rejected in (0, 1):
            filtered = Counter()
            for (door, y, m, d), n in totals.items():
                if d != rejected:
                    filtered[door, y] += n
            assert filtered == raw
    assert all(
        a != b for a, b in zip(panel, SRC["volumes"](M["rates"](0)), strict=True)
    )
    print(
        "ABCDE"[k],
        "mass",
        N,
        "leaf replies",
        truth,
        "different from unfunded",
        sum(a != b for a, b in zip(panel, SRC["volumes"](M["rates"](0)), strict=True)),
    )
    return panel


def calibrate():
    log = WORK["log_bounds"](F(3, 2))
    areas = []
    for q in Q[:4]:
        A, D = WORK["area"](q, V[0])
        areas.append(A)
        WORK["show"]("Area", A)
        WORK["show"]("Tangent gain", (log[0] / D[1], log[1] / D[0]))
    gains = []
    for i, j in [(0, 1), (1, 2), (3, 0), (3, 1)]:
        a, b = areas[i], areas[j]
        d = Q[j] - Q[i]
        assert d > 0 and a[1] < b[0]
        fall = (log[0] * d, log[1] * d)
        gains.append((fall[0] / (b[1] - a[0]), fall[1] / (b[0] - a[1])))
        WORK["show"]("Entropy drop", fall)
        WORK["show"]("Secant gain", gains[-1])
    assert gains[2][1] < gains[3][0] < gains[3][1] < gains[0][0]
    assert gains[0][1] < gains[1][0]


def nearby():
    # V=1/5. Change one odds coordinate, hold another, solve for the third.
    x = (F(25, 39), F(329, 381), F(17, 18))
    assert M["geom"](x)[1:] == (Q[0], V[0])
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        changes = []
        for step in (F(1, 10**6), F(-1, 10**6)):
            y = list(x)
            y[j] += step
            a, b = y[i], y[j]
            y[k] = (3 + 2 * (a + b) - 4 * a * b) / (4 * (a + b) - 2)
            _, q, v = M["geom"](tuple(y))
            assert v == V[0] and q != Q[0]
            changes.append(q - Q[0])
            r = [t / (1 + t) for t in y]
            h = F(8, 3) - 1 / (3 - 1 / r[0])
            s = (3 - 1 / h, 3 - F(144, 329) - 1 / r[1], 3 - 1 / r[2])
            g = [3 - 1 / t for t in s]
            assert g[i] == RATES[0][i] and all(0 < t < 2 for t in g)
        assert changes[0] * changes[1] < 0


def check_opening(books):
    # Every worker issued, and the last doors lead to the collector.
    last = {
        u: SRC["D"][u][next(e for e in reversed(line) if e < 3)]
        for u, line in books.items()
    }
    for u in last:
        for _ in last:
            if u == SRC["X"]:
                break
            u = last[u]
        assert u == SRC["X"]


def check(repeat=False):
    raw = decompress((HERE / "advance.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if repeat:
        assert acquire() == raw
    result = []
    for (w, p, f, _), entries in zip(SRC["captures"](), json.loads(raw), strict=True):
        check_opening(w)
        cases = M["trials"](w, p, f, entries, BUYERS, orders)
        totals = census(w, p)
        cols = column_data(totals)
        panels = [
            check_setting(k, totals, cols, cases[4 * k : 4 * k + 4]) for k in range(5)
        ]
        identify(cols, panels)
        result.append((panels, totals))
    assert len(result) == 2 and result[0] == result[1]
    nearby()
    calibrate()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check("--acquire" in sys.argv)
