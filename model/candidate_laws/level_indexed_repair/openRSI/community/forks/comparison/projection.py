"""Use just the four exterior replies to predict both observers' path counts."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FR = run_path(str(HERE / "frames.py"))
A, B = (0, 1, 2), (1, 3, 4)
CENTRES = ((1, 1, 1, 0, 0), (0, -1, 0, 1, 1))
ROWS = tuple(range(5))
SUBSETS = [tuple(combinations(ROWS, k)) for k in range(1, 6)]
PAIRS = [(i, j) for group in SUBSETS for i, j in product(group, repeat=2)]
# Direct counts from the branch periods in seven.py, dense.py and frames.py.
# In each pair, 38 turns and incoming calls from 33, in that order.
BOOKS = {
    "A47": (15463, 33370),
    "D47": (15463, 33041),
    "F": (658, 1357),
    "G": (658, 1357),
    "H": (2961, 5942),
    "I": (4277, 9314),
    "J": (5593, 11699),
    "D2": (329, 703),
}


def frequency_mask(row):
    _, _, i, j, u, v = row
    return i + 4 * j + 8 * u + 16 * v


def minors(matrix):
    return {(i, j): FR["det"](FR["sub"](matrix, i, j)) for i, j in PAIRS}


@cache
def forecast(bits):
    # The row space is that of the two incidence rows plus the marked tips.
    selected = [i for i in ROWS if bits & (1 << i)]
    rows = list(CENTRES) + [tuple(int(i == j) for j in ROWS) for i in selected]
    cols = list(zip(*rows))
    mul = FR["multiply"]
    gram = mul(rows, cols)
    P = mul(cols, FR["inverse"](gram), rows)
    assert mul(P, P) == P and mul(rows, P) == [list(r) for r in rows]
    return FR["det"](gram), P, minors(P)


@cache
def path(row):
    T = FR["path"](row)
    assert FR["multiply"](CENTRES, T) == [list(r) for r in CENTRES]
    return T, minors(T)


def outer(law):
    counts = Counter()
    for row, p in law.items():
        counts[frequency_mask(row)] += p
    assert len(counts) == 15
    return counts


def predicted(counts):
    K = [[F(0) for _ in ROWS] for _ in ROWS]
    for y, p in counts.items():
        _, P, _ = forecast(y)
        for i, j in product(ROWS, repeat=2):
            K[i][j] += p * P[i][j]
    return K


def compare(law, counts, K, actual, match):
    # Check all minors conditional on each exterior report and pooled.
    target = minors(K)
    observed = {y: Counter() for y in counts}
    uniform = 0
    for row, p in law.items():
        y = frequency_mask(row)
        uniform += p != counts[y] / forecast(y)[0]
        for ij, value in path(row)[1].items():
            if value:
                observed[y][ij] += p * value
    assert uniform == (0 if match else 31)
    failed = sum(
        observed[y][ij] != p * forecast(y)[2][ij]
        for y, p in counts.items()
        for ij in PAIRS
    )
    assert failed == (0 if match else 511)
    pooled = {ij: sum(v[ij] for v in observed.values()) for ij in PAIRS}
    assert all(
        pooled[i, i] == actual[sum(1 << j for j in i)] for i, j in PAIRS if i == j
    )
    assert sum(pooled[ij] != target[ij] for ij in PAIRS) == (0 if match else 251)
    assert sum(pooled[i, i] != target[i, i] for i, j in PAIRS if i == j) == (
        0 if match else 31
    )
    if match:
        assert all(
            sum(p * forecast(y)[2][ij] for y, p in counts.items()) == target[ij]
            for ij in PAIRS
        )
    print(
        "conditional mixed misses",
        failed,
        "pooled misses",
        sum(pooled[ij] != target[ij] for ij in PAIRS),
    )


def score(row, side, i, j):
    # Recode from just the local last door and marked links.
    h, k, a, b, c, d = row
    if side == A:
        last = (96, 38, 0).index(h)
        inward = {0: a, 1: k == 33, 2: b}
    else:
        last = B[(33, 35, 37).index(k)]
        inward = {1: h == 38, 3: c, 4: d}
    marks = sum(last == t or inward[t] for t in (i, j))
    if last in (i, j) and marks == 1:
        reading = (F(1), F(0))
    else:
        reading = (F(marks, 2),) * 2
    T, _ = path(row)
    direction = CENTRES[int(side == B)]
    assert reading == tuple(
        F(
            T[i][i]
            + T[j][j]
            + sign * direction[i] * direction[j] * (T[i][j] + T[j][i]),
            2,
        )
        for sign in (1, -1)
    )
    return reading


def singles(p):
    # One observer's three single frequencies, in its own outward signs.
    def x(i, j):
        (k,) = p.keys() - {i, j}
        return (1 - p[i] - p[j] + p[k]) / 2

    rates = {}
    for i in p:
        j, k = p.keys() - {i}
        assert x(j, k) > 0
        rates[i] = p[i] - x(i, j) * x(i, k) / x(j, k)
    return x, rates


def read(name, law, work, actual):
    print(name)
    match = name != "D2"
    counts = outer(law)
    K = predicted(counts)
    measures = []
    ratios = []
    for side, signs in zip((A, B), CENTRES, strict=True):
        p = {i: actual[1 << i] for i in side}
        x, rates = singles(p)
        ratios.append(rates[1] if side == A else 1 / (3 - rates[3] - rates[4]))
        for i, j in combinations(side, 2):
            m = p[i] * p[j] - actual[(1 << i) | (1 << j)] - x(i, j) ** 2
            reading = {row: score(row, side, i, j) for row in law}
            plus, minus = (
                sum(w * reading[row][t] for row, w in law.items()) for t in (0, 1)
            )
            dx = (plus - minus) / 2
            missing = p[i] * p[j] - actual[(1 << i) | (1 << j)] - dx**2
            assert plus + minus == p[i] + p[j]
            if match or side == A:
                assert m == missing == 0
                assert dx == x(i, j) > 0
            if not match and (i, j) == (1, 4):
                assert m == -F(928827638, 1669431964225)
                assert missing == -F(371280238, 1669431964225)
            if match:
                assert dx == signs[i] * signs[j] * K[i][j]
                measures.append(dx**2 / (p[i] * p[j]))
    # Only after both predictions read the matched ordinals and central doors.
    measured = F(*BOOKS[name])
    assert ratios[0] == measured and (ratios[1] == measured) == match
    assert measured == sum(p for (h, k, *_), p in law.items() if k == 33) / sum(
        p for (h, k, *_), p in law.items() if h != 38
    )
    print("predicted turn ratios", *ratios, "measured", measured)
    print(
        "squared cosines in millionths, rounded down",
        *(int(m * 10**6) for m in measures),
    )
    assert (K == work) == match
    compare(law, counts, K, actual, match)
    return measures


def compare_records(data, control):
    assert len(PAIRS) == 251
    panels = [
        read(name, *row) for name, row in zip(tuple(BOOKS)[:-1], data, strict=True)
    ]
    assert all(len(set(seq)) == 7 for seq in zip(*panels, strict=True))
    read("D2", *control)
    return panels


def check():
    return compare_records(*run_path(str(HERE / "seven.py"))["records"]())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
