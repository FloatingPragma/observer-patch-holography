"""Worst-cell retrieval of a handoff class with shared classical randomness."""

from fractions import Fraction as F
from itertools import chain, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
WORDS = ((0, 0), (0, 1), (1, 1))


def verify_table():
    read = run_path(str(HERE / "read.py"))
    paths = read["PATHS"]
    ordinary = {"A/0-44-71", "A/0-50-71", "A/0-12-71", "A/44-50-71"}
    loaded = {
        ("load77", "A", "0-14-29-31-44-46-50-71"),
        ("load77", "A", "0-14-27-29-31-44-46-71"),
    }
    cells = {}
    for key, w, _, _ in chain(read["T"]["trials"](3), read["trials"](8)):
        if key not in ordinary and key not in loaded:
            continue
        b = w[170]
        u, v, x, y = (
            b[15] == (1, 135),
            b[19] == (0, 215),
            b[28] == (1, 215),
            b[30] == (1, 135),
        )
        a, c = paths["lengths"](w)
        assert a == c and a[1] in (24, 26)
        bit = int(a[1] == 24)
        assert bit == int((u and v) or (x and y))
        cells[int(u), int(v), int(x), int(y)] = bit
    assert len(cells) == 6
    assert (
        tuple(
            tuple(cells[p + (y,)] for y in (0, 1))
            for p in [(0, 1, 0), (0, 1, 1), (1, 1, 1)]
        )
        == WORDS
    )


def classical():
    # Each triple gives the two possible decoded answers for A, B and C.
    pairs = list(product((0, 1), repeat=2))

    def misses(code):
        return tuple(int(i != j) for a, b in zip(WORDS, code) for i, j in zip(a, b))

    weights = (1, 2, 2, 2, 2, 1)
    costs = []
    for pair in product(pairs, repeat=2):
        for message in product((0, 1), repeat=3):
            code = tuple(pair[m] for m in message)
            costs.append(sum(w * f for w, f in zip(weights, misses(code))))
    assert len(costs) == 128 and min(costs) == 2
    a, b, c = WORDS
    d = (1, 0)
    codes = [(a, a, c), (b, b, c), (a, b, b), (a, c, c), (d, b, d)]
    assert all(len(set(code)) == 2 for code in codes)
    assert all(sum(column) == 1 for column in zip(*map(misses, codes)))
    print("Shared bit", 1 - F(min(costs), sum(weights)))


def cubic(t):
    return 8 * t**3 - 12 * t**2 + 3


def algebra(t):
    # The Gram matrix for two unit axes has off-diagonal entry c.
    k = 4 * t * t - 1
    c = 1 - 2 * t * t
    hard = 3 * t - 4 * t**3
    weights = ((k, 1), (2 * k, 2 * k), (1, k))
    assert sum(map(sum, weights)) == 2 * (1 + 3 * k)
    for word, (a, b) in zip(WORDS, weights):
        first, second = (1 - 2 * j for j in word)
        # The signed weighted sum of axes, divided by a positive scalar
        # in the middle row, is the encoding direction.
        u, v = (a * first, b * second) if word != (0, 1) else (first, second)
        assert u * u + v * v + 2 * c * u * v == 4 * t * t
        # Sending a random coordinate exactly and guessing 01 otherwise.
        for i, (sign, projection) in enumerate(
            ((first, u + c * v), (second, c * u + v))
        ):
            fallback = int(word[i] == i)
            assert sign * projection == 2 * t * (t if fallback else hard)
    assert hard - t == 2 * t * (1 - 2 * t * t)
    assert hard - 3 * k * (1 - t) == cubic(t)
    assert 8 * t**3 - 3 * k == cubic(t)


def quantum():
    # All tested identities are polynomials of degree <=4. Five distinct
    # rational points prove them identically, including at the cubic root.
    for n in range(1, 6):
        algebra(F(n, 6))
    lo, hi = F(2, 3), F(7, 10)
    assert cubic(lo) > 0 > cubic(hi)
    assert 3 * (4 * lo**2 - 1) > 1 and 1 - 2 * hi**2 > 0
    for _ in range(60):
        mid = (lo + hi) / 2
        if cubic(mid) > 0:
            lo = mid
        else:
            hi = mid

    def value(t):
        return 1 - 1 / (2 * (12 * t * t - 2))

    lower = F("0.854888336301021")
    upper = F("0.854888336301022")
    assert lower < value(lo) < value(hi) < upper
    print("Shared qubit strictly between", float(lower), "and", float(upper))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify_table()
    classical()
    quantum()
