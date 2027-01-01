"""Sharp lag bounds for real functions of one, two or more numbered trips."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import permutations, product
import json
from math import comb
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).with_name("check.py")))
S = R["S"]
T, P, A, B, C, X = range(6)
N = 21
ONE = (0, 0, 1, 2, 3, 1, 3, 1, 1)
TWO = (2, 14, 37, 45, 35, 26, 31, 24, 24, 19)


def polynomial():
    # Clear denominators in (1+t)^9 (8 p(x)-1) on each negative subinterval.
    for j in range(8):
        for k in range(10):
            coefficient = sum(
                8
                * c
                * 8 ** (9 - i)
                * comb(i, h)
                * (-j) ** (i - h)
                * (-j - 1) ** h
                * comb(9 - i, k - h)
                for i, c in enumerate(TWO)
                for h in range(min(i, k) + 1)
            ) - 8**9 * comb(9, k)
            assert coefficient > 0


def definite(matrix):
    """Check positive leading minors by fraction-free symmetric elimination."""
    previous = 1
    while matrix:
        pivot = matrix[0][0]
        assert pivot > 0
        reduced = []
        for row in matrix[1:]:
            new = []
            for v, w in zip(row[1:], matrix[0][1:], strict=True):
                value, residue = divmod(v * pivot - w * row[0], previous)
                assert not residue
                new.append(value)
            reduced.append(new)
        previous, matrix = pivot, reduced


def certificate(words, m, coeff, scale):
    labels = [tuple(words[t - m + 1 : t + 1]) for t in range(2, 2 + N + len(coeff) - 1)]
    symbols = sorted(set(labels))
    assert len(symbols) == (7 if m == 1 else 11)
    # Subtract the value on the last symbol. The other values are free real numbers.
    basis = symbols[:-1]
    freq = Counter(labels[:N])
    form = {(x, y): 0 for x, y in product(basis, repeat=2)}
    for k, c in enumerate(coeff):
        right = labels[k : k + N]
        assert Counter(right) == freq
        pairs = Counter(zip(labels[:N], right, strict=True))
        for x, y in form:
            moment = N * (pairs[x, y] + pairs[y, x]) - 2 * freq[x] * freq[y]
            form[x, y] -= (scale * c + (k == 0)) * moment
    definite([[form[x, y] for y in basis] for x in basis])


def check(doors, words):
    assert len(words) == 33 and words[:12] == words[N:]
    certificate(words, 1, ONE, 18)
    certificate(words, 2, TWO, 6)
    # Events on the two collector doors immediately after the return door.
    b = doors[C].index(B)
    first = [(C, (b + 1) % 3) in w for w in words]
    second = [(C, (b + 2) % 3) in w for w in words]
    assert sum(first[2:23]) == sum(second[2:23]) == 1
    assert first[2:23] == second[10:31]
    for delay in range(3):
        measured = [first[t] - second[t - delay] for t in range(2, 33)]
        c = R["covariance"](measured)
        assert c[: 9 + delay] == (42,) + (0,) * (7 + delay) + (-21,)
        assert c[0] + 2 * sum(c[1:]) == 0


def main():
    polynomial()
    orders = 0
    for a, b, c in product(
        permutations([P, B, X]), permutations([A, C, X]), set(permutations([B, X, X]))
    ):
        doors = [None, None, a, b, c]
        pos = min(S["allowed"](doors))
        words = []
        for _ in range(33):
            pos, w = S["trial"](doors, pos, A)
            words.append(w)
        check(doors, words)
        orders += 1
    assert orders == 108
    raw = gzip.decompress((R["SOURCE"] / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == S["DIGEST"]
    actual = Counter()
    for row in json.loads(raw):
        if row["funds"] == [600, 0]:
            doors, books = S["replay"](row)
            # Origins at trips 48..68 with two earlier trips and ten later ones.
            words = [w for _, w in S["labels"](doors, books)[45:78]]
            check(doors, words)
            actual[row["sites"][A]] += 1
    assert actual == {7: 4, 3: 4, 76: 4}
    print("108 orders and 12 releases. Positive minors in dimensions 6 and 10.")
    print("C's two drain reports first anticorrelate at lags 8, 9, 10.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
