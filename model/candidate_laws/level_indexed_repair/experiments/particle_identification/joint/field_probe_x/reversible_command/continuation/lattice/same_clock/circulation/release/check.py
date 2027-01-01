"""Two grounded currents and all binary readings of a complete trip after one release."""

from collections import Counter
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import permutations, product
import json
from math import gcd
from pathlib import Path
from runpy import run_path

SOURCE = next(
    p / "openRSI/community/path"
    for p in Path(__file__).resolve().parents
    if (p / "openRSI/community/path/check.py").is_file()
)
S = run_path(str(SOURCE / "check.py"))
T, P, A, B, C, X = range(6)
N = 21


def square(doors, w):
    f = Counter((i, doors[i][d]) for i, d in w)
    x = 2 * (f[A, B] - f[B, A] + f[B, X] - f[A, X])
    y = 2 * (f[B, C] - f[C, B] - f[B, X]) + f[C, X]
    return x * x + y * y


def covariance(series):
    """441 times the centred covariance, using 21 actual origins at every lag."""
    total = sum(series[:N])
    out = []
    for k in range(len(series) - N + 1):
        assert sum(series[k : k + N]) == total
        out.append(N * sum(series[i] * series[i + k] for i in range(N)) - total * total)
    return tuple(out)


@lru_cache(None)
def rank(c):
    """Integer row reduction on the observed Toeplitz matrix."""
    basis = {}
    for i in range(N):
        row = [c[abs(i - j)] for j in range(N)]
        for j, b in basis.items():
            if row[j]:
                row = [b[j] * u - row[j] * v for u, v in zip(row, b, strict=True)]
                scale = gcd(*row)
                if scale > 1:
                    row = [x // scale for x in row]
        if any(row):
            basis[next(j for j, x in enumerate(row) if x)] = row
    return len(basis)


def flags(words):
    """One representative from each complementary pair of nonconstant flags."""
    alphabet = sorted(set(words))
    assert len(alphabet) == 7
    best = [-(10**6), -(10**6)]
    ranks = Counter()
    for mask in range(1, 64):
        c = covariance([(mask >> alphabet.index(x)) & 1 for x in words])
        assert c[0] > 0
        for j in (1, 2):
            margin = 10 * (c[j] + c[2 * j]) + c[0]
            best[j - 1] = max(best[j - 1], margin)
        ranks[rank(c)] += 1
    assert best == [0, 0]
    assert ranks == {14: 1, 18: 9, 20: 53}


def audit_orders():
    """Use the established trip map for the 108 admissible arrangements."""
    n = 0
    for a, b, c in product(
        permutations([P, X, B]), permutations([A, C, X]), set(permutations([B, X, X]))
    ):
        doors = [None, None, a, b, c]
        state = min(S["allowed"](doors))
        words = []
        for _ in range(41):
            state, trip = S["trial"](doors, state, A)
            words.append(trip)
        flags(words)
        assert rank(covariance([square(doors, w) for w in words])) == 20
        n += 1
    assert n == 108


def observe(row):
    doors, books = S["replay"](row)
    trips = [t for s, t in S["labels"](doors, books)]
    # Trips 7 to 47, excluding the first six and everything after 47.
    early = trips[6:47]
    flags(early)
    train = [square(doors, w) for w in early]
    c = covariance(train)
    assert c[:3] == (21062, -6700, -5692)
    assert (
        rank(c) == 20
        and sum((N - i) * (1 if i == 0 else 2) * v for i, v in enumerate(c)) == 0
    )
    prediction = train[-20:]
    for _ in range(39):
        prediction.append(sum(train[:21]) - sum(prediction[-20:]))
    # Conditional on 13, the collector or P follows according to A's door order.
    next_square = 4 * int(doors[A][(doors[A].index(B) + 1) % 3] == X)
    test = [square(doors, w) for w in trips[47:86]]
    assert len(test) == 39 and prediction[20:] == test
    assert covariance(test) == c[:19]
    assert Counter(test[i + 1] for i in range(N) if test[i] == 13) == {next_square: 2}
    assert all(test[i + 1] != 13 for i in range(N) if test[i] == next_square)
    # Different seeds can start a tour at different phases.
    word = tuple(test[:N])
    return c, next_square, min(word[j:] + word[:j] for j in range(N))


def main():
    audit_orders()
    raw = gzip.decompress((SOURCE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == S["DIGEST"]
    data = Counter(
        (row["sites"][A], observe(row))
        for row in json.loads(raw)
        if row["funds"] == [600, 0]
    )
    assert len(data) == 3 and set(data.values()) == {4}
    results = dict(data.keys())
    assert set(results) == {7, 3, 76}
    first, second = results[3], results[76]
    assert first[0] == second[0] and (first[1], second[1]) == (0, 4)
    assert any(first[2] == (second[2] * 2)[j : j + N][::-1] for j in range(N))
    for a, (c, after, _) in results.items():
        print("A", a, "start", c[:5], "after 13", after)
    print("108 orders, 63 flags each. 12 books, 468 later squares, 228 lag checks.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
