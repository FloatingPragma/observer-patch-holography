"""Read the two tours of the Community aperture. Only A's first tour sets the forecast."""

from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
from runpy import run_path

PATH = Path(__file__).resolve().parents[3] / "openRSI/community/path"
R = run_path(str(PATH / "check.py"))
P, A, B, C, X = (R[k] for k in "PABCX")
ABC = (A, B, C)


def det(m):
    (a, b, c), (d, e, f), (g, h, i) = m
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def forecast(doors, word):
    entries = [i for i, x in enumerate(word) if x == 3 + P]
    first = word[entries[27] : entries[48]]
    attempts = first.count(doors[A].index(B))
    replies = first.count(3 + B)
    assert (attempts, replies) == (8, 3)
    r = F(replies, attempts)
    s = 3 - 1 / r
    a = 1 / (3 - r)
    b = r + a * r**2
    c = s + b * s**2
    return r, s, ((a, a * r, a * r * s), (a * r, b, b * s), (a * r * s, b * s, c))


def read(doors, state, trip):
    # Collapse exits to one ground for the geometry, retaining their numbers.
    exit_door = ((doors[A].index(B) - 1) % 3, doors[B].index(X), doors[C].index(X))
    last = {i: doors[i][d] for i, d in zip(ABC, state, strict=True)}
    tree = frozenset(
        (min(i, j), max(i, j)) if j in ABC else (i, "exit", state[i - A])
        for i, j in last.items()
    )
    assert len(tree) == 3
    ground = []
    for start in ABC:
        end = start
        for _ in range(2):
            if last[end] in ABC:
                end = last[end]
        assert last[end] not in ABC
        ground.append(
            tuple(int(j == end and state[j - A] == exit_door[j - A]) for j in ABC)
        )
    counts = Counter((i, doors[i][d]) for i, d in trip)
    weights = 1, counts[B, A], counts[A, B], counts[B, C]
    return tree, ground, weights


def diagnostic(rows):
    # Columns are trip counts for the entrance and the three other credit streams.
    errors = []
    for tree, ((a, ab, _), (ba, b, bc), (_, cb, _)), weights in rows:
        residual = (ab - ba, bc - cb, a + b - ab - ba - int((A, B) in tree))
        errors.append(tuple(tuple(x * w for w in weights) for x in residual))
    totals = tuple(
        tuple(sum(e[i][j] for e in errors) for j in range(4)) for i in range(3)
    )
    assert all(row[0] == 0 for row in totals)
    return tuple(row[1:] for row in totals)


def check_orders():
    matrices = Counter()
    for a, b, c in product(
        permutations([P, B, X]), permutations([A, C, X]), set(permutations([B, X, X]))
    ):
        doors = [None, None, a, b, c]
        rows = [
            read(doors, st, R["trial"](doors, st, A)[1]) for st in R["allowed"](doors)
        ]
        matrices[diagnostic(rows)] += 1
    assert matrices == {
        ((0, -3, 0), (1, 0, -1), (4, 5, 6)): 54,
        ((0, -3, -3), (-1, 0, 0), (6, 5, -3)): 54,
    }
    assert sorted(map(det, matrices)) == [24, 30]
    return matrices


def compare(doors, books, matrices):
    r, s, gram = forecast(doors, books[A])
    second = R["labels"](doors, books)[48:69]
    n = len(second)
    assert n == 21
    rows = [read(doors, state, trip) for state, trip in second]
    assert diagnostic(rows) in matrices
    counts = Counter((i, doors[i][d]) for _, trip in second for i, d in trip)
    assert F(counts[C, B], counts[B, C]) == s
    assert F(counts[B, A], counts[A, B]) == r
    for k, (left, right, reply) in enumerate(((A, B, r), (B, C, s)), 1):
        multiplicity = Counter(state[:k] for state, _ in second)
        for cross in (False, True):
            observed = {
                v
                for st, v in multiplicity.items()
                if (doors[left][st[-1]] == right) == cross
            }
            assert observed == {reply.denominator * (1 - reply if cross else 1)}
    # Each station follows its last-door trace to an identified outlet.
    for i, j in product(range(3), repeat=2):
        assert sum(g[i][j] for _, g, _ in rows) == n * gram[i][j]
    (a, ab, ac), (_, b, bc), (_, _, c) = gram
    u, v, dot = a + b - 2 * ab, b + c - 2 * bc, ab - ac - b + bc
    area2 = u * v - dot**2
    trees = Counter(tree for tree, _, _ in rows)
    assert len(trees) == n
    for edges, target in [({(A, B)}, u), ({(B, C)}, v), ({(A, B), (B, C)}, area2)]:
        assert sum(k for t, k in trees.items() if edges <= t) == n * target
    assert set(trees.values()) == {n * det(gram)}
    return 1 / (1 - r), 1 / (1 - s), area2, det(gram)


def check():
    matrices = check_orders()
    data = gzip.decompress((PATH / "books.json.gz").read_bytes())
    assert sha256(data).hexdigest() == R["DIGEST"]
    results = Counter()
    for row in json.loads(data):
        if row["funds"] == [600, 0]:
            results[compare(*R["replay"](row), matrices)] += 1
        else:
            results[R["observe"](row)[0]] += 1
    predicted = (F(8, 5), F(3, 2), F(5, 21), F(1, 21))
    assert results == {predicted: 12, "short": 12, "second source": 12}
    print("108 door orders. Clock test determinants", sorted(map(det, matrices)))
    print(
        "12 later tours. Completion ratios, squared work area and volume:", *predicted
    )
    print("12 short releases, 12 second-source controls.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
